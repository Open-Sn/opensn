// SPDX-FileCopyrightText: 2025 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT
#include "framework/parameters/input_parameters.h"
#include "framework/logging/log.h"
#include "framework/runtime.h"
#include "framework/materials/multi_group_xs/multi_group_xs.h"
#include "framework/utils/error.h"
#include "framework/data_types/parallel_vector/ghosted_parallel_stl_vector.h"
#include "framework/data_types/parallel_vector/parallel_stl_vector.h"
#include "framework/math/spatial_discretization/finite_element/finite_element_data.h"
#include "framework/math/spatial_discretization/finite_element/piecewise_linear/piecewise_linear_continuous.h"
#include "modules/diffusion/diffusion_mip_solver.h"
#include "modules/diffusion/diffusion_pwlc_solver.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/discrete_ordinates_problem.h"
#include "modules/linear_boltzmann_solvers/lbs_problem/compute/lbs_compute.h"
#include "modules/linear_boltzmann_solvers/lbs_problem/vecops/lbs_vecops.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/acceleration/acceleration.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/acceleration/smm_acceleration.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/solvers/pi_keigen_solver.h"
#include "modules/linear_boltzmann_solvers/lbs_problem/iterative_methods/iteration_logging.h"
#include <cmath>
#include <sstream>

namespace opensn
{
InputParameters
SMMAcceleration::GetInputParameters()
{
  auto params = DiscreteOrdinatesKEigenAcceleration::GetInputParameters();
  AddDiffusionIterationParameters(params);

  params.AddOptionalParameter("sdm", "pwlc", "The spatial discretization method");

  params.ConstrainParameterRange("sdm", AllowableRangeList::New({"pwlc", "pwld"}));

  params.ChangeExistingParamToOptional("name", "SMMAcceleration");

  return params;
}

std::shared_ptr<SMMAcceleration>
SMMAcceleration::Create(const ParameterBlock& params)
{
  log.Log0Warning() << "SMM acceleration is experimental. USE WITH CAUTION!" << std::endl;
  return CreateObject<SMMAcceleration>("SMMAcceleration", params);
}

SMMAcceleration::SMMAcceleration(const InputParameters& params)
  : DiscreteOrdinatesKEigenAcceleration(params),
    sdm_(params.GetParamValue<std::string>("sdm")),
    l_abs_tol_(params.GetParamValue<double>("l_abs_tol")),
    max_iters_(params.GetParamValue<unsigned int>("max_iters")),
    pi_max_its_(params.GetParamValue<int>("pi_max_its")),
    pi_k_tol_(params.GetParamValue<double>("pi_k_tol")),
    psi_new_local_(do_problem_.GetPsiNewLocal()),
    dimension_(0)
{
}

void
SMMAcceleration::CheckRequirements(std::vector<std::string>& errors) const
{
  RequireSingleGroupset(errors);
  RequireMultipleAAHSweeps(errors);
  if (do_problem_.GetScatteringOrder() != 0)
    errors.emplace_back(GetName() + " is only supported with P0 scattering.");
  if (not do_problem_.SaveAngularFluxEnabled())
    errors.emplace_back(GetName() +
                        " requires `options.save_angular_flux=true` for the associated problem.");
  // The SMM boundary closure is defined for vacuum (Robin) and reflecting boundaries only. An
  // isotropic boundary, even with zero strength, becomes a Dirichlet diffusion condition.
  for (const auto& [bid, bc] : do_problem_.GetBoundaryDefinitions())
    if (bc.type == LBSBoundaryType::ISOTROPIC or bc.type == LBSBoundaryType::ARBITRARY)
      errors.emplace_back(GetName() + ": boundary " + std::to_string(bid) +
                          " is isotropic or arbitrary; only vacuum and reflecting boundaries are "
                          "supported.");
  // The low-order source correction divides the second-moment closure by the transport cross
  // section, so it is not defined in a void group. A zero cross section is rejected even when the
  // void threshold is zero.
  const double sigma_tr_min = do_problem_.GetOptions().dsa_void_sigma_tr;
  for (const auto& [block_id, xs] : do_problem_.GetBlockID2XSMap())
  {
    const auto& sigma_tr = xs->GetSigmaTransport(do_problem_.GetOptions().adjoint);
    for (auto g = front_gs_.first_group; g <= front_gs_.last_group; ++g)
    {
      const double abs_sigma_tr = std::fabs(sigma_tr.at(g));
      if (abs_sigma_tr == 0.0 or abs_sigma_tr < sigma_tr_min)
      {
        std::ostringstream message;
        message << GetName() << ": the material of block " << block_id << " is void in group " << g
                << ", which SMM does not support. Its transport cross section, " << sigma_tr.at(g)
                << ", is zero or below the option dsa_void_sigma_tr = " << sigma_tr_min << ".";
        errors.emplace_back(message.str());
        break;
      }
    }
  }
}

void
SMMAcceleration::Initialize()
{
  const auto& sdm = do_problem_.GetSpatialDiscretization();
  const auto num_groups = do_problem_.GetNumGroups();
  const auto num_gs_groups = front_gs_.GetNumGroups();

  // Specialized SMM data
  dimension_ = do_problem_.GetGrid()->GetDimension();
  ComputeAuxiliaryUnitCellMatrices();
  ComputeBoundaryFactors();

  // Create PWLC structure, if needed
  if (sdm_ == "pwlc")
  {
    pwlc_ptr_ = PieceWiseLinearContinuous::New(do_problem_.GetGrid());
    ghost_info_ = MakePWLDGhostInfo(sdm, do_problem_.GetUnknownManager());
  }

  // Create tensor structure. Reset first: Initialize() runs again after the problem is rebuilt.
  tensor_uk_man_.Clear();
  for (unsigned int g = 0; g < num_groups; ++g)
    tensor_uk_man_.AddUnknown(UnknownType::VECTOR_N, dimension_ * dimension_);

  const auto local_size = sdm.GetNumLocalDOFs(tensor_uk_man_);
  const auto global_size = sdm.GetNumGlobalDOFs(tensor_uk_man_);
  const auto ghost_ids = MakePWLDGhostIndices(sdm, tensor_uk_man_);
  tensors_ = std::make_unique<GhostedParallelSTLVector>(
    local_size, global_size, ghost_ids, opensn::mpi_comm);

  // Create diffusion solver
  UnknownManager diff_uk_man;
  diff_uk_man.AddUnknown(UnknownType::VECTOR_N, num_gs_groups);

  const auto bcs = TranslateBCs(do_problem_.GetSweepBoundaries(), DSABoundaryClosure::MARSHAK);

  // Create the diffusion materials
  const auto xs_map = PackGroupsetXS(do_problem_, front_gs_.first_group, front_gs_.last_group);

  // Create the appropriate solver
  log.Log() << "Creating diffusion solver";
  if (sdm_ == "pwld")
    diffusion_solver_ = std::make_shared<DiffusionMIPSolver>(std::string(GetName() + "_SMM"),
                                                             sdm,
                                                             diff_uk_man,
                                                             bcs,
                                                             xs_map,
                                                             do_problem_.GetUnitCellMatrices(),
                                                             true,
                                                             verbose_);
  else
    diffusion_solver_ = std::make_shared<DiffusionPWLCSolver>(std::string(GetName() + "_SMM"),
                                                              *pwlc_ptr_,
                                                              diff_uk_man,
                                                              bcs,
                                                              xs_map,
                                                              do_problem_.GetUnitCellMatrices(),
                                                              true,
                                                              verbose_);

  diffusion_solver_->options.residual_tolerance = l_abs_tol_;
  diffusion_solver_->options.max_iters = max_iters_;
  diffusion_solver_->options.verbose = verbose_;
  diffusion_solver_->options.additional_options_string = petsc_options_;
  log.Log() << "Done creating diffusion solver";

  // Initialize the solver
  log.Log() << "Initializing diffusion solver";
  diffusion_solver_->Initialize();
  mpi_comm.barrier();
  log.Log() << "Done initializing diffusion solver";

  // Assemble the system
  log.Log() << "Assembling diffusion system";
  std::vector<double> tmp;
  if (sdm_ == "pwld")
    tmp.assign(sdm.GetNumLocalDOFs(diff_uk_man), 0.0);
  else
    tmp.assign(pwlc_ptr_->GetNumLocalAndGhostDOFs(diff_uk_man), 0.0);
  AssembleDiffusionBCs();
  diffusion_solver_->AssembleAand_b(tmp);
  log.Log() << "Done assembling diffusion system";
}

void
SMMAcceleration::PreExecute()
{
  const auto phi_old = std::as_const(phi_old_local_).Data();
  phi_ell_.assign(phi_old.begin(), phi_old.end());
}

void
SMMAcceleration::PrePowerIteration()
{
}

double
SMMAcceleration::PostPowerIteration()
{
  CopyOnlyPhi0(std::as_const(phi_new_local_).Data(), phi0_);
  phi0_old_ = phi0_;
  phi0_m_ = phi0_;

  // Update second-moment method data
  ComputeClosures(psi_new_local_);
  const auto correction = ComputeSourceCorrection();

  // Start diffusion power iterations
  double lambda = solver_->GetEigenvalue();
  double lambda_old = solver_->GetEigenvalue();
  double F0_old = ComputeFissionProduction(do_problem_, phi_new_local_.ConstBlocks());
  bool converged = false;

  for (int m = 0; m < pi_max_its_; ++m)
  {
    // Define the nodal diffusion 1/lambda fission source.
    // This returns a local PWLD vector which must still be integrated
    // against the diffusion test functions.
    SetNodalDiffusionFissionSource(phi0_m_, Sf_);
    Scale(Sf_, 1.0 / lambda);

    // Solve the diffusion inners. This seems quite wasteful, so
    // only a single iteration is taken.
    for (int i = 0; i < 1; ++i)
    {
      // Define the nodal diffusion scattering source.
      // This returns a local PWLD vector which must still be integrated
      // against the diffusion test functions.
      SetNodalDiffusionScatterSource(phi0_old_, Ss_);

      // // Assemble the normal terms of the RHS of the diffusion solver,
      // // add in the second moment correction, and solve the system
      auto b = AssembleDiffusionRHS(Sf_ + Ss_);
      diffusion_solver_->AddToRHS(b + correction);
      diffusion_solver_->Solve(phi0_, true);

      // Bump the new solution to old
      phi0_old_ = phi0_;
    }

    // Compute a new diffusion eigenvalue. This requires mapping the
    // diffusion solution back to the transport discretization.
    std::vector<double> phi;
    ProjectBackPhi0(phi0_, phi);
    const double F0 = ComputeFissionProduction(do_problem_, phi);
    lambda = F0 / F0_old * lambda_old;

    // Check for convergence
    const double lambda_change = std::fabs(lambda / lambda_old - 1.0);
    const bool converged_this_iteration = lambda_change < pi_k_tol_;
    const auto status = IterationStatusFromSolve(converged_this_iteration, m + 1 == pi_max_its_);
    if (verbose_)
    {
      std::ostringstream out;
      out << "SMM PI iteration = " << m;
      AppendNumericField(out, "lambda", lambda, Fixed(7));
      AppendNumericField(out, "lambda_change", lambda_change, Scientific(6));
      if (status != IterationStatus::NONE)
        out << ", status = " << IterationStatusName(status);
      log.Log() << no_wrap << out.str();
    }

    if (converged_this_iteration)
      converged = true;

    // Bump variables for next iteration
    lambda_old = lambda;
    F0_old = F0;
    phi0_m_ = phi0_;

    if (converged)
      break;
  }

  ProjectBackPhi0(phi0_, phi_new_local_.Data());

  const double production = ComputeFissionProduction(do_problem_, phi_new_local_.ConstBlocks());
  LBSVecOps::ScalePhiVector(do_problem_, PhiSTLOption::PHI_NEW, lambda / production);

  LBSVecOps::GSScopedCopyPrimarySTLvectors(
    do_problem_, front_gs_, phi_new_local_.ConstBlocks(), phi_old_local_.Blocks());
  LBSVecOps::GSScopedCopyPrimarySTLvectors(
    do_problem_,
    front_gs_,
    phi_new_local_.ConstBlocks(),
    GroupsetBlockedSpan<double>(phi_ell_, do_problem_.GetFluxMomentLayout()));

  return lambda;
}

void
SMMAcceleration::ComputeAuxiliaryUnitCellMatrices()
{
  const auto& discretization = do_problem_.GetSpatialDiscretization();

  // Spatial weight functions
  struct SpatialWeightFunction
  {
    virtual ~SpatialWeightFunction() = default;
    virtual double operator()(const Vector3& p) const { return 1.0; }
  };

  struct CylindricalWeightFunction : public SpatialWeightFunction
  {
    double operator()(const Vector3& p) const override { return p[0]; }
  };

  struct SphericalWeightFunction : public SpatialWeightFunction
  {
    double operator()(const Vector3& p) const override { return p[2] * p[2]; }
  };

  auto swf = std::make_shared<SpatialWeightFunction>();
  const auto geom_type = do_problem_.GetGeometryType();
  if (geom_type == GeometryType::ONED_SPHERICAL)
    swf = std::make_shared<SphericalWeightFunction>();
  else if (geom_type == GeometryType::TWOD_CYLINDRICAL)
    swf = std::make_shared<CylindricalWeightFunction>();

  // Compute integrals
  auto grid = do_problem_.GetGrid();
  const auto num_local_cells = grid->GetLocalCellCount();
  K_tensor_matrices_.resize(num_local_cells);
  for (const auto& cell : grid->GetLocalCells())
  {
    const auto& cell_mapping = discretization.GetCellMapping(*cell);
    const auto num_cell_nodes = cell_mapping.GetNumNodes();
    const auto qp_data = cell_mapping.MakeVolumetricFiniteElementData();

    NDArray<double, 4> K(
      std::array<size_t, 4>({num_cell_nodes, num_cell_nodes, dimension_, dimension_}), 0.);
    for (size_t i = 0; i < num_cell_nodes; ++i)
      for (size_t j = 0; j < num_cell_nodes; ++j)
      {
        for (size_t k = 0; k < dimension_; ++k)
          for (size_t l = 0; l < dimension_; ++l)
            for (const auto& qp : qp_data.GetQuadraturePointIndices())
              K(i, j, k, l) += (*swf)(qp_data.QPointXYZ(qp)) *
                               qp_data.ShapeGrad(i, qp)[dimension_ > 1 ? k : 2] *
                               qp_data.ShapeGrad(j, qp)[dimension_ > 1 ? l : 2] * qp_data.JxW(qp);
      }
    K_tensor_matrices_[cell->local_id] = K;
  }

  opensn::mpi_comm.barrier();
  if (verbose_)
    log.Log() << "Second moment method cell matrices computed";
}

void
SMMAcceleration::ComputeBoundaryFactors()
{
  const auto& grid = do_problem_.GetGrid();
  const auto& pwld = do_problem_.GetSpatialDiscretization();
  const auto num_groupsets = do_problem_.GetNumGroupsets();

  // Loop over groupsets
  int gs = 0;
  for (const auto& groupset : do_problem_.GetGroupsets())
  {
    const auto& quad = groupset.quadrature;
    const auto num_gs_dirs = quad->GetNumAngles();
    const auto& weights = quad->GetWeights();
    const auto wt_sum = std::accumulate(weights.begin(), weights.end(), 0.0);

    // Loop over cells
    for (const auto& cell : grid->GetLocalCells())
    {
      const auto& cell_mapping = pwld.GetCellMapping(*cell);

      // Loop over faces
      int f = 0;
      for (const auto& face : cell->faces)
      {
        const auto num_face_nodes = cell_mapping.GetNumFaceNodes(f);
        for (size_t fi = 0; fi < num_face_nodes; ++fi)
        {
          const auto i = cell_mapping.MapFaceNode(f, fi);
          const auto imap = pwld.MapDOFLocal(*cell, i);

          if (bndry_factors_.count(imap) == 0)
            bndry_factors_[imap].resize(num_groupsets, 0.0);

          // Compute the diffusion boundary factor, or the quadrature integral of
          // |\Omega \cdot \hat{n}| divided by the sum of the quadrature weights.
          double val = 0.0;
          for (size_t d = 0; d < num_gs_dirs; ++d)
            val += quad->GetWeight(d) * std::fabs(quad->GetOmega(d).Dot(face.normal));
          bndry_factors_[imap][gs] = val / wt_sum;
        }
        ++f;
      } // for face
    } // for cell
    ++gs;
  } // for groupset
}

void
SMMAcceleration::AssembleDiffusionBCs() const
{
  const auto& grid = do_problem_.GetGrid();
  const auto& pwld = do_problem_.GetSpatialDiscretization();
  const auto& unit_cell_matrices = do_problem_.GetUnitCellMatrices();

  const auto& diff_sd = diffusion_solver_->GetSpatialDiscretization();
  const auto& diff_uk_man = diffusion_solver_->GetUnknownStructure();

  const auto num_gs_groups = front_gs_.GetNumGroups();

  // Loop over cells
  std::vector<int64_t> rows;
  std::vector<int64_t> cols;
  std::vector<double> vals;
  for (const auto& cell : grid->GetLocalCells())
  {
    const auto& cell_mapping = pwld.GetCellMapping(*cell);
    const auto& fe_values = unit_cell_matrices[cell->local_id];

    // Loop over faces
    int f = 0;
    for (const auto& face : cell->faces)
    {
      if (not face.has_neighbor)
      {
        BoundaryCondition bc;
        if (diffusion_solver_->GetBCS().count(face.neighbor_id))
          bc = diffusion_solver_->GetBCS().at(face.neighbor_id);

        if (bc.type == BCType::ROBIN)
        {
          // skip reflective bcs
          if (std::fabs(bc.values[0]) < 1.0e-12)
            continue;

          const auto& face_M = fe_values.intS_shapeI_shapeJ[f];

          const auto num_face_nodes = cell_mapping.GetNumFaceNodes(f);
          for (size_t fi = 0; fi < num_face_nodes; ++fi)
          {
            const auto i = cell_mapping.MapFaceNode(f, fi);
            const auto imap = diff_sd.MapDOF(*cell, i, diff_uk_man, 0, 0);

            for (size_t fj = 0; fj < num_face_nodes; ++fj)
            {
              const auto j = cell_mapping.MapFaceNode(f, fj);
              const auto jmap = diff_sd.MapDOF(*cell, j, diff_uk_man, 0, 0);
              const auto bfac = bndry_factors_.at(pwld.MapDOFLocal(*cell, j))[0];

              for (unsigned int gsg = 0; gsg < num_gs_groups; ++gsg)
              {
                // This will not work if extended to multiple groupsets because in
                // the current paradigm, one diffusion solver per groupset would be
                // required.
                rows.push_back(static_cast<PetscInt>(imap + gsg));
                cols.push_back(static_cast<PetscInt>(jmap + gsg));
                vals.push_back(bfac * face_M(i, j));
              }
            } // for face node fj
          } // for face node fi
        } // if Robin boundary
      } // if boundary face
      ++f;
    } // for face
  } // for cell

  // Add the contributions to the diffusion solver matrix
  diffusion_solver_->AddToMatrix(rows, cols, vals);
}

void
SMMAcceleration::ComputeClosures(const PsiLocalStorage& psi)
{
  const auto& grid = do_problem_.GetGrid();
  const auto& pwld = do_problem_.GetSpatialDiscretization();
  const auto& transport_views = do_problem_.GetCellTransportViews();

  // Create a local tensor vector, set it to zero
  auto local_tensors = tensors_->MakeLocalVector();
  local_tensors.assign(local_tensors.size(), 0.0);

  // Loop over groupsets
  int gs = 0;
  for (const auto& groupset : do_problem_.GetGroupsets())
  {
    const auto& quad = groupset.quadrature;
    const auto num_gs_dirs = quad->GetNumAngles();

    const auto first_grp = groupset.first_group;
    const auto num_gs_groups = groupset.GetNumGroups();

    // Loop over cells
    for (const auto& cell : grid->GetLocalCells())
    {
      const auto& transport_view = transport_views[cell->local_id];
      const auto& cell_mapping = pwld.GetCellMapping(*cell);

      // Compute node-wise, groupset wise tensors
      for (auto i = 0; i < transport_view.GetNumNodes(); ++i)
      {
        for (unsigned int gsg = 0; gsg < num_gs_groups; ++gsg)
        {
          const auto g = first_grp + gsg;

          // Get the tensor, set it to zero
          const auto dof_map = pwld.MapDOFLocal(*cell, i, tensor_uk_man_, g, 0);
          double* T = &local_tensors[dof_map];

          // Perform the quad integration
          for (size_t d = 0; d < num_gs_dirs; ++d)
          {
            const auto& omega = quad->GetOmega(d);
            const auto& wt = quad->GetWeight(d);

            const auto coeff = wt * psi.Get(cell->local_id,
                                            static_cast<std::uint32_t>(d),
                                            gs,
                                            gsg,
                                            static_cast<std::uint32_t>(i));

            for (size_t k = 0; k < dimension_; ++k)
            {
              const auto dim_idx_k = dimension_ > 1 ? k : 2;
              T[k * dimension_ + k] -= coeff / 3.0;

              for (size_t l = 0; l < dimension_; ++l)
              {
                const auto dim_idx_l = dimension_ > 1 ? l : 2;
                T[k * dimension_ + l] += coeff * omega[dim_idx_k] * omega[dim_idx_l];
              }
            }
          } // for direction d
        } // for groupset group gsg
      } // for node i

      // Loop over cell faces
      int f = 0;
      for (const auto& face : cell->faces)
      {
        if (not face.has_neighbor)
        {
          const auto num_face_nodes = cell_mapping.GetNumFaceNodes(f);
          for (size_t fi = 0; fi < num_face_nodes; ++fi)
          {
            const auto i = cell_mapping.MapFaceNode(f, fi);
            const auto imap = pwld.MapDOFLocal(*cell, i);
            const auto bfac = bndry_factors_[imap][gs];

            // Reset boundary closures
            betas_[imap].assign(do_problem_.GetNumGroups(), 0.0);
            auto& beta = betas_[imap];

            // Compute the boundary closure
            for (unsigned int gsg = 0; gsg < num_gs_groups; ++gsg)
            {
              const auto g = first_grp + gsg;

              // Perform the quadrature integration
              for (size_t d = 0; d < num_gs_dirs; ++d)
              {
                const auto& wt = quad->GetWeight(d);
                const auto& omega = quad->GetOmega(d);
                const auto mu = std::fabs(omega.Dot(face.normal));

                beta[g] += wt * (mu - bfac) *
                           psi.Get(cell->local_id,
                                   static_cast<std::uint32_t>(d),
                                   gs,
                                   gsg,
                                   static_cast<std::uint32_t>(i));
              } // for direction n
            } // for groupset group gsg
          } // for face node fi
        }
        ++f;
      } // for face
    } // for cell
    ++gs;
  } // for groupset

  // Set the ghosted tensor vector with the local tensors, then
  // communicate the ghosts
  tensors_->Set(local_tensors);
  tensors_->CommunicateGhostEntries();
}

std::vector<double>
SMMAcceleration::ComputeSourceCorrection() const
{
  const auto& grid = do_problem_.GetGrid();
  const auto& pwld = do_problem_.GetSpatialDiscretization();
  const auto& matid_to_xs_map = do_problem_.GetBlockID2XSMap();
  const auto& unit_cell_matrices = do_problem_.GetUnitCellMatrices();

  const auto& diff_sd = diffusion_solver_->GetSpatialDiscretization();
  const auto& diff_uk_man = diffusion_solver_->GetUnknownStructure();

  const auto first_grp = front_gs_.first_group;
  const auto num_gs_groups = front_gs_.GetNumGroups();

  auto tensors = tensors_->MakeGhostedLocalVector();

  // Create the output vector
  ParallelSTLVector output(
    diff_sd.GetNumLocalDOFs(diff_uk_man), diff_sd.GetNumGlobalDOFs(diff_uk_man), mpi_comm);

  // Build the source
  for (const auto& cell : grid->GetLocalCells())
  {
    const auto& cell_mapping = pwld.GetCellMapping(*cell);
    const auto nodes = cell_mapping.GetNodeLocations();
    const auto num_cell_nodes = cell_mapping.GetNumNodes();
    const auto num_cell_faces = cell->faces.size();

    const auto& fe_values = unit_cell_matrices[cell->local_id];
    const auto& K = K_tensor_matrices_[cell->local_id];

    const auto& xs = matid_to_xs_map.at(cell->block_id);
    const auto& sigma_tr = xs->GetSigmaTransport(do_problem_.GetOptions().adjoint);

    // Volumetric term
    for (unsigned int gsg = 0; gsg < num_gs_groups; ++gsg)
    {
      const auto g = first_grp + gsg;
      const auto& sig_tr = sigma_tr[g];

      // Compute the volumetric correction term to the diffusion source
      // for this diffusion DoF. Unlike in many other areas of the codebase,
      // these tensors are (dim x dim) instead of (3 x 3) so no special
      // treatment is needed for the 1D case when only the z-component is
      // present. The term is given by:
      // grad bi dot div(bj Tj) / sigma_tr

      for (size_t i = 0; i < num_cell_nodes; ++i)
      {
        const auto imap = diff_sd.MapDOF(*cell, i, diff_uk_man, 0, gsg);

        double val = 0.0;
        for (size_t j = 0; j < num_cell_nodes; ++j)
        {
          // Here, because the tensors are transport-based, the transport
          // discretization is used to obtain the tensor DoF.
          const auto jmap = pwld.MapDOFLocal(*cell, j, tensor_uk_man_, g, 0);
          const double* T = &tensors[jmap];

          // This adds the rank-2 tensor contraction (double dot product)
          // of the closure tensor and the tensor stiffness matrix for nodes
          // i and j.
          for (size_t k = 0; k < dimension_; ++k)
            for (size_t l = 0; l < dimension_; ++l)
              val += T[k * dimension_ + l] * K(i, j, k, l);
        } // for node j

        output.SetValue(imap, -val / sig_tr, VecOpType::ADD_VALUE);

      } // for node i
    } // for groupset group gsg

    // Surface terms
    for (size_t f = 0; f < num_cell_faces; ++f)
    {
      const auto& face = cell->faces[f];
      const auto& normal = face.normal;
      const auto& face_G = fe_values.intS_shapeI_gradshapeJ[f];
      const auto num_face_nodes = cell_mapping.GetNumFaceNodes(f);

      // Interior face terms
      if (face.has_neighbor)
      {
        const auto& nbr_cell = grid->GetGlobalCell(face.neighbor_id);
        const auto& nbr_cell_mapping = pwld.GetCellMapping(nbr_cell);
        const auto& nbr_nodes = nbr_cell_mapping.GetNodeLocations();

        for (unsigned int gsg = 0; gsg < num_gs_groups; ++gsg)
        {
          const auto g = first_grp + gsg;
          const auto& sig_tr = sigma_tr[g];

          // Contribute the closure tensor jump term. This is used in both
          // PWLD and PWLC discretizations since the closure tensors are
          // discontinuous. The loop over cell nodes i is used because the
          // gradient of all basis functions on the current cell are non-zero
          // on the face. This term is given by:
          // 0.5 (Tj^+ bj^+ - Tj^- bj^-) n dot grad bi^- / sig_tr^-

          for (size_t i = 0; i < num_cell_nodes; ++i)
          {
            const auto imap = diff_sd.MapDOF(*cell, i, diff_uk_man, 0, gsg);

            double val = 0.0;
            for (size_t fj = 0; fj < num_face_nodes; ++fj)
            {
              // Get the m(-) and p(+) cell node indices for this face node.
              // Here the m(-) indicates the current face (the cell in the
              // direction opposite the face normal), and the p(+) indicates
              // the neighbor cell.
              const auto jm = cell_mapping.MapFaceNode(f, fj);
              const auto jp = MapAssociatedFaceNode(nodes[jm], nbr_nodes);

              // Get the SM tensor DoFs
              const auto jmmap = pwld.MapDOFLocal(*cell, jm, tensor_uk_man_, g, 0);
              const auto jpmap =
                grid->IsCellLocal(face.neighbor_id)
                  ? pwld.MapDOFLocal(nbr_cell, jp, tensor_uk_man_, g, 0)
                  : tensors_->MapGhostToLocal(pwld.MapDOF(nbr_cell, jp, tensor_uk_man_, g, 0));

              const double* Tm = &tensors[jmmap];
              const double* Tp = &tensors[jpmap];

              for (size_t k = 0; k < dimension_; ++k)
              {
                const auto dim_idx_k = dimension_ > 1 ? k : 2;
                for (size_t l = 0; l < dimension_; ++l)
                {
                  const auto dim_idx_l = dimension_ > 1 ? l : 2;
                  const auto dT = Tm[k * dimension_ + l] - Tp[k * dimension_ + l];
                  val += dT * normal[dim_idx_l] * face_G(jm, i)[dim_idx_k];
                }
              }
            } // for face node fj

            output.SetValue(imap, 0.5 * val / sig_tr, VecOpType::ADD_VALUE);

          } // for node i

          // Contribute the average closure tensor divergence term.
          // This is only used in PWLD discretizations because in PWLC there
          // is no jump in the basis functions across a face. The loop over
          // cell nodes j is used because the gradient of all basis functions
          // on the current cell are non-zero on the face.
          // This term is given by:
          // 0.5 Tj^- (bi^+ - bi^-) grad bj^- dot n / sig_tr

          if (sdm_ == "pwld")
          {
            for (size_t fi = 0; fi < num_face_nodes; ++fi)
            {
              // Get the current and neighbor cell node indices
              const auto im = cell_mapping.MapFaceNode(f, fi);
              const auto ip = MapAssociatedFaceNode(nodes[im], nbr_nodes);

              // Get the corresponding current and neighbor cell DoFs
              const auto immap = diff_sd.MapDOF(*cell, im, diff_uk_man, 0, gsg);
              const auto ipmap = diff_sd.MapDOF(nbr_cell, ip, diff_uk_man, 0, gsg);

              double val = 0.0;
              for (size_t j = 0; j < num_cell_nodes; ++j)
              {
                const auto jmap = pwld.MapDOFLocal(*cell, j, tensor_uk_man_, g, 0);
                const double* Tm = &tensors[jmap];

                for (size_t k = 0; k < dimension_; ++k)
                {
                  const auto dim_idx_k = dimension_ > 1 ? k : 2;
                  for (size_t l = 0; l < dimension_; ++l)
                  {
                    const auto dim_idx_l = dimension_ > 1 ? l : 2;
                    val += Tm[k * dimension_ + l] * face_G(im, j)[dim_idx_l] * normal[dim_idx_k];
                  }
                }
              } // for node j

              val *= 0.5 / sig_tr;
              output.SetValue(immap, -val, VecOpType::ADD_VALUE);
              output.SetValue(ipmap, val, VecOpType::ADD_VALUE);

            } // for face node fi
          }
        } // for groupset group gsg
      } // if face has neighbor

      // Boundary face terms
      if (not face.has_neighbor)
      {
        BoundaryCondition bc;
        if (diffusion_solver_->GetBCS().count(face.neighbor_id) == 1)
          bc = diffusion_solver_->GetBCS().at(face.neighbor_id);

        // Contribute the boundary closure term to the diffusion source term.
        // This term is the sum of the integrated incident and outgoing
        // partial currents minus half the quadrature computed scalar flux.
        if (bc.type == BCType::ROBIN)
        {
          // Skip reflective boundaries
          if (bc.values[1] == 1.0)
            continue;

          const auto& face_M = fe_values.intS_shapeI_shapeJ[f];
          for (unsigned int gsg = 0; gsg < num_gs_groups; ++gsg)
          {
            const auto g = first_grp + gsg;
            for (size_t fi = 0; fi < num_face_nodes; ++fi)
            {
              const auto i = cell_mapping.MapFaceNode(f, fi);
              const auto imap = diff_sd.MapDOF(*cell, i, diff_uk_man, 0, gsg);

              double val = 0.0;
              for (size_t fj = 0; fj < num_face_nodes; ++fj)
              {
                const auto j = cell_mapping.MapFaceNode(f, fj);
                const auto jmap = pwld.MapDOFLocal(*cell, j);
                val += betas_.at(jmap)[g] * face_M(i, j);
              } // for face node fj

              output.SetValue(imap, -val, VecOpType::ADD_VALUE);

            } // for face node fi
          } // for groupset group gsg
        } // if Robin boundary
      } // if face is boundary
    } // for face f
  } // for cell

  output.Assemble();
  return output.MakeLocalVector();
}

void
SMMAcceleration::SetNodalDiffusionFissionSource(const std::vector<double>& phi0,
                                                std::vector<double>& out) const
{
  const auto& diff_sd = diffusion_solver_->GetSpatialDiscretization();
  const auto& diff_uk_man = diffusion_solver_->GetUnknownStructure();
  const auto num_local_diff_dofs =
    pwlc_ptr_ ? diff_sd.GetNumLocalAndGhostDOFs(diff_uk_man) : diff_sd.GetNumLocalDOFs(diff_uk_man);

  OpenSnInvalidArgumentIf(phi0.size() != num_local_diff_dofs,
                          GetName() + ": The flux for the diffusion fission source has " +
                            std::to_string(phi0.size()) + " local values. Expected " +
                            std::to_string(num_local_diff_dofs) + ".");

  std::vector<double> phi;
  ProjectBackPhi0(phi0, phi);

  out.resize(phi.size());
  std::fill(out.begin(), out.end(), 0.0);

  const auto& layout = do_problem_.GetFluxMomentLayout();
  auto fn = do_problem_.GetActiveSetSourceFunction();
  fn(front_gs_,
     GroupsetBlockedSpan<double>(out, layout),
     GroupsetBlockedSpan<const double>(phi, layout),
     APPLY_AGS_FISSION_SOURCES | APPLY_WGS_FISSION_SOURCES);
}

void
SMMAcceleration::SetNodalDiffusionScatterSource(const std::vector<double>& phi0,
                                                std::vector<double>& out) const
{
  const auto& diff_sd = diffusion_solver_->GetSpatialDiscretization();
  const auto& diff_uk_man = diffusion_solver_->GetUnknownStructure();
  const auto num_local_diff_dofs =
    pwlc_ptr_ ? diff_sd.GetNumLocalAndGhostDOFs(diff_uk_man) : diff_sd.GetNumLocalDOFs(diff_uk_man);

  OpenSnInvalidArgumentIf(phi0.size() != num_local_diff_dofs,
                          GetName() + ": The flux for the diffusion scattering source has " +
                            std::to_string(phi0.size()) + " local values. Expected " +
                            std::to_string(num_local_diff_dofs) + ".");

  std::vector<double> phi;
  ProjectBackPhi0(phi0, phi);

  out.resize(phi.size());
  std::fill(out.begin(), out.end(), 0.0);

  const auto& layout = do_problem_.GetFluxMomentLayout();
  auto fn = do_problem_.GetActiveSetSourceFunction();
  fn(front_gs_,
     GroupsetBlockedSpan<double>(out, layout),
     GroupsetBlockedSpan<const double>(phi, layout),
     APPLY_AGS_SCATTER_SOURCES | APPLY_WGS_SCATTER_SOURCES | SUPPRESS_WG_SCATTER);
}

std::vector<double>
SMMAcceleration::AssembleDiffusionRHS(const std::vector<double>& q0) const
{
  const auto& grid = do_problem_.GetGrid();
  const auto& pwld = do_problem_.GetSpatialDiscretization();
  const auto& transport_views = do_problem_.GetCellTransportViews();
  const auto& unit_cell_matrices = do_problem_.GetUnitCellMatrices();

  const auto& diff_sd = diffusion_solver_->GetSpatialDiscretization();
  const auto& diff_uk_man = diffusion_solver_->GetUnknownStructure();

  const auto first_grp = front_gs_.first_group;
  const auto num_gs_groups = front_gs_.GetNumGroups();

  // Clear the diffusion RHS
  const auto num_local_diff_dofs =
    pwlc_ptr_ ? diff_sd.GetNumLocalAndGhostDOFs(diff_uk_man) : diff_sd.GetNumLocalDOFs(diff_uk_man);
  std::vector<double> dummy(num_local_diff_dofs, 0.0);
  diffusion_solver_->Assemble_b(dummy);

  // Create the output vector
  ParallelSTLVector rhs(
    diff_sd.GetNumLocalDOFs(diff_uk_man), diff_sd.GetNumGlobalDOFs(diff_uk_man), mpi_comm);

  // Test the nodal source against diffusion test functions
  for (const auto& cell : grid->GetLocalCells())
  {
    const auto& M = unit_cell_matrices[cell->local_id].intV_shapeI_shapeJ;
    const auto& cell_mapping = pwld.GetCellMapping(*cell);
    const auto num_cell_nodes = cell_mapping.GetNumNodes();
    for (unsigned int gsg = 0; gsg < num_gs_groups; ++gsg)
    {
      const auto g = first_grp + gsg;
      for (size_t i = 0; i < num_cell_nodes; ++i)
      {
        const auto imap = diff_sd.MapDOF(*cell, i, diff_uk_man, 0, gsg);

        double val = 0.0;
        for (size_t j = 0; j < num_cell_nodes; ++j)
        {
          const auto jmap = transport_views[cell->local_id].MapDOF(j, 0, g);
          val += M(i, j) * q0[jmap];
        }
        rhs.SetValue(imap, val, VecOpType::ADD_VALUE);
      } // for node i
    } // for group gsg
  } // for cell

  rhs.Assemble();
  return rhs.MakeLocalVector();
}

int
SMMAcceleration::MapAssociatedFaceNode(const Vector3& node,
                                       const std::vector<Vector3>& nbr_nodes,
                                       const double epsilon)
{
  for (int j = 0; j < nbr_nodes.size(); ++j)
    if ((node - nbr_nodes[j]).NormSquare() < epsilon)
      return j;

  OpenSnLogicalError("SMM acceleration: No node of the neighbor face matches a face node.");
}

} // namespace opensn
