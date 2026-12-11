// SPDX-FileCopyrightText: 2025 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT
#include "framework/parameters/input_parameters.h"
#include "framework/logging/log.h"
#include "framework/data_types/vector_ghost_communicator/vector_ghost_communicator.h"
#include "framework/math/spatial_discretization/finite_element/piecewise_linear/piecewise_linear_continuous.h"
#include "framework/runtime.h"
#include "modules/diffusion/diffusion_mip_solver.h"
#include "modules/diffusion/diffusion_pwlc_solver.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/discrete_ordinates_problem.h"
#include "modules/linear_boltzmann_solvers/lbs_problem/compute/lbs_compute.h"
#include "modules/linear_boltzmann_solvers/lbs_problem/vecops/lbs_vecops.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/acceleration/scdsa_acceleration.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/solvers/pi_keigen_solver.h"
#include "modules/linear_boltzmann_solvers/lbs_problem/iterative_methods/iteration_logging.h"
#include <sstream>
namespace opensn
{
InputParameters
SCDSAAcceleration::GetInputParameters()
{
  auto params = DiscreteOrdinatesKEigenAcceleration::GetInputParameters();
  AddDiffusionIterationParameters(params);

  params.AddOptionalParameter("sdm", "pwld", "Spatial discretization");

  params.ConstrainParameterRange("sdm", AllowableRangeList::New({"pwld", "pwlc"}));

  params.ChangeExistingParamToOptional("name", "SCDSAAcceleration");

  return params;
}

std::shared_ptr<SCDSAAcceleration>
SCDSAAcceleration::Create(const ParameterBlock& params)
{
  return CreateObject<SCDSAAcceleration>("lbs::SCDSAAcceleration", params);
}

SCDSAAcceleration::SCDSAAcceleration(const InputParameters& params)
  : DiscreteOrdinatesKEigenAcceleration(params),
    sdm_(params.GetParamValue<std::string>("sdm")),
    l_abs_tol_(params.GetParamValue<double>("l_abs_tol")),
    max_iters_(params.GetParamValue<unsigned int>("max_iters")),
    pi_max_its_(params.GetParamValue<int>("pi_max_its")),
    pi_k_tol_(params.GetParamValue<double>("pi_k_tol"))
{
}

void
SCDSAAcceleration::CheckRequirements(std::vector<std::string>& errors) const
{
  RequireSingleGroupset(errors);
  RequireMultipleAAHSweeps(errors);
  // The PWLC correction diverges in 1D spherical geometry; the PWLD (MIP) correction converges.
  if (sdm_ == "pwlc" and do_problem_.GetGeometryType() == GeometryType::ONED_SPHERICAL)
    errors.emplace_back(GetName() + ": sdm=\"pwlc\" is not supported in 1D spherical geometry; "
                                    "use sdm=\"pwld\".");
}

void
SCDSAAcceleration::Initialize()
{
  front_wgs_solver_ = do_problem_.GetWGSSolver(front_gs_.id);
  front_wgs_context_ = std::dynamic_pointer_cast<WGSContext>(front_wgs_solver_->GetContext());
  OpenSnLogicalErrorIf(not front_wgs_context_, ": Casting failed");

  // Make UnknownManager
  const auto num_gs_groups = front_gs_.GetNumGroups();
  UnknownManager uk_man;
  uk_man.AddUnknown(UnknownType::VECTOR_N, num_gs_groups);

  // Make boundary conditions
  const auto bcs = TranslateBCs(do_problem_.GetSweepBoundaries(), DSABoundaryClosure::DIRICHLET);

  // Make xs map
  const auto matid_2_mgxs_map = PackGroupsetXS(do_problem_.GetBlockID2XSMap(),
                                               front_gs_.first_group,
                                               front_gs_.last_group,
                                               do_problem_.GetOptions().adjoint);

  // Create solver
  const auto& sdm = do_problem_.GetSpatialDiscretization();
  const auto& unit_cell_matrices = do_problem_.GetUnitCellMatrices();

  if (sdm_ == "pwld")
  {
    diffusion_solver_ = std::make_shared<DiffusionMIPSolver>(std::string(GetName() + "_WGDSA"),
                                                             sdm,
                                                             uk_man,
                                                             bcs,
                                                             matid_2_mgxs_map,
                                                             unit_cell_matrices,
                                                             false,
                                                             true);
  }
  else
  {
    const auto& sdm = do_problem_.GetSpatialDiscretization();
    pwlc_ptr_ = PieceWiseLinearContinuous::New(sdm.GetGrid());
    ghost_info_ = MakePWLDGhostInfo(sdm, do_problem_.GetUnknownManager());
    diffusion_solver_ = std::make_shared<DiffusionPWLCSolver>(std::string(GetName() + "_WGDSA"),
                                                              *pwlc_ptr_,
                                                              uk_man,
                                                              bcs,
                                                              matid_2_mgxs_map,
                                                              unit_cell_matrices,
                                                              false,
                                                              true);
  }

  auto& ds = *diffusion_solver_;
  ds.options.residual_tolerance = l_abs_tol_;
  ds.options.max_iters = max_iters_;
  ds.options.verbose = verbose_;
  ds.options.additional_options_string = petsc_options_;

  log.Log() << "Initializing diffusion solver";
  ds.Initialize();
  opensn::mpi_comm.barrier();
  log.Log() << "Done Initializing diffusion solver";

  log.Log() << "Assembling A and b";
  std::vector<double> dummy_rhs;
  if (sdm_ == "pwld")
    dummy_rhs.assign(sdm.GetNumLocalDOFs(uk_man), 0.0);
  else
    dummy_rhs.assign(pwlc_ptr_->GetNumLocalAndGhostDOFs(uk_man), 0.0);
  ds.AssembleAand_b(dummy_rhs);
  log.Log() << "Done Assembling A and b";
}

namespace
{

/// Replaces the contents of `destination` with `source`.
void
AssignFrom(std::vector<double>& destination, std::span<const double> source)
{
  destination.assign(source.begin(), source.end());
}

} // namespace

void
SCDSAAcceleration::PreExecute()
{
  AssignFrom(phi_temp_, std::as_const(phi_old_local_).Data());

  // If using multiple sweeps, the algorithm requires a delta-phi between two
  // successive iterations. This is not possible to obtain with the standard solve
  // routine.  Instead, a follow-up sweep is performed after the groupset solve, so each
  // outer iteration does one sweep more than the groupset's l_max_its.
  extra_sweep_ = front_gs_.max_iterations > 1;
}

void
SCDSAAcceleration::PrePowerIteration()
{
  AssignFrom(Sf_ell_, std::as_const(q_moments_local_).Data());
  CopyOnlyPhi0(Sf_ell_, Sf0_ell_);

  // Init old flux storage. If using a single sweep, set it to the existing flux
  if (!extra_sweep_)
    AssignFrom(phi_ell_, std::as_const(phi_old_local_).Data());
}

double
SCDSAAcceleration::PostPowerIteration()
{
  // Lambda for the creation of scattering sources but the
  // input vector is only the zeroth moment
  auto SetLBSScatterSourcePhi0 = [this](const std::vector<double>& input,
                                        const bool additive,
                                        const bool suppress_wg_scat = false)
  {
    ProjectBackPhi0(input, phi_temp_);
    solver_->SetLBSScatterSource(phi_temp_, additive, suppress_wg_scat);
  };

  if (extra_sweep_)
  {
    // Set the old flux to the flux before the last sweep
    AssignFrom(phi_ell_, std::as_const(phi_new_local_).Data());

    // Do an extra sweep
    q_moments_local_.Assign(Sf_ell_);
    solver_->SetLBSScatterSource(std::as_const(phi_old_local_).Data(), true);
    front_wgs_context_->ApplyInverseTransportOperator(SourceFlags());
  }

  // Store the intermediate flux. The transport flux stays discontinuous: the low-order solution is
  // only ever added to it as a correction, so that a continuous (pwlc) diffusion discretization
  // does not change the transport fixed point.
  AssignFrom(phi_star_, std::as_const(phi_new_local_).Data());
  const auto CorrectedFlux = [this](const std::vector<double>& epsilon)
  {
    std::vector<double> correction(phi_star_.size(), 0.0);
    ProjectBackPhi0(epsilon, correction);
    return phi_star_ + correction;
  };

  // Power Iteration Acceleration
  solver_->SetLBSScatterSource(phi_star_ - phi_ell_, false);
  CopyOnlyPhi0(std::as_const(q_moments_local_).Data(), Ss0_res_);

  double production_k = ComputeFissionProduction(do_problem_, phi_new_local_.ConstBlocks());

  for (const auto& vec : {&epsilon_k_, &epsilon_kp1_})
  {
    vec->resize(Ss0_res_.size());
    std::fill(vec->begin(), vec->end(), 0.0);
  }

  double lambda_k = solver_->GetEigenvalue();
  double lambda_kp1 = lambda_k;

  for (int k = 0; k < pi_max_its_; ++k)
  {
    phi_temp_ = CorrectedFlux(epsilon_k_);
    solver_->SetLBSFissionSource(phi_temp_, false);
    do_problem_.ScaleQMoments(1.0 / lambda_k);

    CopyOnlyPhi0(std::as_const(q_moments_local_).Data(), Sf0_aux_);

    // Inner iterations seem extremely wasteful. Set this to 1 iteration here for further
    // investigation.
    for (int i = 0; i < 1; ++i)
    {
      SetLBSScatterSourcePhi0(epsilon_k_, false, true);

      CopyOnlyPhi0(std::as_const(q_moments_local_).Data(), Ss0_);

      // Solve the diffusion system
      diffusion_solver_->Assemble_b(Ss0_ + Sf0_aux_ + Ss0_res_ - Sf0_ell_);
      diffusion_solver_->Solve(epsilon_kp1_, true);

      epsilon_k_ = epsilon_kp1_;
    }

    phi_old_local_.Assign(CorrectedFlux(epsilon_kp1_));

    const double production_kp1 =
      ComputeFissionProduction(do_problem_, phi_old_local_.ConstBlocks());

    lambda_kp1 = production_kp1 / (production_k / lambda_k);

    const double lambda_change = std::fabs(lambda_kp1 / lambda_k - 1.0);
    const bool converged = lambda_change < pi_k_tol_;
    const auto status = IterationStatusFromSolve(converged, k + 1 == pi_max_its_);
    if (verbose_ >= 1)
    {
      std::ostringstream out;
      out << "PISCDSA iteration = " << k;
      AppendNumericField(out, "lambda", lambda_kp1, Fixed(7));
      AppendNumericField(out, "lambda_change", lambda_change, Scientific(6));
      if (status != IterationStatus::NONE)
        out << ", status = " << IterationStatusName(status);
      log.Log() << no_wrap << out.str();
    }

    if (converged)
      break;

    lambda_k = lambda_kp1;
    epsilon_k_ = epsilon_kp1_;
    production_k = production_kp1;
  } // acceleration loop

  phi_new_local_.Assign(CorrectedFlux(epsilon_kp1_));
  LBSVecOps::GSScopedCopyPrimarySTLvectors(
    do_problem_, front_gs_, PhiSTLOption::PHI_NEW, PhiSTLOption::PHI_OLD);

  return lambda_kp1;
}
} // namespace opensn
