// SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/acceleration/coarse_scdsa_acceleration.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/acceleration/acceleration.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/acceleration/coarse_mesh_tools.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/discrete_ordinates_problem.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/iterative_methods/ags_linear_solver.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep/angle_aggregation/angle_aggregation.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/solvers/pi_keigen_solver.h"
#include "modules/linear_boltzmann_solvers/lbs_problem/compute/lbs_compute.h"
#include "framework/logging/log.h"
#include "framework/materials/multi_group_xs/multi_group_xs.h"
#include "framework/math/spatial_discretization/spatial_discretization.h"
#include "framework/mesh/mesh/mesh.h"
#include "framework/mpi/mpi_utils.h"
#include "framework/parameters/input_parameters.h"
#include "framework/runtime.h"
#include "framework/utils/error.h"
#include <algorithm>
#include <array>
#include <cmath>
#include <iomanip>
#include <limits>
#include <numeric>
#include <set>
#include <sstream>
#include <stdexcept>

namespace opensn
{
namespace
{

/// Within-group iterations of the transport passes may stop early only at round-off.
constexpr double transport_pass_tolerance = 1.0e-12;
constexpr int max_newton_iterations = 20;
/// Newton stops when a step changes the coarse correction by less than this fraction of the
/// largest coarse scalar flux, and 1 / k by less than newton_mu_tolerance of itself.
constexpr double newton_eps_tolerance = 1.0e-12;
constexpr double newton_mu_tolerance = 1.0e-13;
/// The coarse solve reuses the factored Newton matrix (a chord iteration) while 1 / k is within
/// chord_mu_tolerance of its value at the factorization and each step is at most
/// chord_contraction of the previous one.
constexpr double chord_mu_tolerance = 1.0e-2;
constexpr double chord_contraction = 0.5;
/// Convergence requires the last correction to be below this factor times the power-iteration
/// tolerance, relative to the coarse flux. At a transport eigenpair the correction vanishes with
/// the residual (1e-11 at fission_source_tol 1e-8). A spurious fixed point of an unstable
/// iteration, seen on coarse cells many mean free paths thick next to vacuum, keeps a correction of
/// the order of the flux (10 there).
constexpr double correction_convergence_factor = 100.0;
/// A correction may not take a coarse value below -positivity_tolerance times the largest one.
constexpr double positivity_tolerance = 1.0e-3;
/// A correction that would have to be shortened below this fraction is skipped.
constexpr double min_correction_step = 1.0e-2;
/// Relative shifts of k above the Newton eigenvalue with which shifted inverse iteration looks for
/// the fundamental mode, in order, when Newton fails or finds a mode that changes sign.
constexpr double fundamental_shifts[] = {1.0e-3, 1.0e-2, 1.0e-1};
/// Shifted inverse iteration stops when its correction changes by less than this fraction of the
/// largest coarse scalar flux, or after max_inverse_iterations, and Newton refines the result.
constexpr double inverse_iteration_tolerance = 1.0e-8;
constexpr int max_inverse_iterations = 100;

} // namespace

InputParameters
CoarseSCDSAAcceleration::GetInputParameters()
{
  auto params = DiscreteOrdinatesKEigenAcceleration::GetInputParameters();
  AddCoarseMeshParameter(
    params, "The coarse-cell coefficients are volume averages of the material cross sections.");
  AddCoarseGroupsParameter(params);
  params.AddOptionalParameter(
    "prolongation_radius",
    1.5,
    "Radius of the prolongation kernels, in coarse-cell extents along each axis. Radii below "
    "about 1.5 make the correction change over about one coarse cell, which is unstable on "
    "optically thick coarse cells.");
  params.ConstrainParameterRange("prolongation_radius", AllowableRangeLowLimit::New(0.5));
  params.AddOptionalParameter(
    "max_coarse_cell_mfp",
    3.0,
    "Largest optical thickness of a coarse cell along each axis, in transport mean free paths of "
    "the cell's homogenized material weighted by its infinite-medium spectrum. Thicker coarse "
    "cells "
    "are split into equal intervals along that axis. A coarse cell many mean free paths thick "
    "cannot represent the error modes between one mean free path and its size, which a sweep "
    "barely damps, and next to vacuum the correction is then unstable. Zero keeps the coarse "
    "cells of coarse_mesh.");
  params.ConstrainParameterRange("max_coarse_cell_mfp", AllowableRangeLowLimit::New(0.0));
  params.ChangeExistingParamToOptional("name", "CoarseSCDSAAcceleration");
  params.ChangeExistingParamToOptional(
    "verbose", false, "If true, prints the coarse solve of each correction.");
  params.ChangeExistingParamToOptional(
    "petsc_options",
    std::string(""),
    "PETSc options for the coarse direct solver, prefixed by the accelerator name and an "
    "underscore.");
  params.ChangeExistingParamToOptional("l_abs_tol", 1.0e-10, "Not used by this method.");
  params.ChangeExistingParamToOptional("max_iters", 100, "Not used by this method.");
  params.ChangeExistingParamToOptional("pi_max_its", 50, "Not used by this method.");
  params.ChangeExistingParamToOptional("pi_k_tol", 1.0e-10, "Not used by this method.");
  return params;
}

std::shared_ptr<CoarseSCDSAAcceleration>
CoarseSCDSAAcceleration::Create(const ParameterBlock& params)
{
  return CreateObject<CoarseSCDSAAcceleration>("lbs::CoarseSCDSAAcceleration", params);
}

CoarseSCDSAAcceleration::CoarseSCDSAAcceleration(const InputParameters& params)
  : DiscreteOrdinatesKEigenAcceleration(params),
    coarse_mesh_spec_(
      ParseCoarseMeshSpec(params.GetParam("coarse_mesh"), "CoarseSCDSAAcceleration")),
    prolongation_radius_(params.GetParamValue<double>("prolongation_radius")),
    max_coarse_cell_mfp_(params.GetParamValue<double>("max_coarse_cell_mfp")),
    num_groups_(do_problem_.GetNumGroups()),
    group_aggregation_size_(
      ParseCoarseGroups(params.GetParam("coarse_groups"), num_groups_, "CoarseSCDSAAcceleration")),
    num_coarse_groups_((num_groups_ + group_aggregation_size_ - 1) / group_aggregation_size_)
{
}

CoarseSCDSAAcceleration::~CoarseSCDSAAcceleration()
{
  for (Mat* mat : {&L_, &F_, &J_})
    if (*mat)
      OpenSnPETScCall(MatDestroy(mat));
  for (Vec* vec : {&p_, &f_star_, &residual_source_})
    if (*vec)
      OpenSnPETScCall(VecDestroy(vec));
  if (ksp_)
    OpenSnPETScCall(KSPDestroy(&ksp_));
}

void
CoarseSCDSAAcceleration::CheckRequirements(std::vector<std::string>& errors) const
{
  // As for CMFD: in 1D spherical geometry the face areas and the cell volumes are in different
  // measures, so the coarse balance is inconsistent.
  if (do_problem_.GetGeometryType() == GeometryType::ONED_SPHERICAL)
    errors.emplace_back(GetName() + " is not supported in 1D spherical geometry.");
  // The radial weight of 1D cylindrical cells is not that of the 2D RZ measure used below.
  if (do_problem_.GetGeometryType() == GeometryType::ONED_CYLINDRICAL)
    errors.emplace_back(GetName() + " is not supported in 1D cylindrical geometry.");
  CheckCoarseMeshSpec(coarse_mesh_spec_, GetName(), errors);

  // The residual is the scattering source of the last sweep, which is known only for a classic
  // Richardson sweep with nothing applied after it.
  for (const auto& groupset : groupsets_)
  {
    if (groupset.iterative_method != LinearSystemSolver::IterativeMethod::CLASSIC_RICHARDSON)
      errors.emplace_back(GetName() + " requires the classic_richardson inner solver (groupset " +
                          std::to_string(groupset.id) + ").");
    if (groupset.apply_wgdsa or groupset.apply_tgdsa)
      errors.emplace_back(GetName() + " cannot be combined with WGDSA or TGDSA (groupset " +
                          std::to_string(groupset.id) + ").");
  }
  if (do_problem_.GetOptions().csda_enabled)
    errors.emplace_back(GetName() + " does not support CSDA problems.");
  const auto& max_ags = do_problem_.GetOptions().max_ags_iterations;
  if (do_problem_.GetNumGroupsets() > 1 and max_ags.has_value() and *max_ags != 1)
    errors.emplace_back(GetName() + " requires one pass over the groupsets per power iteration; "
                                    "leave max_ags_iterations unset or set it to 1.");

  const bool adjoint = do_problem_.GetOptions().adjoint;
  for (const auto& [block_id, xs] : do_problem_.GetBlockID2XSMap())
  {
    if (not xs->DiffusionInitialized() or xs->GetSigmaTransport(adjoint).size() < num_groups_)
    {
      errors.emplace_back(GetName() + " requires diffusion data for material block " +
                          std::to_string(block_id) + ".");
      continue;
    }
    for (unsigned int g = 0; g < num_groups_; ++g)
      if (const double sigma_tr = xs->GetSigmaTransport(adjoint)[g];
          not std::isfinite(sigma_tr) or sigma_tr < 0.0)
      {
        errors.emplace_back(GetName() +
                            " requires finite non-negative transport cross "
                            "sections; material block " +
                            std::to_string(block_id) + ", group " + std::to_string(g) +
                            " is invalid.");
        break;
      }
  }

#if not defined(PETSC_HAVE_SUPERLU_DIST) and not defined(PETSC_HAVE_MUMPS)
  // The bordered coarse matrix has a zero diagonal entry, which PETSc's own LU does not pivot.
  errors.emplace_back(GetName() + " requires PETSc with SuperLU_DIST or MUMPS.");
#endif
}

void
CoarseSCDSAAcceleration::Initialize()
{
  const auto& grid = *do_problem_.GetGrid();
  coarse_mesh_ = BuildCoarseMesh(coarse_mesh_spec_, grid, "Coarse SCDSA");
  // The identity coarse mesh keeps one coarse cell per transport cell, so it merges no slivers.
  if (coarse_mesh_spec_.type != "identity")
    MergeSliverCoarseCells(grid, coarse_mesh_, GetName());

  node_offsets_.assign(grid.GetLocalCellCount(), 0);
  num_local_nodes_ = 0;
  const auto& views = do_problem_.GetCellTransportViews();
  for (const auto& cell : grid.GetLocalCells())
  {
    node_offsets_[cell->local_id] = num_local_nodes_;
    num_local_nodes_ += static_cast<std::size_t>(views[cell->local_id].GetNumNodes());
  }

  coarse_xs_ = HomogenizeCoarseMeshXS(do_problem_, coarse_mesh_);
  if (SplitThickCoarseCells(grid, coarse_mesh_, coarse_xs_, max_coarse_cell_mfp_, GetName()))
    coarse_xs_ = HomogenizeCoarseMeshXS(do_problem_, coarse_mesh_);
  // The diffusion coupling of a face on which both coarse centroids lie is undefined. The geometry
  // is rejected on every rank, after the merge and the split that change the coarse cells.
  if (const auto degenerate_faces = coarse_mesh_.CountFacesWithBothCentroidsOnFace();
      degenerate_faces > 0)
    throw std::invalid_argument(
      GetName() + " coarse_mesh: " + std::to_string(degenerate_faces) +
      " coarse-face sides lie between two coarse cells whose centroids are both on the face, so "
      "the face has no diffusion coupling. Split the nonconvex coarse regions.");
  auto collapsed = CollapseCoarseMeshXS(coarse_xs_, group_aggregation_size_, GetName());
  collapsed_xs_ = std::move(collapsed.cells);
  spectra_ = std::move(collapsed.spectra);
  NumberUnknowns();
  prolongation_ = std::make_unique<CoarseMeshProlongation>(
    grid, coarse_mesh_, num_groups_, BuildBoundarySites(), prolongation_radius_);
  CreateLinearSystem();
  AssembleOperators();
  factor_valid_ = false;

  log.Log() << no_wrap << GetName() << ": " << coarse_mesh_.NumGlobalCells() << " coarse cells, "
            << num_coarse_groups_ << " coarse groups, " << num_unknowns_ << " coarse unknowns";
}

void
CoarseSCDSAAcceleration::PreExecute()
{
  sweeps_per_update_ = solver_->GetSweepsPerUpdate();
  outer_iteration_ = 0;
  num_skipped_corrections_ = 0;
  num_factorizations_ = 0;
  num_shortened_corrections_ = 0;
  last_correction_applied_ = true;
  last_correction_size_ = 0.0;
  warned_nonvanishing_correction_ = false;
  checked_kernel_coverage_ = false;
}

bool
CoarseSCDSAAcceleration::AllowsPowerIterationConvergence() const
{
  if (not last_correction_applied_)
    return false;
  const double fission_source_tol = solver_->GetFissionSourceTolerance();
  const double tolerance = fission_source_tol > 0.0 ? fission_source_tol : solver_->GetKTolerance();
  if (last_correction_size_ <= correction_convergence_factor * std::max(tolerance, 1.0e-12))
    return true;
  if (not warned_nonvanishing_correction_)
  {
    warned_nonvanishing_correction_ = true;
    log.Log0Warning()
      << GetName() << ": k and the fission source have converged, but the coarse correction is "
      << last_correction_size_
      << " times the coarse flux, so the iterate is not a transport eigenpair. The iteration is "
         "unstable on this coarse mesh, which happens on coarse cells many mean free paths thick, "
         "most often next to vacuum boundaries. The power iteration continues. Use thinner coarse "
         "cells, a prolongation_radius of 1.5 or more, or anderson_depth on the power iteration.";
  }
  return false;
}

void
CoarseSCDSAAcceleration::ConfigureTransportSolve(const unsigned int max_iterations) const
{
  for (std::size_t gsid = 0; gsid < do_problem_.GetNumGroupsets(); ++gsid)
    do_problem_.SetWGSSolveSettings(gsid, max_iterations, transport_pass_tolerance);
}

void
CoarseSCDSAAcceleration::PrePowerIteration()
{
  // With one sweep per update the owning solver's pass is the last pass. Otherwise it does the
  // first m - 1 sweeps of every groupset and PostPowerIteration does the last pass.
  if (outer_iteration_ == 0)
    ConfigureTransportSolve(sweeps_per_update_ == 1 ? 1 : sweeps_per_update_ - 1);
  production_before_ = ComputeFissionProduction(do_problem_, phi_old_local_);
  fission_source0_ = ExtractPhi0(q_moments_local_);
  if (sweeps_per_update_ == 1)
  {
    phi0_before_last_pass_ = ExtractPhi0(phi_old_local_);
    lagged_inflow_before_ = LaggedInflow();
  }
}

double
CoarseSCDSAAcceleration::PostPowerIteration()
{
  ++outer_iteration_;
  if (sweeps_per_update_ > 1)
  {
    // Each groupset solve left phi_old equal to phi_new, and the source moments as they were: the
    // fission source of this update.
    phi0_before_last_pass_ = ExtractPhi0(phi_new_local_);
    lagged_inflow_before_ = LaggedInflow();
    ConfigureTransportSolve(1);
    do_problem_.GetAGSSolver()->Solve();
    ConfigureTransportSolve(sweeps_per_update_ - 1);
  }
  // The eigenvalue whose fission source this update used.
  const double k_previous = solver_->GetEigenvalue();

  // Scattering residual of the last pass. Groupset k's sweep used the new flux of the groupsets
  // before it and the flux before the pass of itself and the groupsets after it, so its residual is
  // the scattering source of the change in groupsets k and later.
  std::vector<double> phi0_change = ExtractPhi0(phi_new_local_);
  for (std::size_t i = 0; i < phi0_change.size(); ++i)
    phi0_change[i] -= phi0_before_last_pass_[i];
  std::vector<double> work(phi_new_local_.size(), 0.0);
  SetPhi0(phi0_change, work);
  std::fill(q_moments_local_.begin(), q_moments_local_.end(), 0.0);
  const auto set_source = do_problem_.GetActiveSetSourceFunction();
  const auto& views = do_problem_.GetCellTransportViews();
  const auto num_moments = do_problem_.GetNumMoments();
  for (const auto& groupset : groupsets_)
  {
    set_source(
      groupset, q_moments_local_, work, APPLY_AGS_SCATTER_SOURCES | APPLY_WGS_SCATTER_SOURCES);
    for (const auto& cell : do_problem_.GetGrid()->GetLocalCells())
    {
      const auto& view = views[cell->local_id];
      for (int i = 0; i < view.GetNumNodes(); ++i)
        for (unsigned int m = 0; m < num_moments; ++m)
          for (auto g = groupset.first_group; g <= groupset.last_group; ++g)
            work[view.MapDOF(i, m, g)] = 0.0;
    }
  }
  auto residual0 = ExtractPhi0(q_moments_local_);
  for (std::size_t i = 0; i < residual0.size(); ++i)
    residual0[i] -= fission_source0_[i];
  // The lagged angular fluxes the pass read differ from those it wrote. The change of their inward
  // current is a surface source of the error in the reading cell. It is spread uniformly over the
  // cell, which the restriction to coarse-cell integrals does not see.
  {
    const auto inflow_after = LaggedInflow();
    const auto& unit_cell_matrices = do_problem_.GetUnitCellMatrices();
    for (const auto& cell : do_problem_.GetGrid()->GetLocalCells())
    {
      const auto& intV_shapeI = unit_cell_matrices[cell->local_id].intV_shapeI;
      const double volume = std::accumulate(intV_shapeI.begin(), intV_shapeI.end(), 0.0);
      const auto num_nodes = static_cast<std::size_t>(views[cell->local_id].GetNumNodes());
      for (unsigned int g = 0; g < num_groups_; ++g)
      {
        const auto index = static_cast<std::size_t>(cell->local_id) * num_groups_ + g;
        const double density = (inflow_after[index] - lagged_inflow_before_[index]) / volume;
        if (density == 0.0)
          continue;
        for (std::size_t i = 0; i < num_nodes; ++i)
          residual0[(node_offsets_[cell->local_id] + i) * num_groups_ + g] += density;
      }
    }
  }
  std::fill(work.begin(), work.end(), 0.0);
  SetPhi0(residual0, work);
  RestrictToVec(work, residual_source_);
  solver_->SetLBSFissionSource(phi_new_local_, false);
  RestrictToVec(q_moments_local_, f_star_);

  // Mean coarse flux, for the scale of the Newton stopping test and the positivity guard. In 2D RZ
  // the restriction gives the mean flux times the mean radius, so it is divided by the latter.
  auto coarse_phi =
    RestrictScalarFluxToCoarseMesh(do_problem_, 0, num_groups_, coarse_mesh_, phi_new_local_);
  if (do_problem_.GetGeometryType() == GeometryType::TWOD_CYLINDRICAL)
    for (const auto& coarse_cell : coarse_mesh_.LocalCells())
      for (unsigned int g = 0; g < num_groups_; ++g)
        coarse_phi[coarse_cell.local_id * num_groups_ + g] *=
          coarse_cell.volume / coarse_xs_.volumes[coarse_cell.local_id];
  double local_scale = 0.0;
  for (const double value : coarse_phi)
    local_scale = std::max(local_scale, std::fabs(value));
  double scale = 0.0;
  opensn::mpi_comm.all_reduce(local_scale, scale, mpi::op::max<double>());

  // Keeps the transport iterate and its power-iteration eigenvalue.
  const auto skip = [&](const std::string& reason)
  {
    ++num_skipped_corrections_;
    last_correction_applied_ = false;
    log.Log0Warning() << GetName() << ": " << reason << " in power iteration " << outer_iteration_
                      << ". The correction is skipped.";
    phi_old_local_ = phi_new_local_;
    return k_previous * ComputeFissionProduction(do_problem_, phi_new_local_) / production_before_;
  };

  double mu = 0.0;
  std::vector<double> eps;
  const bool solved = SolveCorrection(k_previous, scale, mu, eps);
  // The fundamental mode is positive. A correction that makes the coarse flux strongly negative
  // steers the power iteration toward a higher mode, which it then converges to: in a 1-mfp
  // checkerboard of fuel, scatterer, and absorber this gave k = 0.068 instead of 0.224, with 40% of
  // the flux negative. Such a correction is shortened to the largest step that keeps every coarse
  // value above -positivity_tolerance times the largest one. Early corrections from a flat flux
  // need this next to vacuum, where they are large. Converged corrections are never shortened.
  // The test applies to the coarse values, the restricted flux of each coarse cell and transport
  // group plus its correction. The prolongation blends the corrections of neighboring coarse cells,
  // so the corrected nodal flux and its coarse-cell averages can still fall below the floor. After
  // the prolongation only the fission production of the corrected flux is checked.
  const auto positive_step = [&](const std::vector<double>& correction)
  {
    double local_step = 1.0;
    for (const auto& coarse_cell : coarse_mesh_.LocalCells())
      for (unsigned int g = 0; g < num_groups_; ++g)
      {
        const auto c = coarse_cell.local_id;
        const double value = coarse_phi[c * num_groups_ + g];
        const double change =
          spectra_[c][g] * correction[c * num_coarse_groups_ + g / group_aggregation_size_];
        const double floor = -positivity_tolerance * scale;
        if (value + change < floor and change < 0.0)
          local_step = std::min(local_step, std::max(0.0, (value - floor) / -change));
      }
    double global_step = 1.0;
    opensn::mpi_comm.all_reduce(local_step, global_step, mpi::op::min<double>());
    return global_step;
  };
  double step = solved ? positive_step(eps) : 0.0;
  // Newton converges to the eigenpair nearest its start, 1 / k_previous. The power-iteration k
  // approaches the fundamental from below, so when the two largest k are close, Newton can find the
  // second mode, whose correction changes sign. In two fuel slabs coupled through 4 to 6 mfp of
  // scatterer (dominance ratio 0.9992 to 0.9994) every correction found it. Shifted inverse
  // iteration converges to the mode whose k is nearest a shift above the Newton k, which is the
  // fundamental once the shift passes the midpoint of the two largest k.
  if (step < min_correction_step)
  {
    const double k_base = solved ? std::max(1.0 / mu, k_previous) : k_previous;
    for (const double shift : fundamental_shifts)
    {
      double mu_fundamental = 0.0;
      std::vector<double> eps_fundamental;
      if (not SolveCorrection(
            k_previous, scale, mu_fundamental, eps_fundamental, k_base * (1.0 + shift)))
        continue;
      const double step_fundamental = positive_step(eps_fundamental);
      if (step_fundamental < min_correction_step)
        continue;
      if (verbose_)
        log.Log0() << GetName() << ": shifted inverse iteration (shift " << shift
                   << ") found k = " << 1.0 / mu_fundamental << " in power iteration "
                   << outer_iteration_;
      mu = mu_fundamental;
      eps = std::move(eps_fundamental);
      step = step_fundamental;
      break;
    }
  }
  if (step < min_correction_step)
    return skip(solved ? "the coarse solution changes sign" : "the coarse solve failed");
  if (step < 1.0)
  {
    for (double& value : eps)
      value *= step;
    ++num_shortened_corrections_;
  }

  double local_eps = 0.0;
  for (const double value : eps)
    local_eps = std::max(local_eps, std::fabs(value));
  double global_eps = 0.0;
  opensn::mpi_comm.all_reduce(local_eps, global_eps, mpi::op::max<double>());
  last_correction_size_ = scale > 0.0 ? global_eps / scale : 0.0;
  if (verbose_)
    log.Log0() << GetName() << ": relative correction " << last_correction_size_;

  // Add the prolonged correction to the scalar flux and to the lagged angular fluxes.
  std::fill(work.begin(), work.end(), 0.0);
  const auto& sdm = do_problem_.GetSpatialDiscretization();
  // Each coarse group's correction is spread over its transport groups with the cell's spectrum.
  std::vector<double> eps_groups(coarse_mesh_.NumLocalCells() * num_groups_, 0.0);
  for (const auto& coarse_cell : coarse_mesh_.LocalCells())
    for (unsigned int g = 0; g < num_groups_; ++g)
      eps_groups[coarse_cell.local_id * num_groups_ + g] =
        spectra_[coarse_cell.local_id][g] *
        eps[coarse_cell.local_id * num_coarse_groups_ + g / group_aggregation_size_];
  // The prolongation changes only the zeroth moments. They are restored from this copy if the
  // corrected flux is rejected. Subtracting the correction would restore them only to round-off,
  // and not at all where the corrected value is not finite.
  const auto phi0_uncorrected = ExtractPhi0(phi_new_local_);
  const auto uncovered = prolongation_->Prolong(
    eps_groups,
    [&sdm](const Cell& cell) { return sdm.GetCellMapping(cell).GetNodeLocations(); },
    [&](const std::uint32_t cell_local_id,
        const std::size_t node,
        const unsigned int g,
        const double value)
    {
      const auto dof = views[cell_local_id].MapDOF(node, 0, g);
      phi_new_local_[dof] += value;
      work[dof] = value;
    });
  std::size_t total_uncovered = 0;
  opensn::mpi_comm.all_reduce(uncovered, total_uncovered, mpi::op::sum<std::size_t>());
  // The uncovered nodes depend only on the meshes, so the first prolongation of a solve reports
  // them.
  if (total_uncovered > 0 and not checked_kernel_coverage_)
    log.Log0Warning() << GetName() << ": " << total_uncovered
                      << " transport nodes lie outside every prolongation kernel and take the "
                         "value of their coarse cell. Increase prolongation_radius.";
  checked_kernel_coverage_ = true;
  // The coarse problem conserves the coarse fission production, but the prolonged correction can
  // still leave a fine-mesh production that is not positive where the coarse model is poor.
  const double production_after = ComputeFissionProduction(do_problem_, phi_new_local_);
  if (not(production_after > 0.0) or not std::isfinite(production_after))
  {
    SetPhi0(phi0_uncorrected, phi_new_local_);
    return skip("the corrected flux has no positive fission production");
  }
  last_correction_applied_ = true;
  // The next sweep reads the old lagged fluxes, which the last pass left equal to the new ones.
  for (const auto& groupset : groupsets_)
    if (groupset.angle_agg and groupset.angle_agg->HasLocalDelayedAngularFlux())
    {
      ApplyDSACorrectionToDelayedAngularFlux(do_problem_, groupset, work);
      groupset.angle_agg->SetOldDelayedAngularDOFsFromSTLVector(
        groupset.angle_agg->GetNewDelayedAngularDOFsAsSTLVector());
    }
  phi_old_local_ = phi_new_local_;

  // A shortened correction does not carry the coarse eigenvalue, so k is the power-iteration
  // estimate of the corrected flux.
  const double k = step < 1.0 ? k_previous * ComputeFissionProduction(do_problem_, phi_new_local_) /
                                  production_before_
                              : 1.0 / mu;
  if (verbose_)
    log.Log() << no_wrap << GetName() << ": power iteration " << outer_iteration_
              << ", k = " << std::setprecision(10) << k << " (previous k " << k_previous << ")";
  return k;
}

PetscInt
CoarseSCDSAAcceleration::MapDOF(const uint64_t coarse_cell_global_id, const unsigned int g) const
{
  const PetscInt first =
    coarse_mesh_.HasLocalCoarseCell(coarse_cell_global_id)
      ? first_local_unknown_ +
          static_cast<PetscInt>(
            coarse_mesh_.LocalCellFromGlobalID(coarse_cell_global_id).local_id) *
            static_cast<PetscInt>(num_coarse_groups_)
      : neighbor_first_unknown_.at(coarse_cell_global_id);
  return first + static_cast<PetscInt>(g);
}

std::vector<double>
CoarseSCDSAAcceleration::ExtractPhi0(const std::vector<double>& phi) const
{
  const auto G = static_cast<std::size_t>(num_groups_);
  std::vector<double> phi0(num_local_nodes_ * G, 0.0);
  const auto& views = do_problem_.GetCellTransportViews();
  for (const auto& cell : do_problem_.GetGrid()->GetLocalCells())
  {
    const auto& view = views[cell->local_id];
    for (int i = 0; i < view.GetNumNodes(); ++i)
    {
      const auto offset = (node_offsets_[cell->local_id] + static_cast<std::size_t>(i)) * G;
      for (std::size_t g = 0; g < G; ++g)
        phi0[offset + g] = phi[view.MapDOF(i, 0, static_cast<unsigned int>(g))];
    }
  }
  return phi0;
}

void
CoarseSCDSAAcceleration::SetPhi0(const std::vector<double>& phi0, std::vector<double>& phi) const
{
  const auto G = static_cast<std::size_t>(num_groups_);
  const auto& views = do_problem_.GetCellTransportViews();
  for (const auto& cell : do_problem_.GetGrid()->GetLocalCells())
  {
    const auto& view = views[cell->local_id];
    for (int i = 0; i < view.GetNumNodes(); ++i)
    {
      const auto offset = (node_offsets_[cell->local_id] + static_cast<std::size_t>(i)) * G;
      for (std::size_t g = 0; g < G; ++g)
        phi[view.MapDOF(i, 0, static_cast<unsigned int>(g))] = phi0[offset + g];
    }
  }
}

std::vector<double>
CoarseSCDSAAcceleration::LaggedInflow() const
{
  const auto& grid = *do_problem_.GetGrid();
  const auto& sdm = do_problem_.GetSpatialDiscretization();
  const auto& unit_cell_matrices = do_problem_.GetUnitCellMatrices();
  std::vector<double> inflow(grid.GetLocalCellCount() * num_groups_, 0.0);
  for (const auto& groupset : groupsets_)
  {
    if (not groupset.angle_agg or not groupset.angle_agg->HasLocalDelayedAngularFlux())
      continue;
    const auto first_group = groupset.first_group;
    groupset.angle_agg->TallyDelayedIncomingCurrent(
      false,
      [&](const std::uint32_t cell_local_id,
          const unsigned int face,
          const unsigned int face_node,
          const unsigned int group_idx,
          const double current)
      {
        // The current is nodal: its integral over the face is current * int_f b_j.
        const auto& cell = *grid.GetLocalCells()[cell_local_id];
        const auto& cell_mapping = sdm.GetCellMapping(cell);
        const auto& face_mass = unit_cell_matrices[cell_local_id].intS_shapeI_shapeJ[face];
        const auto j = cell_mapping.MapFaceNode(face, face_node);
        double node_area = 0.0;
        for (std::size_t fi = 0; fi < cell_mapping.GetNumFaceNodes(face); ++fi)
          node_area += face_mass(cell_mapping.MapFaceNode(face, fi), j);
        inflow[static_cast<std::size_t>(cell_local_id) * num_groups_ + first_group + group_idx] +=
          node_area * current;
      });
  }
  return inflow;
}

void
CoarseSCDSAAcceleration::RestrictToVec(const std::vector<double>& phi, Vec out) const
{
  // The restriction sums the transport groups of each coarse group.
  const auto averages = RestrictScalarFluxToCoarseMesh(
    do_problem_, 0, num_groups_, group_aggregation_size_, coarse_mesh_, phi);
  OpenSnPETScCall(VecSet(out, 0.0));
  for (const auto& coarse_cell : coarse_mesh_.LocalCells())
    for (unsigned int g = 0; g < num_coarse_groups_; ++g)
      OpenSnPETScCall(
        VecSetValue(out,
                    MapDOF(coarse_cell.global_id, g),
                    averages[coarse_cell.local_id * num_coarse_groups_ + g] * coarse_cell.volume,
                    INSERT_VALUES));
  OpenSnPETScCall(VecAssemblyBegin(out));
  OpenSnPETScCall(VecAssemblyEnd(out));
}

void
CoarseSCDSAAcceleration::NumberUnknowns()
{
  const int rank = opensn::mpi_comm.rank();
  const auto local_cells = static_cast<std::uint64_t>(coarse_mesh_.NumLocalCells());
  std::vector<std::uint64_t> counts(opensn::mpi_comm.size(), 0);
  opensn::mpi_comm.all_gather(local_cells, counts);
  std::uint64_t first_cell = 0;
  for (int r = 0; r < rank; ++r)
    first_cell += counts[r];
  first_local_unknown_ = static_cast<PetscInt>(first_cell * num_coarse_groups_);

  neighbor_diffusion_.clear();
  neighbor_first_unknown_.clear();
  std::map<int, std::set<uint64_t>> request_sets;
  for (const auto& coarse_cell : coarse_mesh_.LocalCells())
    for (const auto& face : coarse_cell.faces)
      if (face.has_neighbor and face.neighbor_partition_id != rank)
        request_sets[face.neighbor_partition_id].insert(face.neighbor_id);
  std::map<int, std::vector<uint64_t>> requests;
  for (const auto& [pid, ids] : request_sets)
    requests[pid] = {ids.begin(), ids.end()};
  const auto received_requests = MapAllToAll(requests);
  // Each response holds the neighbor's first unknown and then its diffusion coefficients.
  std::map<int, std::vector<double>> responses;
  for (const auto& [pid, ids] : received_requests)
    for (const auto id : ids)
    {
      const auto local_id = coarse_mesh_.LocalCellFromGlobalID(id).local_id;
      auto& response = responses[pid];
      response.push_back(
        static_cast<double>(first_local_unknown_ + static_cast<PetscInt>(local_id) *
                                                     static_cast<PetscInt>(num_coarse_groups_)));
      const auto& diffusion = collapsed_xs_[local_id].diffusion;
      response.insert(response.end(), diffusion.begin(), diffusion.end());
    }
  const auto received = MapAllToAll(responses);
  const std::size_t record = num_coarse_groups_ + 1;
  for (const auto& [pid, ids] : requests)
  {
    const auto& values = received.at(pid);
    OpenSnLogicalErrorIf(values.size() != ids.size() * record,
                         GetName() + ": invalid neighbor exchange buffer.");
    for (std::size_t i = 0; i < ids.size(); ++i)
    {
      neighbor_first_unknown_[ids[i]] = static_cast<PetscInt>(values[i * record]);
      neighbor_diffusion_[ids[i]].assign(
        values.begin() + static_cast<std::ptrdiff_t>(i * record + 1),
        values.begin() + static_cast<std::ptrdiff_t>((i + 1) * record));
    }
  }
}

double
CoarseSCDSAAcceleration::FaceCoupling(const CoarseCell& coarse_cell,
                                      const CoarseFace& face,
                                      const unsigned int g) const
{
  const double owner_diffusion = collapsed_xs_[coarse_cell.local_id].diffusion[g];
  // Straight faces: the integral of r over the face is its length times the radius of its
  // centroid.
  const double area = face.area * CoarseMeshMeasureWeight(do_problem_, face.centroid);
  // The centroid of a nonconvex coarse cell can lie on one of its faces. That half has no
  // resistance, so the interface coupling is the other half. Initialize() rejects a face on which
  // both centroids lie.
  const double owner_distance = (face.centroid - coarse_cell.centroid).Norm();
  if (face.has_neighbor)
  {
    const double neighbor_diffusion =
      coarse_mesh_.HasLocalCoarseCell(face.neighbor_id)
        ? collapsed_xs_[coarse_mesh_.LocalCellFromGlobalID(face.neighbor_id).local_id].diffusion[g]
        : neighbor_diffusion_.at(face.neighbor_id)[g];
    const double neighbor_distance = (face.centroid - face.neighbor_centroid).Norm();
    OpenSnLogicalErrorIf(owner_distance <= 0.0 and neighbor_distance <= 0.0,
                         GetName() + ": both coarse centroids lie on their common face.");
    if (owner_distance <= 0.0)
      return neighbor_diffusion * area / neighbor_distance;
    if (neighbor_distance <= 0.0)
      return owner_diffusion * area / owner_distance;
    // Harmonic combination of the two half transmissibilities D A / |d|.
    const double owner_t = owner_diffusion * area / owner_distance;
    const double neighbor_t = neighbor_diffusion * area / neighbor_distance;
    const double sum = owner_t + neighbor_t;
    return sum > 0.0 ? owner_t * neighbor_t / sum : 0.0;
  }
  const auto bc = do_problem_.GetBoundaryDefinitions().find(face.neighbor_id);
  if (bc != do_problem_.GetBoundaryDefinitions().end() and
      bc->second.type == LBSBoundaryType::REFLECTING)
    return 0.0;
  // Marshak: the outgoing current is half the face flux, in series with the half cell.
  return area / (owner_distance / owner_diffusion + 2.0);
}

std::vector<std::vector<CoarseProlongationSite>>
CoarseSCDSAAcceleration::BuildBoundarySites() const
{
  std::vector<std::vector<CoarseProlongationSite>> sites(coarse_mesh_.NumLocalCells());
  for (const auto& coarse_cell : coarse_mesh_.LocalCells())
    for (const auto& face : coarse_cell.faces)
    {
      if (face.has_neighbor)
        continue;
      const auto bc = do_problem_.GetBoundaryDefinitions().find(face.neighbor_id);
      const bool reflecting = bc != do_problem_.GetBoundaryDefinitions().end() and
                              bc->second.type == LBSBoundaryType::REFLECTING;
      const Vector3 to_face = face.centroid - coarse_cell.centroid;
      if (reflecting)
      {
        // The mirror image of the centroid carries the cell's own value, so the centroid kernel and
        // its image are symmetric about the face. Other kernels without an image across the face
        // can also reach it, and the prolonged correction then has a normal gradient there.
        const double normal_norm = face.normal.Norm();
        if (normal_norm <= 0.0)
          continue;
        const Vector3 n = face.normal / normal_norm;
        sites[coarse_cell.local_id].push_back(
          {coarse_cell.centroid + n * (2.0 * to_face.Dot(n)), {}});
      }
      else
      {
        // The face value of the coarse Marshak solution: eps_f = eps_C t / (t + 1/2), t = D / d,
        // which is eps_C D / (D + d / 2). The centroid of a nonconvex coarse cell can lie on a
        // boundary face (d = 0), and the face value is then the cell's value.
        const double distance = to_face.Norm();
        std::vector<double> factors(num_groups_, 1.0);
        if (distance > 0.0)
          for (unsigned int g = 0; g < num_groups_; ++g)
          {
            const double t = coarse_xs_.cells[coarse_cell.local_id].diffusion[g] / distance;
            factors[g] = t / (t + 0.5);
          }
        sites[coarse_cell.local_id].push_back({face.centroid, std::move(factors)});
      }
    }
  return sites;
}

void
CoarseSCDSAAcceleration::CreateLinearSystem()
{
  for (Mat* mat : {&L_, &F_, &J_})
    if (*mat)
      OpenSnPETScCall(MatDestroy(mat));
  for (Vec* vec : {&p_, &f_star_, &residual_source_})
    if (*vec)
      OpenSnPETScCall(VecDestroy(vec));
  if (ksp_)
    OpenSnPETScCall(KSPDestroy(&ksp_));

  const int rank = opensn::mpi_comm.rank();
  const bool owns_border = rank == opensn::mpi_comm.size() - 1;
  num_unknowns_ = static_cast<PetscInt>(coarse_mesh_.NumGlobalCells()) *
                  static_cast<PetscInt>(num_coarse_groups_);
  const auto local_unknowns =
    static_cast<PetscInt>(coarse_mesh_.NumLocalCells() * num_coarse_groups_) +
    (owns_border ? 1 : 0);
  const PetscInt global_unknowns = num_unknowns_ + 1;

  // Row pattern counts. Every row has its cell's groups, its face neighbors and the border column.
  std::vector<PetscInt> d_nnz(local_unknowns, 0);
  std::vector<PetscInt> o_nnz(local_unknowns, 0);
  std::size_t row = 0;
  for (const auto& coarse_cell : coarse_mesh_.LocalCells())
  {
    PetscInt local_faces = 0;
    PetscInt remote_faces = 0;
    for (const auto& face : coarse_cell.faces)
      if (face.has_neighbor)
        (face.neighbor_partition_id == rank ? local_faces : remote_faces) += 1;
    for (unsigned int g = 0; g < num_coarse_groups_; ++g, ++row)
    {
      d_nnz[row] = static_cast<PetscInt>(num_coarse_groups_) + local_faces + (owns_border ? 1 : 0);
      o_nnz[row] = remote_faces + (owns_border ? 0 : 1);
    }
  }
  if (owns_border)
  {
    d_nnz[row] = local_unknowns;
    o_nnz[row] = global_unknowns - local_unknowns;
  }
  for (std::size_t r = 0; r < d_nnz.size(); ++r)
  {
    d_nnz[r] = std::min(d_nnz[r], local_unknowns);
    o_nnz[r] = std::min(o_nnz[r], global_unknowns - local_unknowns);
  }

  for (Mat* mat : {&L_, &F_, &J_})
  {
    OpenSnPETScCall(MatCreate(opensn::mpi_comm, mat));
    OpenSnPETScCall(MatSetType(*mat, MATMPIAIJ));
    OpenSnPETScCall(
      MatSetSizes(*mat, local_unknowns, local_unknowns, global_unknowns, global_unknowns));
    OpenSnPETScCall(MatMPIAIJSetPreallocation(*mat, 0, d_nnz.data(), 0, o_nnz.data()));
    OpenSnPETScCall(MatSetOption(*mat, MAT_NEW_NONZERO_ALLOCATION_ERR, PETSC_FALSE));
    OpenSnPETScCall(MatSetUp(*mat));
  }

  PetscInt row_begin = 0;
  PetscInt row_end = 0;
  OpenSnPETScCall(MatGetOwnershipRange(J_, &row_begin, &row_end));
  OpenSnLogicalErrorIf(row_begin != first_local_unknown_,
                       GetName() + ": the coarse unknowns do not match the matrix rows.");

  OpenSnPETScCall(MatCreateVecs(J_, &p_, nullptr));
  OpenSnPETScCall(VecDuplicate(p_, &f_star_));
  OpenSnPETScCall(VecDuplicate(p_, &residual_source_));

  petsc_options_db_ = std::make_unique<PETScOptionsDatabase>();
  OpenSnPETScCall(KSPCreate(opensn::mpi_comm, &ksp_));
  OpenSnPETScCall(KSPSetOperators(ksp_, J_, J_));
  const std::string prefix = GetName() + "_";
  OpenSnPETScCall(KSPSetOptionsPrefix(ksp_, prefix.c_str()));
  OpenSnPETScCall(KSPSetType(ksp_, KSPPREONLY));
  PC pc = nullptr;
  OpenSnPETScCall(KSPGetPC(ksp_, &pc));
  OpenSnPETScCall(PCSetType(pc, PCLU));
#ifdef PETSC_HAVE_SUPERLU_DIST
  OpenSnPETScCall(PCFactorSetMatSolverType(pc, MATSOLVERSUPERLU_DIST));
#elif defined(PETSC_HAVE_MUMPS)
  OpenSnPETScCall(PCFactorSetMatSolverType(pc, MATSOLVERMUMPS));
#endif
  if (not petsc_options_.empty())
    petsc_options_db_->Insert(petsc_options_);
  const PETScOptionsDatabase::Scope scope(*petsc_options_db_);
  OpenSnPETScCall(KSPSetFromOptions(ksp_));
}

void
CoarseSCDSAAcceleration::AssembleOperators()
{
  const auto G = num_coarse_groups_;
  const PetscInt border = num_unknowns_;
  for (const auto& coarse_cell : coarse_mesh_.LocalCells())
  {
    const auto& xs = collapsed_xs_[coarse_cell.local_id];
    const double volume = coarse_xs_.volumes[coarse_cell.local_id];
    for (unsigned int g = 0; g < G; ++g)
    {
      const auto row = MapDOF(coarse_cell.global_id, g);
      double diagonal = xs.removal[g] * volume;
      for (const auto& face : coarse_cell.faces)
      {
        const double coupling = FaceCoupling(coarse_cell, face, g);
        diagonal += coupling;
        if (face.has_neighbor)
        {
          const auto column = MapDOF(face.neighbor_id, g);
          OpenSnPETScCall(MatSetValue(L_, row, column, -coupling, ADD_VALUES));
          OpenSnPETScCall(MatSetValue(J_, row, column, 0.0, ADD_VALUES));
        }
      }
      for (unsigned int gp = 0; gp < G; ++gp)
      {
        const auto column = MapDOF(coarse_cell.global_id, gp);
        const double value = gp == g ? diagonal : -xs.scattering[g * G + gp] * volume;
        OpenSnPETScCall(MatSetValue(L_, row, column, value, ADD_VALUES));
        OpenSnPETScCall(
          MatSetValue(F_, row, column, xs.production[g * G + gp] * volume, ADD_VALUES));
        OpenSnPETScCall(MatSetValue(J_, row, column, 0.0, ADD_VALUES));
      }
      // The border column and row of the bordered Newton matrix.
      OpenSnPETScCall(MatSetValue(J_, row, border, 0.0, ADD_VALUES));
      OpenSnPETScCall(MatSetValue(J_, border, row, 0.0, ADD_VALUES));
    }
  }
  if (opensn::mpi_comm.rank() == opensn::mpi_comm.size() - 1)
    OpenSnPETScCall(MatSetValue(J_, border, border, 0.0, ADD_VALUES));
  for (Mat mat : {L_, F_, J_})
  {
    OpenSnPETScCall(MatAssemblyBegin(mat, MAT_FINAL_ASSEMBLY));
    OpenSnPETScCall(MatAssemblyEnd(mat, MAT_FINAL_ASSEMBLY));
  }
  OpenSnPETScCall(MatSetOption(J_, MAT_NEW_NONZERO_LOCATION_ERR, PETSC_TRUE));

  // p = F^T 1: the production of a correction is the sum of its coarse fission source.
  Vec ones = nullptr;
  OpenSnPETScCall(VecDuplicate(p_, &ones));
  OpenSnPETScCall(VecSet(ones, 1.0));
  if (opensn::mpi_comm.rank() == opensn::mpi_comm.size() - 1)
    OpenSnPETScCall(VecSetValue(ones, border, 0.0, INSERT_VALUES));
  OpenSnPETScCall(VecAssemblyBegin(ones));
  OpenSnPETScCall(VecAssemblyEnd(ones));
  OpenSnPETScCall(MatMultTranspose(F_, ones, p_));
  OpenSnPETScCall(VecDestroy(&ones));
}

void
CoarseSCDSAAcceleration::AssembleBorderedMatrix(const double mu, Vec column)
{
  OpenSnPETScCall(MatZeroEntries(J_));
  OpenSnPETScCall(MatAXPY(J_, 1.0, L_, SUBSET_NONZERO_PATTERN));
  OpenSnPETScCall(MatAXPY(J_, -mu, F_, SUBSET_NONZERO_PATTERN));
  const PetscInt border = num_unknowns_;
  PetscInt row_begin = 0;
  PetscInt row_end = 0;
  OpenSnPETScCall(VecGetOwnershipRange(column, &row_begin, &row_end));
  const PetscScalar* column_values = nullptr;
  const PetscScalar* p_values = nullptr;
  OpenSnPETScCall(VecGetArrayRead(column, &column_values));
  OpenSnPETScCall(VecGetArrayRead(p_, &p_values));
  for (PetscInt row = row_begin; row < std::min(row_end, border); ++row)
  {
    OpenSnPETScCall(MatSetValue(J_, row, border, column_values[row - row_begin], INSERT_VALUES));
    OpenSnPETScCall(MatSetValue(J_, border, row, p_values[row - row_begin], INSERT_VALUES));
  }
  OpenSnPETScCall(VecRestoreArrayRead(column, &column_values));
  OpenSnPETScCall(VecRestoreArrayRead(p_, &p_values));
  OpenSnPETScCall(MatAssemblyBegin(J_, MAT_FINAL_ASSEMBLY));
  OpenSnPETScCall(MatAssemblyEnd(J_, MAT_FINAL_ASSEMBLY));
}

bool
CoarseSCDSAAcceleration::SolveBordered(const double k,
                                       const double scale,
                                       Vec rhs,
                                       Vec e,
                                       Vec le,
                                       Vec fe,
                                       Vec r,
                                       Vec d,
                                       Vec unit,
                                       double& mu,
                                       int& iterations,
                                       const bool from_guess)
{
  const PetscInt border = num_unknowns_;
  const bool owns_border = opensn::mpi_comm.rank() == opensn::mpi_comm.size() - 1;
  Vec e_guess = nullptr;
  const double mu_guess = mu;
  if (from_guess)
  {
    OpenSnPETScCall(VecDuplicate(e, &e_guess));
    OpenSnPETScCall(VecCopy(e, e_guess));
  }
  // The residual is always exact, so a reused factorization changes only the convergence rate. A
  // solve that used it and failed is repeated with Newton's method, factoring at every step.
  bool converged = false;
  for (const bool allow_chord : {true, false})
  {
    if (from_guess)
    {
      OpenSnPETScCall(VecCopy(e_guess, e));
      mu = mu_guess;
    }
    else
    {
      OpenSnPETScCall(VecSet(e, 0.0));
      mu = 1.0 / k;
    }
    iterations = 0;
    bool used_chord = false;
    bool force_factorization = not allow_chord;
    double previous_step = std::numeric_limits<double>::infinity();
    for (int it = 0; it < max_newton_iterations; ++it)
    {
      iterations = it + 1;
      // r = (L - S_x) e - mu (F e + f*) - rhs, and the border entry p^T e.
      OpenSnPETScCall(MatMult(L_, e, le));
      OpenSnPETScCall(MatMult(F_, e, fe));
      OpenSnPETScCall(VecAXPY(fe, 1.0, f_star_));
      OpenSnPETScCall(VecWAXPY(r, -mu, fe, le));
      OpenSnPETScCall(VecAXPY(r, -1.0, rhs));
      PetscScalar production = 0.0;
      OpenSnPETScCall(VecDot(p_, e, &production));
      if (owns_border)
        OpenSnPETScCall(VecSetValue(r, border, production, INSERT_VALUES));
      OpenSnPETScCall(VecAssemblyBegin(r));
      OpenSnPETScCall(VecAssemblyEnd(r));
      OpenSnPETScCall(VecScale(r, -1.0));

      // Jacobian: [[L - S_x - mu F, -(F e + f*)], [p^T, 0]].
      const bool factor = force_factorization or not factor_valid_ or
                          std::fabs(mu - factor_mu_) > chord_mu_tolerance * std::fabs(mu);
      if (factor)
      {
        OpenSnPETScCall(VecScale(fe, -1.0));
        AssembleBorderedMatrix(mu, fe);
        OpenSnPETScCall(KSPSetOperators(ksp_, J_, J_));
        OpenSnPETScCall(KSPSetReusePreconditioner(ksp_, PETSC_FALSE));
        factor_valid_ = true;
        factor_mu_ = mu;
        force_factorization = not allow_chord;
        ++num_factorizations_;
      }
      else
      {
        OpenSnPETScCall(KSPSetReusePreconditioner(ksp_, PETSC_TRUE));
        used_chord = true;
      }
      OpenSnPETScCall(KSPSolve(ksp_, r, d));
      KSPConvergedReason reason;
      OpenSnPETScCall(KSPGetConvergedReason(ksp_, &reason));
      if (reason < 0)
      {
        if (verbose_)
          log.Log0() << GetName() << ": coarse linear solve failed, reason " << reason;
        factor_valid_ = false;
        break;
      }

      PetscScalar dmu = 0.0;
      OpenSnPETScCall(VecDot(d, unit, &dmu));
      if (owns_border)
        OpenSnPETScCall(VecSetValue(d, border, 0.0, INSERT_VALUES));
      OpenSnPETScCall(VecAssemblyBegin(d));
      OpenSnPETScCall(VecAssemblyEnd(d));
      PetscReal step = 0.0;
      OpenSnPETScCall(VecNorm(d, NORM_INFINITY, &step));
      if (not factor and not(step < previous_step))
      {
        // The reused factorization does not contract here: discard the step and factor.
        force_factorization = true;
        continue;
      }
      OpenSnPETScCall(VecAXPY(e, 1.0, d));
      mu += dmu;
      if (verbose_)
        log.Log0() << GetName() << ": coarse " << (factor ? "Newton" : "chord") << " iteration "
                   << it << ", correction step " << step << " (coarse flux scale " << scale
                   << "), 1/k step " << dmu;
      if (not std::isfinite(step) or not std::isfinite(mu))
        break;
      if (step <= newton_eps_tolerance * scale and
          std::fabs(dmu) <= newton_mu_tolerance * std::fabs(mu))
      {
        converged = true;
        break;
      }
      if (not factor and step > chord_contraction * previous_step)
        force_factorization = true;
      previous_step = step;
    }
    converged = converged and mu > 0.0;
    if (converged or not used_chord)
      break;
    factor_valid_ = false;
  }
  if (e_guess)
    OpenSnPETScCall(VecDestroy(&e_guess));

  return converged;
}

bool
CoarseSCDSAAcceleration::InverseIterate(const double k_shift,
                                        const double scale,
                                        const double tolerance,
                                        Vec e,
                                        Vec bz,
                                        Vec w,
                                        Vec unit,
                                        double& mu,
                                        int& iterations)
{
  const PetscInt border = num_unknowns_;
  const bool owns_border = opensn::mpi_comm.rank() == opensn::mpi_comm.size() - 1;
  const double mu_shift = 1.0 / k_shift;

  // A - mu_s B = [[L - S_x - mu_s F, -(rhs + mu_s f*)], [p^T, 0]], factored once. It is not the
  // Newton matrix, so Newton may not reuse the factorization.
  OpenSnPETScCall(VecWAXPY(bz, mu_shift, f_star_, residual_source_));
  OpenSnPETScCall(VecScale(bz, -1.0));
  AssembleBorderedMatrix(mu_shift, bz);
  OpenSnPETScCall(KSPSetOperators(ksp_, J_, J_));
  OpenSnPETScCall(KSPSetReusePreconditioner(ksp_, PETSC_FALSE));
  factor_valid_ = false;
  ++num_factorizations_;

  OpenSnPETScCall(VecSet(e, 0.0));
  mu = mu_shift;
  iterations = 0;
  for (int it = 0; it < max_inverse_iterations; ++it)
  {
    iterations = it + 1;
    // B z with z = (e, 1).
    OpenSnPETScCall(MatMult(F_, e, bz));
    OpenSnPETScCall(VecAXPY(bz, 1.0, f_star_));
    if (owns_border)
      OpenSnPETScCall(VecSetValue(bz, border, 0.0, INSERT_VALUES));
    OpenSnPETScCall(VecAssemblyBegin(bz));
    OpenSnPETScCall(VecAssemblyEnd(bz));
    OpenSnPETScCall(KSPSolve(ksp_, bz, w));
    KSPConvergedReason reason;
    OpenSnPETScCall(KSPGetConvergedReason(ksp_, &reason));
    if (reason < 0)
      return false;

    // For an eigenpair, w = z / (mu - mu_s), so its border entry gives mu.
    PetscScalar t = 0.0;
    OpenSnPETScCall(VecDot(w, unit, &t));
    if (not std::isfinite(t) or t == 0.0)
      return false;
    OpenSnPETScCall(VecScale(w, 1.0 / t));
    if (owns_border)
      OpenSnPETScCall(VecSetValue(w, border, 0.0, INSERT_VALUES));
    OpenSnPETScCall(VecAssemblyBegin(w));
    OpenSnPETScCall(VecAssemblyEnd(w));
    mu = mu_shift + 1.0 / t;

    OpenSnPETScCall(VecAXPY(e, -1.0, w));
    PetscReal change = 0.0;
    OpenSnPETScCall(VecNorm(e, NORM_INFINITY, &change));
    OpenSnPETScCall(VecCopy(w, e));
    if (not std::isfinite(change) or not std::isfinite(mu))
      return false;
    if (change <= tolerance * scale)
      break;
  }
  return mu > 0.0;
}

bool
CoarseSCDSAAcceleration::SolveCorrection(
  const double k, const double scale, double& mu, std::vector<double>& eps, const double k_shift)
{
  const PetscInt border = num_unknowns_;
  const bool owns_border = opensn::mpi_comm.rank() == opensn::mpi_comm.size() - 1;
  Vec e = nullptr;
  Vec le = nullptr;
  Vec fe = nullptr;
  Vec r = nullptr;
  Vec d = nullptr;
  Vec unit = nullptr;
  for (Vec* vec : {&e, &le, &fe, &r, &d, &unit})
    OpenSnPETScCall(VecDuplicate(p_, vec));
  OpenSnPETScCall(VecSet(unit, 0.0));
  if (owns_border)
    OpenSnPETScCall(VecSetValue(unit, border, 1.0, INSERT_VALUES));
  OpenSnPETScCall(VecAssemblyBegin(unit));
  OpenSnPETScCall(VecAssemblyEnd(unit));

  int iterations = 0;
  const PETScOptionsDatabase::Scope scope(*petsc_options_db_);
  bool converged = false;
  if (k_shift > 0.0)
  {
    int inverse_iterations = 0;
    if (InverseIterate(
          k_shift, scale, inverse_iteration_tolerance, e, fe, d, unit, mu, inverse_iterations))
      converged =
        SolveBordered(k, scale, residual_source_, e, le, fe, r, d, unit, mu, iterations, true);
    if (verbose_)
      log.Log() << no_wrap << GetName() << ": shifted inverse iteration with k_shift = " << k_shift
                << ", " << inverse_iterations << " iteration(s), k = " << 1.0 / mu;
  }
  else
    converged = SolveBordered(k, scale, residual_source_, e, le, fe, r, d, unit, mu, iterations);

  eps.assign(coarse_mesh_.NumLocalCells() * num_coarse_groups_, 0.0);
  if (converged)
  {
    std::vector<PetscInt> indices;
    indices.reserve(eps.size());
    for (const auto& coarse_cell : coarse_mesh_.LocalCells())
      for (unsigned int g = 0; g < num_coarse_groups_; ++g)
        indices.push_back(MapDOF(coarse_cell.global_id, g));
    std::vector<PetscScalar> values(indices.size());
    if (not indices.empty())
      OpenSnPETScCall(
        VecGetValues(e, static_cast<PetscInt>(indices.size()), indices.data(), values.data()));
    std::size_t n = 0;
    for (const auto& coarse_cell : coarse_mesh_.LocalCells())
      for (unsigned int g = 0; g < num_coarse_groups_; ++g)
        eps[coarse_cell.local_id * num_coarse_groups_ + g] = values[n++];
  }
  for (Vec* vec : {&e, &le, &fe, &r, &d, &unit})
    OpenSnPETScCall(VecDestroy(vec));
  if (verbose_)
    log.Log() << no_wrap << GetName() << ": coarse Newton " << (converged ? "converged" : "failed")
              << " in " << iterations << " iteration(s), k = " << 1.0 / mu << ", "
              << num_factorizations_ << " factorization(s) in this solve so far";
  return converged;
}

} // namespace opensn
