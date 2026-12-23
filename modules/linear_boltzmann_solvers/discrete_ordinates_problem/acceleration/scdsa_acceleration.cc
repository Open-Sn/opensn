// SPDX-FileCopyrightText: 2025 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/acceleration/scdsa_acceleration.h"
#include "framework/parameters/input_parameters.h"
#include "framework/logging/log.h"
#include "framework/math/linear_solver/dominant_eigenpair.h"
#include "framework/math/petsc_utils/petsc_utils.h"
#include "framework/mesh/mesh/mesh.h"
#include "framework/runtime.h"
#include "modules/diffusion/diffusion_mip_solver.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/acceleration/acceleration.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/discrete_ordinates_problem.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/iterative_methods/ags_linear_solver.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/iterative_methods/wgs_context.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/solvers/pi_keigen_solver.h"
#include "modules/linear_boltzmann_solvers/lbs_problem/compute/lbs_compute.h"
#include "modules/linear_boltzmann_solvers/lbs_problem/source_functions/source_flags.h"
#include <algorithm>
#include <cmath>
#include <limits>
#include <numeric>
#include <sstream>

namespace opensn
{

namespace
{
// Within-group tolerance of a transport pass. Small enough that each pass runs its full number
// of sweeps.
constexpr double transport_pass_tolerance = 1.0e-12;
// The Newton solve of a correction is an inner iteration of the power iteration. Its tolerance is
// this fraction (the forcing term) of the change the last transport pass made to the scalar flux,
// as for the CMFD coarse eigensolve: a perturbation of each update by at most eta times its change
// raises a linear outer rate rho to at most rho + eta (1 + rho), and the error shrinks with the
// outer iteration instead of leaving a fixed floor that its convergence test cannot pass. A
// change below the round-off level of the flux scale passes.
constexpr double newton_relative_tol = 1.0e-2;
// Iteration limit of a Newton solve. It bounds cost, not accuracy: a solve that reaches it is not
// used, and its correction is skipped.
constexpr int max_newton_iterations = 50;
// Chord steps reuse the factorization of the Newton matrix while 1/k has changed by at most this
// fraction since it was factored and each step is at most chord_contraction times the previous
// one. The residual is always exact, so these only trade factorizations against iterations.
constexpr double chord_mu_tolerance = 1.0e-3;
constexpr double chord_contraction = 0.5;
// The dominant diffusion eigenpair only starts the first Newton solve, so its accuracy affects
// only cost: basis dimension, restart limit, and relative Ritz residual of the Arnoldi method.
constexpr int arnoldi_dimension = 30;
constexpr int max_arnoldi_restarts = 200;
constexpr double dominant_mode_tolerance = 1.0e-10;
// Number of coarse groups the automatic coarse_groups choice targets, as for CMFD.
constexpr unsigned int auto_coarse_groups = 16;
// An LU factorization is used while its estimated memory is at most this many bytes per MPI rank,
// as for CMFD. Both solvers are accepted by the same backward-error test, so the choice changes
// cost, not results. petsc_options override it.
constexpr double direct_bytes_per_rank = 1.0 * 1024 * 1024 * 1024;
// Tolerances of the linear solves, which petsc_options can change.
constexpr double linear_rel_tol = 1.0e-10;
constexpr double linear_abs_tol = 1.0e-200;
constexpr int linear_max_its = 1000;
// Consecutive skipped corrections after which SCDSA warns once, and updates of one kind (all
// applied or all skipped) over which the owning solver's convergence test estimates the error.
constexpr size_t persistent_skip_warning_count = 5;
constexpr size_t updates_per_convergence_test = 3;

/// Temporary PETSc vectors, destroyed when they go out of scope, also when an exception is thrown.
class WorkVectors
{
public:
  WorkVectors() = default;
  WorkVectors(const WorkVectors&) = delete;
  WorkVectors& operator=(const WorkVectors&) = delete;
  WorkVectors(WorkVectors&&) = delete;
  WorkVectors& operator=(WorkVectors&&) = delete;
  ~WorkVectors()
  {
    for (Vec& vec : vectors_)
      static_cast<void>(VecDestroy(&vec));
  }

  /// A new vector with the layout of `vec`.
  Vec Duplicate(Vec vec)
  {
    vectors_.push_back(nullptr);
    OpenSnPETScCall(VecDuplicate(vec, &vectors_.back()));
    return vectors_.back();
  }

  /// A new vector that `mat` can multiply.
  Vec CreateFor(Mat mat)
  {
    vectors_.push_back(nullptr);
    OpenSnPETScCall(MatCreateVecs(mat, &vectors_.back(), nullptr));
    return vectors_.back();
  }

private:
  std::vector<Vec> vectors_;
};

/**
 * Solves the dense system `a` x = `b` (row major) by Gaussian elimination with partial pivoting.
 * Returns an empty vector if a pivot vanishes.
 */
std::vector<double>
SolveDense(std::vector<double> a, std::vector<double> b)
{
  const auto n = b.size();
  for (size_t c = 0; c < n; ++c)
  {
    size_t pivot = c;
    for (size_t r = c + 1; r < n; ++r)
      if (std::fabs(a[r * n + c]) > std::fabs(a[pivot * n + c]))
        pivot = r;
    if (a[pivot * n + c] == 0.0)
      return {};
    if (pivot != c)
    {
      for (size_t k = 0; k < n; ++k)
        std::swap(a[c * n + k], a[pivot * n + k]);
      std::swap(b[c], b[pivot]);
    }
    for (size_t r = c + 1; r < n; ++r)
    {
      const double factor = a[r * n + c] / a[c * n + c];
      for (size_t k = c; k < n; ++k)
        a[r * n + k] -= factor * a[c * n + k];
      b[r] -= factor * b[c];
    }
  }
  std::vector<double> x(n, 0.0);
  for (size_t c = n; c-- > 0;)
  {
    double sum = b[c];
    for (size_t k = c + 1; k < n; ++k)
      sum -= a[c * n + k] * x[k];
    x[c] = sum / a[c * n + c];
  }
  return x;
}
} // namespace

InputParameters
SCDSAAcceleration::GetInputParameters()
{
  auto params = DiscreteOrdinatesKEigenAcceleration::GetInputParameters();
  params.AddOptionalParameter(
    "sdm",
    "pwld",
    "Spatial discretization of the diffusion correction. Only \"pwld\" (MIP on the transport "
    "mesh's nodes) is supported.");
  params.ConstrainParameterRange("sdm", AllowableRangeList::New({"pwld", "pwlc"}));
  params.AddOptionalParameter(
    "coarse_groups",
    0,
    "Largest number of coarse energy groups of the diffusion correction. The G transport groups "
    "are split into contiguous coarse groups of ceil(G / coarse_groups) groups, collapsed with "
    "each material's infinite-medium spectrum. Zero, the default, selects min(G, 16).");
  params.ConstrainParameterRange("coarse_groups", AllowableRangeLowLimit::New(0));
  params.ChangeExistingParamToOptional("petsc_options", std::string(""));
  params.ChangeExistingParamToOptional("name", "SCDSAAcceleration");
  return params;
}

std::shared_ptr<SCDSAAcceleration>
SCDSAAcceleration::Create(const ParameterBlock& params)
{
  return CreateObject<SCDSAAcceleration>("SCDSAAcceleration", params);
}

SCDSAAcceleration::SCDSAAcceleration(const InputParameters& params)
  : DiscreteOrdinatesKEigenAcceleration(params),
    sdm_(params.GetParamValue<std::string>("sdm")),
    coarse_groups_parameter_(params.GetParamValue<unsigned int>("coarse_groups"))
{
}

SCDSAAcceleration::~SCDSAAcceleration()
{
  DestroyNewtonOperators();
}

void
SCDSAAcceleration::CheckRequirements(std::vector<std::string>& errors) const
{
  if (sdm_ != "pwld")
    errors.emplace_back(GetName() +
                        ": sdm=\"pwlc\" is not supported. A continuous diffusion correction of the "
                        "discontinuous transport discretization loses its effect in optically "
                        "thick cells, the cases SCDSA is for. Use sdm=\"pwld\".");
  const auto num_groups = do_problem_.GetNumGroups();
  if (coarse_groups_parameter_ > num_groups)
    errors.emplace_back(GetName() + ": coarse_groups (" + std::to_string(coarse_groups_parameter_) +
                        ") exceeds the number of groups (" + std::to_string(num_groups) + ").");
  if (do_problem_.GetOptions().csda_enabled)
    errors.emplace_back(GetName() + " does not support CSDA problems.");
  // The coefficient that the correction uses, with V/S in void groups as for the other DSA
  // methods.
  const bool adjoint = do_problem_.GetOptions().adjoint;
  for (const auto& [block_id, xs] : do_problem_.GetBlockID2XSMap())
  {
    if (not xs->DiffusionInitialized() or xs->GetDiffusionCoefficient(adjoint).size() < num_groups)
    {
      errors.emplace_back(GetName() + " requires diffusion data for material block " +
                          std::to_string(block_id) + ".");
      continue;
    }
    const auto coefficient = do_problem_.GetDSADiffusionCoefficient(*xs);
    for (unsigned int g = 0; g < num_groups; ++g)
      if (const double d = coefficient[g]; not std::isfinite(d) or d <= 0.0)
      {
        errors.emplace_back(
          GetName() + " requires finite positive diffusion coefficients; material block " +
          std::to_string(block_id) + ", group " + std::to_string(g) + " is invalid.");
        break;
      }
  }
#if not defined(PETSC_HAVE_SUPERLU_DIST) and not defined(PETSC_HAVE_MUMPS)
  // The bordered matrix has a zero diagonal entry, which PETSc's own LU does not pivot.
  errors.emplace_back(GetName() + " requires PETSc with SuperLU_DIST or MUMPS.");
#endif
}

std::map<unsigned int, std::pair<std::vector<double>, std::vector<double>>>
SCDSAAcceleration::BuildCollapse()
{
  const auto G = static_cast<size_t>(num_groups_);
  const auto Gc = static_cast<size_t>(num_coarse_groups_);
  const auto agg = static_cast<size_t>(group_aggregation_size_);
  const bool adjoint = do_problem_.GetOptions().adjoint;
  const bool delayed = UseDelayedNeutronProduction(do_problem_);

  // Fission production of each material, prompt and delayed, in the mode of the problem: the
  // fission source of the transport sweep. In adjoint mode both are transposed.
  materials_.clear();
  for (const auto& [block_id, xs] : do_problem_.GetBlockID2XSMap())
  {
    auto& material = materials_[block_id];
    material.production.assign(G * G, 0.0);
    const auto& production = xs->GetProductionMatrix(adjoint);
    if (not production.empty())
      for (size_t g = 0; g < G; ++g)
        for (size_t gp = 0; gp < G; ++gp)
          material.production[g * G + gp] = production[g][gp];
    const auto& precursors = xs->GetPrecursors();
    if (delayed and xs->IsFissionable() and not precursors.empty())
    {
      std::vector<double> chi_delayed(G, 0.0);
      for (const auto& precursor : precursors)
        for (size_t g = 0; g < G; ++g)
          chi_delayed[g] += precursor.fractional_yield * precursor.emission_spectrum[g];
      const auto& nu_delayed_sigma_f = xs->GetNuDelayedSigmaF();
      for (size_t g = 0; g < G; ++g)
        for (size_t gp = 0; gp < G; ++gp)
          material.production[g * G + gp] += adjoint ? chi_delayed[gp] * nu_delayed_sigma_f[g]
                                                     : chi_delayed[g] * nu_delayed_sigma_f[gp];
    }
  }

  // The fission spectrum of a flat flux over the whole problem: s_g = sum_c V_c sum_g' F[g, g'].
  std::vector<double> local_source(G, 0.0);
  const auto& unit_cell_matrices = do_problem_.GetUnitCellMatrices();
  for (const auto& cell : do_problem_.GetGrid()->GetLocalCells())
  {
    const auto& intV_shapeI = unit_cell_matrices[cell->local_id].intV_shapeI;
    double volume = 0.0;
    for (size_t i = 0; i < intV_shapeI.size(); ++i)
      volume += intV_shapeI(i);
    const auto& production = materials_.at(cell->block_id).production;
    for (size_t g = 0; g < G; ++g)
      for (size_t gp = 0; gp < G; ++gp)
        local_source[g] += volume * production[g * G + gp];
  }
  std::vector<double> source(G, 0.0);
  opensn::mpi_comm.all_reduce(local_source, source, mpi::op::sum<double>());

  // Each material's infinite-medium spectrum xi solves (T - S) xi = s, with T - S its removal
  // minus its transfers between groups. It is positive when every group absorbs (T - S is then an
  // M-matrix and s >= 0). The collapse only changes how fast the correction converges, not its
  // fixed point: any positive spectrum keeps e = 0 the root at a transport eigenpair. A coarse
  // group whose spectrum is not positive therefore takes a flat one.
  std::map<unsigned int, std::pair<std::vector<double>, std::vector<double>>> diffusion;
  size_t flat_spectra = 0;
  for (const auto& [block_id, xs] : do_problem_.GetBlockID2XSMap())
  {
    auto& material = materials_.at(block_id);
    const auto& removal = xs->GetSigmaRemoval();
    const auto& transfer = xs->GetTransferMatrix(0, adjoint);
    // The DSA coefficient, with V/S in void groups as for the other DSA methods.
    const auto coefficient = do_problem_.GetDSADiffusionCoefficient(*xs);
    std::vector<double> transfers(G * G, 0.0);
    for (size_t g = 0; g < G; ++g)
      for (const auto& [_, gp, sigma] : transfer.Row(g))
        // In adjoint mode a row can hold groups of the library that the problem omits. They have no
        // flux.
        if (gp != g and gp < G)
          transfers[g * G + gp] = sigma;

    auto& xi = material.spectrum;
    xi.assign(G, 1.0);
    if (agg > 1)
    {
      std::vector<double> a(G * G, 0.0);
      for (size_t g = 0; g < G; ++g)
        for (size_t gp = 0; gp < G; ++gp)
          a[g * G + gp] = g == gp ? removal[g] : -transfers[g * G + gp];
      const auto raw = SolveDense(a, source);
      for (size_t cg = 0; cg < Gc; ++cg)
      {
        const auto begin = cg * agg;
        const auto end = std::min(G, begin + agg);
        double sum = 0.0;
        bool positive = not raw.empty();
        for (auto g = begin; g < end and positive; ++g)
        {
          positive = std::isfinite(raw[g]) and raw[g] > 0.0;
          sum += raw[g];
        }
        if (not positive)
          ++flat_spectra;
        for (auto g = begin; g < end; ++g)
          xi[g] = positive ? raw[g] / sum : 1.0 / static_cast<double>(end - begin);
      }
    }

    // Galerkin collapse: the restriction sums the groups of a coarse group and the prolongation
    // multiplies by xi.
    std::vector<double> d(Gc, 0.0);
    std::vector<double> r(Gc, 0.0);
    material.coarse_scattering.assign(Gc * Gc, 0.0);
    material.coarse_production.assign(Gc * Gc, 0.0);
    for (size_t g = 0; g < G; ++g)
    {
      d[g / agg] += xi[g] * coefficient[g];
      r[g / agg] += xi[g] * removal[g];
      for (size_t gp = 0; gp < G; ++gp)
      {
        const double t = transfers[g * G + gp] * xi[gp];
        if (g / agg == gp / agg)
          r[g / agg] -= t;
        else
          material.coarse_scattering[(g / agg) * Gc + gp / agg] += t;
        material.coarse_production[(g / agg) * Gc + gp / agg] +=
          material.production[g * G + gp] * xi[gp];
      }
    }
    diffusion[block_id] = {d, r};
  }
  if (flat_spectra > 0)
    log.Log0Warning() << GetName() << ": " << flat_spectra
                      << " coarse groups of the materials have no positive infinite-medium "
                         "spectrum and use a flat one";
  return diffusion;
}

void
SCDSAAcceleration::Initialize()
{
  num_groups_ = do_problem_.GetNumGroups();
  const unsigned int requested = coarse_groups_parameter_ > 0
                                   ? coarse_groups_parameter_
                                   : std::min(num_groups_, auto_coarse_groups);
  group_aggregation_size_ = (num_groups_ + requested - 1) / requested;
  num_coarse_groups_ = (num_groups_ + group_aggregation_size_ - 1) / group_aggregation_size_;
  const auto diffusion = BuildCollapse();

  const auto& grid = *do_problem_.GetGrid();
  const auto& views = do_problem_.GetCellTransportViews();
  node_offsets_.assign(grid.GetLocalCellCount(), 0);
  num_local_nodes_ = 0;
  for (const auto& cell : grid.GetLocalCells())
  {
    node_offsets_[cell->local_id] = num_local_nodes_;
    num_local_nodes_ += static_cast<size_t>(views[cell->local_id].GetNumNodes());
  }

  UnknownManager uk_man;
  uk_man.AddUnknown(UnknownType::VECTOR_N, num_coarse_groups_);
  // Vacuum boundaries use the closure_r blend, the WGDSA default. It takes the Marshak form in thin
  // boundary cells and moves toward the MIP vacuum treatment in optically thick ones, where the
  // plain Marshak closure stalls the correction. The blend needs a quadrature. The coarse groups
  // span all groupsets, so it takes the first groupset's. The closure changes only the rate of
  // convergence, not the converged eigenvalue.
  const auto bcs = TranslateBCs(do_problem_.GetSweepBoundaries(), DSABoundaryClosure::CLOSURE_R);
  std::map<unsigned int, Multigroup_D_and_sigR> xs_map;
  for (const auto& [block_id, values] : diffusion)
    xs_map.insert({block_id, Multigroup_D_and_sigR{values.first, values.second}});
  auto mip_solver = std::make_shared<DiffusionMIPSolver>(std::string(GetName() + "_diffusion"),
                                                         do_problem_.GetSpatialDiscretization(),
                                                         uk_man,
                                                         bcs,
                                                         xs_map,
                                                         do_problem_.GetUnitCellMatrices(),
                                                         false,
                                                         true);
  const auto& quadrature = *groupsets_.front().quadrature;
  mip_solver->SetBoundaryClosureQuadrature(quadrature.GetOmegas(), quadrature.GetWeights());
  diffusion_solver_ = mip_solver;
  auto& ds = *diffusion_solver_;
  ds.options.verbose = verbose_;
  ds.Initialize();
  std::vector<double> dummy_rhs(do_problem_.GetSpatialDiscretization().GetNumLocalDOFs(uk_man),
                                0.0);
  ds.AssembleAand_b(dummy_rhs);
  BuildNewtonOperators();

  // The dominant diffusion eigenpair depends only on L and F, so it is computed once, from the
  // current scalar flux, or from a flat vector if that has no fission production.
  OpenSnPETScCall(VecDuplicate(p_, &dominant_x_));
  ToBordered(Restrict(ExtractPhi0(std::as_const(phi_old_local_).Data())), dominant_x_);
  PetscScalar production = 0.0;
  OpenSnPETScCall(VecDot(p_, dominant_x_, &production));
  if (not(PetscRealPart(production) > 0.0))
  {
    OpenSnPETScCall(VecSet(dominant_x_, 1.0));
    if (opensn::mpi_comm.rank() == opensn::mpi_comm.size() - 1)
      OpenSnPETScCall(VecSetValue(dominant_x_, num_unknowns_, 0.0, INSERT_VALUES));
    OpenSnPETScCall(VecAssemblyBegin(dominant_x_));
    OpenSnPETScCall(VecAssemblyEnd(dominant_x_));
  }
  has_dominant_mode_ = SolveDominantMode(dominant_x_, dominant_k_);
  if (not has_dominant_mode_)
    log.Log0Warning() << GetName() << ": the dominant eigenpair of the diffusion problem did not "
                      << "converge in " << dominant_iterations_
                      << " iterations, so the first correction starts from the transport flux";
  log.Log0() << GetName() << ": " << num_unknowns_ << " diffusion unknowns, " << num_coarse_groups_
             << " coarse groups, " << solver_description_
             << ", dominant diffusion k = " << dominant_k_ << " (" << dominant_iterations_
             << " iterations)";
}

void
SCDSAAcceleration::PreExecute()
{
  sweeps_per_update_ = std::max(1U, solver_->GetSweepsPerUpdate());
  // The residual is the scattering source of the last sweep of each groupset. The owning solver's
  // transport pass gives it directly only if that pass is a single plain sweep of every groupset:
  // classic Richardson with one iteration, without WGDSA or TGDSA, and one pass over the
  // groupsets. Otherwise SCDSA sweeps every groupset once more after that pass.
  const bool automatic = solver_->IsSweepsPerUpdateAutomatic();
  bool single_plain_sweep =
    do_problem_.GetNumGroupsets() == 1 or solver_->GetMaxAGSIterations() == 1;
  for (const auto& groupset : groupsets_)
    single_plain_sweep =
      single_plain_sweep and
      groupset.iterative_method == LinearSystemSolver::IterativeMethod::CLASSIC_RICHARDSON and
      not groupset.apply_wgdsa and not groupset.apply_tgdsa and
      (automatic ? groupset.max_iterations == 1 : sweeps_per_update_ == 1);
  own_residual_pass_ = not single_plain_sweep;
  outer_iteration_ = 0;
  num_applied_corrections_ = 0;
  num_skipped_corrections_ = 0;
  consecutive_applied_corrections_ = 0;
  consecutive_skipped_corrections_ = 0;
  warned_persistent_skips_ = false;
  last_update_allows_convergence_ = true;
  last_skip_reason_.clear();
  num_factorizations_ = 0;
  factor_valid_ = false;
  last_mu_ = 0.0;
}

void
SCDSAAcceleration::ConfigureTransportSolve(const unsigned int max_iterations) const
{
  for (std::size_t gsid = 0; gsid < do_problem_.GetNumGroupsets(); ++gsid)
    do_problem_.SetWGSSolveSettings(gsid, max_iterations, transport_pass_tolerance);
}

std::vector<std::size_t>
SCDSAAcceleration::GetGroupsetOrder() const
{
  std::vector<std::size_t> order(groupsets_.size());
  std::iota(order.begin(), order.end(), std::size_t{0});
  if (do_problem_.GetAGSSolver()->SolvesInDescendingOrder())
    std::reverse(order.begin(), order.end());
  return order;
}

void
SCDSAAcceleration::SweepOnce()
{
  const auto phi_new = std::as_const(phi_new_local_).Data();
  std::vector<double> phi_current(phi_new.begin(), phi_new.end());
  for (const auto gsid : GetGroupsetOrder())
  {
    const auto& groupset = groupsets_[gsid];
    q_moments_local_.Assign(update_source_);
    solver_->SetLBSScatterSource(phi_current, true);
    const auto context =
      std::dynamic_pointer_cast<WGSContext>(do_problem_.GetWGSSolver(groupset.id)->GetContext());
    OpenSnLogicalErrorIf(not context, GetName() + ": groupset without a sweep context.");
    context->ApplyInverseTransportOperator(SourceFlags());
    const auto block = do_problem_.GetFluxBlock(groupset);
    const auto offset = phi_new_local_.GetBlockOffset(block);
    const auto updated = std::as_const(phi_new_local_).Block(block);
    std::copy(updated.begin(), updated.end(), phi_current.begin() + static_cast<long>(offset));
  }
}

void
SCDSAAcceleration::PrePowerIteration()
{
  // With sweeps_per_update set, the owning solver's pass makes that many within-group iterations,
  // or one fewer when SCDSA sweeps once more. Otherwise the groupsets keep their own settings.
  if (outer_iteration_ == 0 and not solver_->IsSweepsPerUpdateAutomatic())
    ConfigureTransportSolve(own_residual_pass_ ? std::max(1U, sweeps_per_update_ - 1) : 1);
  production_before_ = ComputeFissionProduction(do_problem_, phi_old_local_.ConstBlocks());
  fission_source0_ = ExtractPhi0(std::as_const(q_moments_local_).Data());
  if (own_residual_pass_)
  {
    const auto q = std::as_const(q_moments_local_).Data();
    update_source_.assign(q.begin(), q.end());
  }
  else
  {
    phi0_before_last_pass_ = ExtractPhi0(std::as_const(phi_old_local_).Data());
    lagged_inflow_before_ = LaggedInflow();
  }
}

std::vector<double>
SCDSAAcceleration::ExtractPhi0(std::span<const double> phi) const
{
  const auto G = static_cast<size_t>(num_groups_);
  const auto& views = do_problem_.GetCellTransportViews();
  std::vector<double> phi0(num_local_nodes_ * G, 0.0);
  for (const auto& cell : do_problem_.GetGrid()->GetLocalCells())
  {
    const auto& view = views[cell->local_id];
    for (int i = 0; i < view.GetNumNodes(); ++i)
    {
      const auto offset = (node_offsets_[cell->local_id] + static_cast<size_t>(i)) * G;
      for (size_t g = 0; g < G; ++g)
        phi0[offset + g] = phi[view.MapDOF(i, 0, static_cast<unsigned int>(g))];
    }
  }
  return phi0;
}

void
SCDSAAcceleration::AddPhi0(const std::vector<double>& phi0, std::span<double> phi) const
{
  const auto G = static_cast<size_t>(num_groups_);
  const auto& views = do_problem_.GetCellTransportViews();
  for (const auto& cell : do_problem_.GetGrid()->GetLocalCells())
  {
    const auto& view = views[cell->local_id];
    for (int i = 0; i < view.GetNumNodes(); ++i)
    {
      const auto offset = (node_offsets_[cell->local_id] + static_cast<size_t>(i)) * G;
      for (size_t g = 0; g < G; ++g)
        phi[view.MapDOF(i, 0, static_cast<unsigned int>(g))] += phi0[offset + g];
    }
  }
}

std::vector<double>
SCDSAAcceleration::FissionSource(const std::vector<double>& phi0) const
{
  const auto G = static_cast<size_t>(num_groups_);
  const auto& views = do_problem_.GetCellTransportViews();
  std::vector<double> source(phi0.size(), 0.0);
  for (const auto& cell : do_problem_.GetGrid()->GetLocalCells())
  {
    const auto& production = materials_.at(cell->block_id).production;
    for (int i = 0; i < views[cell->local_id].GetNumNodes(); ++i)
    {
      const auto offset = (node_offsets_[cell->local_id] + static_cast<size_t>(i)) * G;
      for (size_t g = 0; g < G; ++g)
        for (size_t gp = 0; gp < G; ++gp)
          source[offset + g] += production[g * G + gp] * phi0[offset + gp];
    }
  }
  return source;
}

std::vector<double>
SCDSAAcceleration::Restrict(const std::vector<double>& full) const
{
  const auto G = static_cast<size_t>(num_groups_);
  const auto& sdm = diffusion_solver_->GetSpatialDiscretization();
  const auto& uk_man = diffusion_solver_->GetUnknownStructure();
  const auto& views = do_problem_.GetCellTransportViews();
  std::vector<double> coarse(local_to_global_.size(), 0.0);
  for (const auto& cell : do_problem_.GetGrid()->GetLocalCells())
    for (int i = 0; i < views[cell->local_id].GetNumNodes(); ++i)
    {
      const auto offset = (node_offsets_[cell->local_id] + static_cast<size_t>(i)) * G;
      for (size_t g = 0; g < G; ++g)
        coarse[sdm.MapDOFLocal(
          *cell, i, uk_man, 0, static_cast<unsigned int>(g / group_aggregation_size_))] +=
          full[offset + g];
    }
  return coarse;
}

std::vector<double>
SCDSAAcceleration::Prolong(const std::vector<double>& coarse) const
{
  const auto G = static_cast<size_t>(num_groups_);
  const auto& sdm = diffusion_solver_->GetSpatialDiscretization();
  const auto& uk_man = diffusion_solver_->GetUnknownStructure();
  const auto& views = do_problem_.GetCellTransportViews();
  std::vector<double> full(num_local_nodes_ * G, 0.0);
  for (const auto& cell : do_problem_.GetGrid()->GetLocalCells())
  {
    const auto& spectrum = materials_.at(cell->block_id).spectrum;
    for (int i = 0; i < views[cell->local_id].GetNumNodes(); ++i)
    {
      const auto offset = (node_offsets_[cell->local_id] + static_cast<size_t>(i)) * G;
      for (size_t g = 0; g < G; ++g)
        full[offset + g] =
          spectrum[g] *
          coarse[sdm.MapDOFLocal(
            *cell, i, uk_man, 0, static_cast<unsigned int>(g / group_aggregation_size_))];
    }
  }
  return full;
}

std::vector<double>
SCDSAAcceleration::LaggedInflow() const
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
SCDSAAcceleration::ResetConvergenceHistory()
{
  consecutive_skipped_corrections_ = 0;
  consecutive_applied_corrections_ = 0;
  last_update_allows_convergence_ = false;
}

std::string
SCDSAAcceleration::GetPowerIterationConvergenceInfo() const
{
  if (last_skip_reason_.empty())
    return {};
  return "SCDSA correction = skipped (" + last_skip_reason_ + ")";
}

double
SCDSAAcceleration::PostPowerIteration()
{
  ++outer_iteration_;
  if (own_residual_pass_)
  {
    phi0_before_last_pass_ = ExtractPhi0(std::as_const(phi_new_local_).Data());
    lagged_inflow_before_ = LaggedInflow();
    SweepOnce();
  }
  // The eigenvalue whose fission source this update used.
  const double k_previous = solver_->GetEigenvalue();
  const auto G = static_cast<size_t>(num_groups_);
  const auto& views = do_problem_.GetCellTransportViews();

  // Scattering residual of the last pass. Groupset k's sweep used the new flux of the groupsets
  // solved before it and the flux before the pass of itself and the groupsets solved after it, so
  // its residual is the scattering source of the change in itself and those groupsets.
  const auto phi_star0 = ExtractPhi0(std::as_const(phi_new_local_).Data());
  auto phi0_change = phi_star0;
  for (std::size_t i = 0; i < phi0_change.size(); ++i)
    phi0_change[i] -= phi0_before_last_pass_[i];
  std::vector<double> work(phi_new_local_.Size(), 0.0);
  AddPhi0(phi0_change, work);
  q_moments_local_.Fill(0.0);
  const auto set_source = do_problem_.GetActiveSetSourceFunction();
  const auto num_moments = do_problem_.GetNumMoments();
  for (const auto gsid : GetGroupsetOrder())
  {
    const auto& groupset = groupsets_[gsid];
    set_source(groupset,
               q_moments_local_.Blocks(),
               GroupsetBlockedSpan<const double>(work, do_problem_.GetFluxMomentLayout()),
               APPLY_AGS_SCATTER_SOURCES | APPLY_WGS_SCATTER_SOURCES);
    for (const auto& cell : do_problem_.GetGrid()->GetLocalCells())
    {
      const auto& view = views[cell->local_id];
      for (int i = 0; i < view.GetNumNodes(); ++i)
        for (unsigned int m = 0; m < num_moments; ++m)
          for (auto g = groupset.first_group; g <= groupset.last_group; ++g)
            work[view.MapDOF(i, m, g)] = 0.0;
    }
  }
  auto residual0 = ExtractPhi0(std::as_const(q_moments_local_).Data());
  for (std::size_t i = 0; i < residual0.size(); ++i)
    residual0[i] -= fission_source0_[i];
  // The lagged angular fluxes the pass read differ from those it wrote. The change of their inward
  // current is a surface source of the error in the reading cell. It is spread uniformly over the
  // cell.
  {
    const auto inflow_after = LaggedInflow();
    const auto& unit_cell_matrices = do_problem_.GetUnitCellMatrices();
    for (const auto& cell : do_problem_.GetGrid()->GetLocalCells())
    {
      const auto& intV_shapeI = unit_cell_matrices[cell->local_id].intV_shapeI;
      double volume = 0.0;
      for (size_t i = 0; i < intV_shapeI.size(); ++i)
        volume += intV_shapeI(i);
      const auto num_nodes = static_cast<size_t>(views[cell->local_id].GetNumNodes());
      for (size_t g = 0; g < G; ++g)
      {
        const auto index = static_cast<std::size_t>(cell->local_id) * G + g;
        const double density = (inflow_after[index] - lagged_inflow_before_[index]) / volume;
        if (density == 0.0)
          continue;
        for (size_t i = 0; i < num_nodes; ++i)
          residual0[(node_offsets_[cell->local_id] + i) * G + g] += density;
      }
    }
  }

  // The Newton step is in the unknowns of the correction, each the sum of the transport groups of
  // a coarse group, so the flux scale and the change of the update are measured in them too.
  const auto coarse_star = Restrict(phi_star0);
  const auto coarse_change = Restrict(phi0_change);
  double local_scale = 0.0;
  double local_change = 0.0;
  for (std::size_t i = 0; i < coarse_star.size(); ++i)
  {
    local_scale = std::max(local_scale, std::fabs(coarse_star[i]));
    local_change = std::max(local_change, std::fabs(coarse_change[i]));
  }
  double scale = 0.0;
  double transport_change = 0.0;
  opensn::mpi_comm.all_reduce(local_scale, scale, mpi::op::max<double>());
  opensn::mpi_comm.all_reduce(local_change, transport_change, mpi::op::max<double>());

  // The corrected flux phi* + P e satisfies the collapsed diffusion eigenproblem
  // (L - mu F) e = mu M R F phi* + M R r, with R the restriction and P the prolongation, and the
  // fission production of P e zero, which fixes the scale of the eigenvector.
  WorkVectors vectors;
  Vec rhs = vectors.Duplicate(p_);
  Vec f_star = vectors.Duplicate(p_);
  Vec e = vectors.Duplicate(p_);
  Vec work_vec = vectors.Duplicate(p_);
  ToBordered(Restrict(residual0), work_vec);
  OpenSnPETScCall(MatMult(M_, work_vec, rhs));
  ToBordered(Restrict(FissionSource(phi_star0)), work_vec);
  OpenSnPETScCall(MatMult(M_, work_vec, f_star));

  // Newton converges to the root nearest its start, and the correction equation has one root per
  // diffusion eigenvalue. The first update starts from the dominant diffusion eigenvector, scaled
  // to the fission production of phi*, and its eigenvalue: the flat initial flux is a poor start.
  // Later updates continue along the branch the iteration is on: from e = 0, the transport iterate,
  // and the 1/k of the previous correction. At a transport eigenpair that root is e = 0, so the
  // correction vanishes at convergence.
  double mu = last_mu_ > 0.0 ? last_mu_ : 1.0 / k_previous;
  OpenSnPETScCall(VecSet(e, 0.0));
  if (last_mu_ == 0.0 and has_dominant_mode_)
  {
    PetscScalar production_x = 0.0;
    PetscScalar production_star = 0.0;
    OpenSnPETScCall(VecDot(p_, dominant_x_, &production_x));
    OpenSnPETScCall(VecSum(f_star, &production_star));
    if (PetscRealPart(production_x) != 0.0)
    {
      ToBordered(Restrict(phi_star0), work_vec);
      OpenSnPETScCall(
        VecAXPBYPCZ(e, production_star / production_x, -1.0, 0.0, dominant_x_, work_vec));
      mu = 1.0 / dominant_k_;
    }
  }
  const double roundoff = 100.0 * std::numeric_limits<double>::epsilon() * scale;
  const double step_tolerance = std::max(newton_relative_tol * transport_change, roundoff);
  std::string reason;
  bool solved = SolveCorrection(scale, step_tolerance, rhs, f_star, e, mu, reason);
  std::vector<double> correction;
  if (solved)
    FromBordered(e, correction);
  if (verbose_)
    log.Log0() << GetName() << ": power iteration " << outer_iteration_ << ", Newton "
               << (solved ? "converged" : "failed") << " in " << last_newton_iterations_
               << " iterations (" << num_factorizations_
               << " factorizations so far), k = " << 1.0 / mu;

  std::vector<double> corrected;
  if (solved)
  {
    std::fill(work.begin(), work.end(), 0.0);
    AddPhi0(Prolong(correction), work);
    const auto phi_new = std::as_const(phi_new_local_).Data();
    corrected.assign(phi_new.begin(), phi_new.end());
    for (std::size_t i = 0; i < corrected.size(); ++i)
      corrected[i] += work[i];
    // The power iteration normalizes its iterates by their fission production, so the corrected
    // flux must have a positive, finite one. The constraint p^T e = 0 keeps the production of the
    // flux only up to round-off relative to the correction, which a correction many orders larger
    // than the flux can exceed.
    const double production = ComputeFissionProduction(do_problem_, corrected);
    if (not std::isfinite(production) or production <= 0.0)
    {
      solved = false;
      reason = "invalid_corrected_flux";
    }
  }

  double k = 0.0;
  if (solved)
  {
    last_mu_ = mu;
    // Add the correction to the scalar flux and to every groupset's lagged angular fluxes. The
    // next sweep reads the old lagged fluxes, which the last pass left equal to the new ones.
    phi_new_local_.Assign(corrected);
    for (const auto& groupset : groupsets_)
      if (groupset.angle_agg and groupset.angle_agg->HasLocalDelayedAngularFlux())
      {
        const auto block = do_problem_.GetFluxBlock(groupset);
        const auto offset = phi_new_local_.GetBlockOffset(block);
        const auto size = std::as_const(phi_new_local_).Block(block).size();
        ApplyDSACorrectionToDelayedAngularFlux(
          do_problem_, groupset, std::span<const double>(work.data() + offset, size));
      }
    k = 1.0 / mu;
  }
  else
    // The transport iterate and its power-iteration eigenvalue.
    k = k_previous * ComputeFissionProduction(do_problem_, phi_new_local_.ConstBlocks()) /
        production_before_;
  phi_old_local_.Assign(std::as_const(phi_new_local_).Data());
  // The next sweep reads the old lagged fluxes, which become the newest ones, corrected or not.
  for (const auto& groupset : groupsets_)
    if (groupset.angle_agg and groupset.angle_agg->HasLocalDelayedAngularFlux())
      groupset.angle_agg->SetOldDelayedAngularDOFsFromSTLVector(
        groupset.angle_agg->GetNewDelayedAngularDOFsAsSTLVector());

  ++(solved ? num_applied_corrections_ : num_skipped_corrections_);
  consecutive_skipped_corrections_ = solved ? 0 : consecutive_skipped_corrections_ + 1;
  consecutive_applied_corrections_ = solved ? consecutive_applied_corrections_ + 1 : 0;
  last_skip_reason_ = solved ? std::string() : reason;
  if (not solved and (verbose_ or outer_iteration_ <= persistent_skip_warning_count))
    log.Log0Warning() << GetName() << ": correction skipped in power iteration " << outer_iteration_
                      << " (" << reason << ")";
  if (consecutive_skipped_corrections_ >= persistent_skip_warning_count and
      not warned_persistent_skips_)
  {
    warned_persistent_skips_ = true;
    log.Log0Warning() << no_wrap << GetName() << " skipped the last "
                      << consecutive_skipped_corrections_ << " corrections (last reason: " << reason
                      << "). Power iteration is proceeding without SCDSA acceleration. Configure a "
                         "stronger linear solver with petsc_options, or reduce the diffusion "
                         "system with fewer coarse_groups.";
  }
  // A corrected update and a skipped one are steps of different fixed-point maps. The owning
  // solver's convergence tests estimate the error from the changes of its last three updates,
  // which measure one map only if those updates were all corrected or all skipped (as for CMFD).
  last_update_allows_convergence_ =
    std::max(consecutive_skipped_corrections_, consecutive_applied_corrections_) >=
    updates_per_convergence_test;
  return k;
}

void
SCDSAAcceleration::DestroyNewtonOperators()
{
  for (Mat* mat : {&L_, &F_, &M_, &J_, &L_sub_, &F_sub_})
    if (*mat)
      MatDestroy(mat);
  for (Vec* vec : {&p_, &dominant_x_})
    if (*vec)
      VecDestroy(vec);
  for (KSP* ksp : {&ksp_, &l_solver_})
    if (*ksp)
      KSPDestroy(ksp);
  if (unknowns_)
    ISDestroy(&unknowns_);
  has_dominant_mode_ = false;
}

void
SCDSAAcceleration::BuildNewtonOperators()
{
  DestroyNewtonOperators();
  const auto& sdm = diffusion_solver_->GetSpatialDiscretization();
  const auto& uk_man = diffusion_solver_->GetUnknownStructure();
  const auto Gc = num_coarse_groups_;

  const auto num_local = static_cast<PetscInt>(sdm.GetNumLocalDOFs(uk_man));
  local_to_global_.assign(num_local, 0);
  std::vector<PetscInt> row_nodes(num_local, 0);
  for (const auto& cell : do_problem_.GetGrid()->GetLocalCells())
  {
    const auto num_nodes = sdm.GetCellMapping(*cell).GetNumNodes();
    for (size_t i = 0; i < num_nodes; ++i)
      for (unsigned int g = 0; g < Gc; ++g)
      {
        const auto local = sdm.MapDOFLocal(*cell, i, uk_man, 0, g);
        local_to_global_[local] = static_cast<PetscInt>(sdm.MapDOF(*cell, i, uk_man, 0, g));
        row_nodes[local] = static_cast<PetscInt>(num_nodes);
      }
  }
  const Mat& A = diffusion_solver_->GetSystemMatrix();
  PetscInt num_rows = 0;
  OpenSnPETScCall(MatGetSize(A, &num_rows, nullptr));
  num_unknowns_ = num_rows;
  const bool owns_border = opensn::mpi_comm.rank() == opensn::mpi_comm.size() - 1;
  const PetscInt local_rows = num_local + (owns_border ? 1 : 0);
  const PetscInt border = num_unknowns_;
  PetscInt row_begin = 0;
  PetscInt row_end = 0;
  OpenSnPETScCall(MatGetOwnershipRange(A, &row_begin, &row_end));
  OpenSnLogicalErrorIf(row_end - row_begin != num_local,
                       GetName() + ": unexpected diffusion matrix row ownership.");

  // Preallocation, an upper bound per row: the row of A, the cell block of every coarse group,
  // and the border column. The border row couples to every unknown.
  std::vector<PetscInt> l_diagonal(local_rows, 0);
  std::vector<PetscInt> l_off_diagonal(local_rows, 0);
  std::vector<PetscInt> cell_diagonal(local_rows, 0);
  std::vector<PetscInt> no_off_diagonal(local_rows, 0);
  for (PetscInt row = row_begin; row < row_end; ++row)
  {
    const auto local = row - row_begin;
    PetscInt num_columns = 0;
    const PetscInt* columns = nullptr;
    OpenSnPETScCall(MatGetRow(A, row, &num_columns, &columns, nullptr));
    for (PetscInt j = 0; j < num_columns; ++j)
      ++((columns[j] >= row_begin and columns[j] < row_end) ? l_diagonal[local]
                                                            : l_off_diagonal[local]);
    OpenSnPETScCall(MatRestoreRow(A, row, &num_columns, &columns, nullptr));
    const auto block = row_nodes[local] * static_cast<PetscInt>(Gc);
    l_diagonal[local] = std::min(local_rows, l_diagonal[local] + block + 1);
    if (not owns_border)
      ++l_off_diagonal[local];
    cell_diagonal[local] = std::min(local_rows, block);
  }
  if (owns_border)
  {
    l_diagonal[local_rows - 1] = local_rows;
    l_off_diagonal[local_rows - 1] = (border + 1) - local_rows;
  }
  for (Mat* mat : {&L_, &F_, &M_})
  {
    const bool is_l = mat == &L_;
    OpenSnPETScCall(MatCreate(opensn::mpi_comm, mat));
    OpenSnPETScCall(MatSetSizes(*mat, local_rows, local_rows, PETSC_DETERMINE, PETSC_DETERMINE));
    OpenSnPETScCall(MatSetType(*mat, MATAIJ));
    OpenSnPETScCall(
      MatSeqAIJSetPreallocation(*mat, 0, is_l ? l_diagonal.data() : cell_diagonal.data()));
    OpenSnPETScCall(
      MatMPIAIJSetPreallocation(*mat,
                                0,
                                is_l ? l_diagonal.data() : cell_diagonal.data(),
                                0,
                                is_l ? l_off_diagonal.data() : no_off_diagonal.data()));
  }

  // L starts as the diffusion operator A, row by row.
  for (PetscInt row = row_begin; row < row_end; ++row)
  {
    PetscInt num_columns = 0;
    const PetscInt* columns = nullptr;
    const PetscScalar* values = nullptr;
    OpenSnPETScCall(MatGetRow(A, row, &num_columns, &columns, &values));
    OpenSnPETScCall(MatSetValues(L_, 1, &row, num_columns, columns, values, ADD_VALUES));
    OpenSnPETScCall(MatRestoreRow(A, row, &num_columns, &columns, &values));
  }

  // Cell-local couplings: the mass matrix, the fission production, and the scattering between
  // coarse groups, each between the nodes of one cell. L and F share their nonzero pattern so that
  // J = L - mu F keeps it.
  const auto& unit_cell_matrices = do_problem_.GetUnitCellMatrices();
  for (const auto& cell : do_problem_.GetGrid()->GetLocalCells())
  {
    const auto& material = materials_.at(cell->block_id);
    const auto& mass = unit_cell_matrices[cell->local_id].intV_shapeI_shapeJ;
    const auto num_nodes = sdm.GetCellMapping(*cell).GetNumNodes();
    for (unsigned int g = 0; g < Gc; ++g)
      for (size_t i = 0; i < num_nodes; ++i)
        for (size_t j = 0; j < num_nodes; ++j)
        {
          const auto row = static_cast<PetscInt>(sdm.MapDOF(*cell, i, uk_man, 0, g));
          const double m = mass(i, j);
          for (unsigned int gp = 0; gp < Gc; ++gp)
          {
            const auto column = static_cast<PetscInt>(sdm.MapDOF(*cell, j, uk_man, 0, gp));
            OpenSnPETScCall(MatSetValue(
              F_, row, column, m * material.coarse_production[g * Gc + gp], ADD_VALUES));
            OpenSnPETScCall(MatSetValue(
              L_, row, column, -m * material.coarse_scattering[g * Gc + gp], ADD_VALUES));
            if (gp == g)
              OpenSnPETScCall(MatSetValue(M_, row, column, m, ADD_VALUES));
          }
        }
  }
  // The border row and column of the bordered Newton matrix, as explicit zeros in L.
  for (PetscInt local = 0; local < num_local; ++local)
  {
    const PetscInt row = local_to_global_[local];
    OpenSnPETScCall(MatSetValue(L_, row, border, 0.0, ADD_VALUES));
    OpenSnPETScCall(MatSetValue(L_, border, row, 0.0, ADD_VALUES));
  }
  if (owns_border)
    OpenSnPETScCall(MatSetValue(L_, border, border, 0.0, ADD_VALUES));
  for (Mat mat : {L_, F_, M_})
  {
    OpenSnPETScCall(MatAssemblyBegin(mat, MAT_FINAL_ASSEMBLY));
    OpenSnPETScCall(MatAssemblyEnd(mat, MAT_FINAL_ASSEMBLY));
  }
  OpenSnPETScCall(MatDuplicate(L_, MAT_COPY_VALUES, &J_));

  // p = F^T 1: the fission production of a correction e is p^T e.
  WorkVectors vectors;
  Vec ones = vectors.CreateFor(F_);
  OpenSnPETScCall(VecDuplicate(ones, &p_));
  OpenSnPETScCall(VecSet(ones, 1.0));
  if (owns_border)
    OpenSnPETScCall(VecSetValue(ones, border, 0.0, INSERT_VALUES));
  OpenSnPETScCall(VecAssemblyBegin(ones));
  OpenSnPETScCall(VecAssemblyEnd(ones));
  OpenSnPETScCall(MatMultTranspose(F_, ones, p_));

  // L and F without the border row and column, for the dominant-mode solve.
  PetscInt bordered_begin = 0;
  OpenSnPETScCall(MatGetOwnershipRange(L_, &bordered_begin, nullptr));
  OpenSnPETScCall(ISCreateStride(opensn::mpi_comm, num_local, bordered_begin, 1, &unknowns_));
  OpenSnPETScCall(MatCreateSubMatrix(L_, unknowns_, unknowns_, MAT_INITIAL_MATRIX, &L_sub_));
  OpenSnPETScCall(MatCreateSubMatrix(F_, unknowns_, unknowns_, MAT_INITIAL_MATRIX, &F_sub_));

  // Accelerations of other problems can have the same name, so the solvers keep their options apart
  // and put them in the global database only while they use them.
  petsc_options_db_ = std::make_unique<PETScOptionsDatabase>(GetName() + "_");
  if (not petsc_options_.empty())
    petsc_options_db_->Insert(petsc_options_);
  OpenSnPETScCall(KSPCreate(opensn::mpi_comm, &ksp_));
  ConfigureSolver(ksp_, J_, true, "newton_");
}

void
SCDSAAcceleration::ConfigureSolver(KSP ksp,
                                   Mat matrix,
                                   const bool bordered,
                                   const std::string& solver_prefix)
{
  // Estimated memory of an LU factorization with nested-dissection ordering, as for CMFD: a
  // mesh-like graph of n cells fills in to about n entries in 1D, 4 n log2(n) in 2D and
  // 6 n^(4/3) in 3D, each a dense block of the cell's unknowns, at about 12 bytes per stored entry
  // for L and U.
  const auto& grid = *do_problem_.GetGrid();
  const auto num_cells = static_cast<double>(grid.GetGlobalNumberOfCells());
  const double block = static_cast<double>(num_unknowns_) / std::max(num_cells, 1.0);
  const auto dimension = grid.GetDimension();
  const double cell_fill = dimension <= 1   ? 3.0 * num_cells
                           : dimension == 2 ? 4.0 * num_cells * std::log2(std::max(num_cells, 2.0))
                                            : 6.0 * std::pow(num_cells, 4.0 / 3.0);
  const double lu_bytes = 2.0 * 12.0 * block * block * cell_fill;
  const double budget = direct_bytes_per_rank * static_cast<double>(opensn::mpi_comm.size());
  bool direct = lu_bytes <= budget;

  OpenSnPETScCall(KSPSetOperators(ksp, matrix, matrix));
  OpenSnPETScCall(KSPSetOptionsPrefix(ksp, (GetName() + "_" + solver_prefix).c_str()));
  PC pc = nullptr;
  OpenSnPETScCall(KSPGetPC(ksp, &pc));
  std::string name;
  if (direct)
  {
    OpenSnPETScCall(KSPSetType(ksp, KSPPREONLY));
    OpenSnPETScCall(PCSetType(pc, PCLU));
#ifdef PETSC_HAVE_SUPERLU_DIST
    OpenSnPETScCall(PCFactorSetMatSolverType(pc, MATSOLVERSUPERLU_DIST));
    name = "LU (SuperLU_DIST)";
#elif defined(PETSC_HAVE_MUMPS)
    OpenSnPETScCall(PCFactorSetMatSolverType(pc, MATSOLVERMUMPS));
    name = "LU (MUMPS)";
#else
    direct = false;
#endif
  }
  if (not direct)
  {
    // FGMRES with an additive Schwarz preconditioner and ILU(0) subdomain solves. The bordered
    // matrix has a zero diagonal entry, so its subdomain factorizations shift zero pivots. The
    // user's petsc_options are inserted again after that default, so that they override it.
    OpenSnPETScCall(KSPSetType(ksp, KSPFGMRES));
    OpenSnPETScCall(PCSetType(pc, PCASM));
    if (bordered)
    {
      petsc_options_db_->Insert("-" + solver_prefix + "sub_pc_factor_shift_type nonzero");
      if (not petsc_options_.empty())
        petsc_options_db_->Insert(petsc_options_);
    }
    name = "FGMRES with ASM";
  }
  OpenSnPETScCall(
    KSPSetTolerances(ksp, linear_rel_tol, linear_abs_tol, PETSC_DEFAULT, linear_max_its));
  const PETScOptionsDatabase::Scope scope(*petsc_options_db_);
  OpenSnPETScCall(KSPSetFromOptions(ksp));
  if (bordered)
  {
    std::ostringstream description;
    description << name << " (estimated LU memory " << lu_bytes / (1024.0 * 1024.0 * 1024.0)
                << " GiB, budget " << direct_bytes_per_rank / (1024.0 * 1024.0 * 1024.0)
                << " GiB per rank)" << (petsc_options_.empty() ? "" : ", then petsc_options");
    solver_description_ = description.str();
  }
}

void
SCDSAAcceleration::AssembleJacobian(const double mu, Vec column)
{
  OpenSnPETScCall(MatCopy(L_, J_, SAME_NONZERO_PATTERN));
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
SCDSAAcceleration::LinearSolveAccepted(KSP ksp, Mat op, Vec b, Vec x)
{
  // The tolerances of the solver that computed x, after petsc_options.
  PetscReal rel_tol = 0.0;
  PetscReal abs_tol = 0.0;
  OpenSnPETScCall(KSPGetTolerances(ksp, &rel_tol, &abs_tol, nullptr, nullptr));
  WorkVectors vectors;
  Vec residual = vectors.Duplicate(b);
  OpenSnPETScCall(MatMult(op, x, residual));
  OpenSnPETScCall(VecAYPX(residual, -1.0, b));
  PetscReal residual_norm = 0.0;
  PetscReal rhs_norm = 0.0;
  PetscReal solution_norm = 0.0;
  PetscReal operator_norm = 0.0;
  OpenSnPETScCall(VecNorm(residual, NORM_2, &residual_norm));
  OpenSnPETScCall(VecNorm(b, NORM_2, &rhs_norm));
  OpenSnPETScCall(VecNorm(x, NORM_2, &solution_norm));
  OpenSnPETScCall(MatNorm(op, NORM_FROBENIUS, &operator_norm));
  const double backward_error =
    static_cast<double>(residual_norm) /
    (static_cast<double>(operator_norm) * static_cast<double>(solution_norm) +
     static_cast<double>(rhs_norm));
  // The backward error is not a number when b and x are zero, where only the absolute test holds.
  return residual_norm <= abs_tol or backward_error <= static_cast<double>(rel_tol);
}

void
SCDSAAcceleration::ToBordered(const std::vector<double>& local, Vec out) const
{
  OpenSnPETScCall(VecSet(out, 0.0));
  OpenSnPETScCall(VecSetValues(out,
                               static_cast<PetscInt>(local_to_global_.size()),
                               local_to_global_.data(),
                               local.data(),
                               INSERT_VALUES));
  OpenSnPETScCall(VecAssemblyBegin(out));
  OpenSnPETScCall(VecAssemblyEnd(out));
}

void
SCDSAAcceleration::FromBordered(Vec in, std::vector<double>& local) const
{
  local.assign(local_to_global_.size(), 0.0);
  if (not local.empty())
    OpenSnPETScCall(VecGetValues(
      in, static_cast<PetscInt>(local_to_global_.size()), local_to_global_.data(), local.data()));
}

bool
SCDSAAcceleration::SolveDominantMode(Vec x, double& k)
{
  WorkVectors vectors;
  Vec x_sub = vectors.CreateFor(L_sub_);
  OpenSnPETScCall(VecISCopy(x, unknowns_, SCATTER_REVERSE, x_sub));
  const PETScOptionsDatabase::Scope scope(*petsc_options_db_);
  OpenSnPETScCall(KSPCreate(opensn::mpi_comm, &l_solver_));
  ConfigureSolver(l_solver_, L_sub_, false, "dominant_");
  const auto result = SolveDominantEigenpairArnoldi(
    F_sub_,
    l_solver_,
    x_sub,
    arnoldi_dimension,
    dominant_mode_tolerance,
    max_arnoldi_restarts,
    [this](Vec b, Vec solution) { return LinearSolveAccepted(l_solver_, L_sub_, b, solution); });
  // Release the factorization before the Newton solver factors its own matrix. It frees the
  // memory, and PETSc before 3.25.6 cannot hold two SuperLU_DIST factorizations on one
  // communicator.
  OpenSnPETScCall(KSPDestroy(&l_solver_));
  dominant_iterations_ = result.iterations;
  if (result.converged)
  {
    k = result.eigenvalue;
    OpenSnPETScCall(VecSet(x, 0.0));
    OpenSnPETScCall(VecISCopy(x, unknowns_, SCATTER_FORWARD, x_sub));
  }
  OpenSnPETScCall(MatDestroy(&L_sub_));
  OpenSnPETScCall(MatDestroy(&F_sub_));
  return result.converged;
}

bool
SCDSAAcceleration::SolveCorrection(const double scale,
                                   const double step_tolerance,
                                   Vec rhs,
                                   Vec f_star,
                                   Vec e,
                                   double& mu,
                                   std::string& reason)
{
  const PetscInt border = num_unknowns_;
  const bool owns_border = opensn::mpi_comm.rank() == opensn::mpi_comm.size() - 1;
  WorkVectors vectors;
  Vec le = vectors.Duplicate(p_);
  Vec fe = vectors.Duplicate(p_);
  Vec r = vectors.Duplicate(p_);
  Vec d = vectors.Duplicate(p_);
  Vec unit = vectors.Duplicate(p_);
  OpenSnPETScCall(VecSet(unit, 0.0));
  if (owns_border)
    OpenSnPETScCall(VecSetValue(unit, border, 1.0, INSERT_VALUES));
  OpenSnPETScCall(VecAssemblyBegin(unit));
  OpenSnPETScCall(VecAssemblyEnd(unit));
  const PETScOptionsDatabase::Scope scope(*petsc_options_db_);

  bool converged = false;
  reason = "newton_not_converged";
  last_newton_iterations_ = 0;
  bool force_factorization = false;
  double previous_step = std::numeric_limits<double>::infinity();
  for (int it = 0; it < max_newton_iterations; ++it)
  {
    last_newton_iterations_ = it + 1;
    // Residual: (L e - mu (F e + f*) - rhs, p^T e), negated.
    OpenSnPETScCall(MatMult(L_, e, le));
    OpenSnPETScCall(MatMult(F_, e, fe));
    OpenSnPETScCall(VecAXPY(fe, 1.0, f_star));
    OpenSnPETScCall(VecWAXPY(r, -mu, fe, le));
    OpenSnPETScCall(VecAXPY(r, -1.0, rhs));
    PetscScalar production = 0.0;
    OpenSnPETScCall(VecDot(p_, e, &production));
    if (owns_border)
      OpenSnPETScCall(VecSetValue(r, border, production, INSERT_VALUES));
    OpenSnPETScCall(VecAssemblyBegin(r));
    OpenSnPETScCall(VecAssemblyEnd(r));
    OpenSnPETScCall(VecScale(r, -1.0));

    // Newton matrix [[L - mu F, -(F e + f*)], [p^T, 0]], refactored only when a chord step would
    // not be reliable.
    const bool factor = force_factorization or not factor_valid_ or
                        std::fabs(mu - factor_mu_) > chord_mu_tolerance * std::fabs(mu);
    if (factor)
    {
      OpenSnPETScCall(VecScale(fe, -1.0));
      AssembleJacobian(mu, fe);
      OpenSnPETScCall(KSPSetOperators(ksp_, J_, J_));
      OpenSnPETScCall(KSPSetReusePreconditioner(ksp_, PETSC_FALSE));
      factor_valid_ = true;
      factor_mu_ = mu;
      force_factorization = false;
      ++num_factorizations_;
    }
    else
      OpenSnPETScCall(KSPSetReusePreconditioner(ksp_, PETSC_TRUE));
    OpenSnPETScCall(KSPSolve(ksp_, r, d));
    KSPConvergedReason ksp_reason;
    OpenSnPETScCall(KSPGetConvergedReason(ksp_, &ksp_reason));
    // A chord step solves with the factorization of an older J, so its accuracy is judged only
    // for a fresh factorization. A failed chord step is retried with one.
    const bool accepted = ksp_reason >= 0 and (not factor or LinearSolveAccepted(ksp_, J_, r, d));
    if (not accepted)
    {
      factor_valid_ = false;
      if (not factor)
      {
        force_factorization = true;
        continue;
      }
      reason = "linear_solve_not_accepted";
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
    if (not factor and not(step <= chord_contraction * previous_step))
    {
      // The reused factorization does not contract here: discard the step and factor.
      force_factorization = true;
      continue;
    }
    OpenSnPETScCall(VecAXPY(e, 1.0, d));
    mu += PetscRealPart(dmu);
    previous_step = step;
    if (not std::isfinite(step) or not std::isfinite(mu))
      break;
    // The 1/k step is measured relative to 1/k as the flux step is to the flux scale.
    if (step <= step_tolerance and
        std::fabs(PetscRealPart(dmu)) <= step_tolerance / scale * std::fabs(mu))
    {
      converged = mu > 0.0;
      break;
    }
  }
  return converged;
}

} // namespace opensn
