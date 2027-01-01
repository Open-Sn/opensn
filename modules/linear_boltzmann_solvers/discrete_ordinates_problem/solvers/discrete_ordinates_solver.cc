// SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/solvers/discrete_ordinates_solver.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/discrete_ordinates_problem.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/iterative_methods/ags_linear_solver.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/iterative_methods/wgs_context.h"
#include "modules/linear_boltzmann_solvers/lbs_problem/iterative_methods/iteration_logging.h"
#include "modules/linear_boltzmann_solvers/lbs_problem/compute/lbs_compute.h"
#include "modules/linear_boltzmann_solvers/lbs_problem/vecops/lbs_vecops.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/iterative_methods/sweep_wgs_context.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep_chunks/sweep_chunk.h"
#include "framework/logging/log.h"
#include "framework/materials/multi_group_xs/multi_group_xs.h"
#include "framework/mesh/mesh/mesh.h"
#include "framework/utils/error.h"
#include "framework/runtime.h"
#include <algorithm>
#include <cmath>
#include <limits>
#include <numeric>
#include <optional>
#include <span>
#include <string>

namespace opensn
{

InputParameters
DiscreteOrdinatesSolver::GetInputParameters()
{
  InputParameters params = Solver::GetInputParameters();

  params.AddRequiredParameter<std::shared_ptr<Problem>>("problem",
                                                        "An existing discrete ordinates problem");
  params.AddOptionalParameter("max_ags_iterations",
                              100,
                              "Maximum number of across-groupset iterations per transport solve. "
                              "Used only when the problem has more than one groupset or a lagged "
                              "across-groupset source.");
  params.AddOptionalParameter(
    "ags_tolerance",
    1.0e-6,
    "Across-groupset convergence tolerance. It bounds the residual of the coupled system with the "
    "residual check, the relative change with the pointwise check, and the change in the units "
    "of the flux with the l2 check.");
  params.AddOptionalParameter(
    "ags_convergence_check",
    "residual",
    "Convergence check of the across-groupset iteration: `\"residual\"`, the largest residual "
    "of the iterate that a groupset solve starts from, in the measure of its own convergence "
    "test, `\"pointwise\"`, the largest change of any flux moment relative to the local flux, "
    "or `\"l2\"`, the absolute L2 norm of the change of all flux moments.");
  params.AddOptionalParameter(
    "ags_groupset_order",
    "ascending",
    "Order in which the across-groupset iteration solves the groupsets: `\"ascending\"`, groupset "
    "0 first, from high to low energy, `\"descending\"`, the last groupset first, from low to high "
    "energy, or `\"auto\"`, ascending in forward mode and descending in adjoint mode.");
  params.ConstrainParameterRange("max_ags_iterations", AllowableRangeLowLimit::New(1));
  params.ConstrainParameterRange("ags_tolerance", AllowableRangeLowLimit::New(1.0e-18));
  params.ConstrainParameterRange("ags_convergence_check",
                                 AllowableRangeList::New({"residual", "pointwise", "l2"}));
  params.ConstrainParameterRange("ags_groupset_order",
                                 AllowableRangeList::New({"ascending", "descending", "auto"}));

  return params;
}

DiscreteOrdinatesSolver::DiscreteOrdinatesSolver(const InputParameters& params)
  : Solver(params),
    do_problem_(params.GetSharedPtrParam<Problem, DiscreteOrdinatesProblem>("problem")),
    max_ags_iterations_(params.GetParamValue<unsigned int>("max_ags_iterations")),
    ags_tolerance_(params.GetParamValue<double>("ags_tolerance"))
{
  const auto check = params.GetParamValue<std::string>("ags_convergence_check");
  ags_convergence_check_ = check == "pointwise" ? AGSConvergenceCheck::POINTWISE
                           : check == "l2"      ? AGSConvergenceCheck::L2
                                                : AGSConvergenceCheck::RESIDUAL;
  const auto order = params.GetParamValue<std::string>("ags_groupset_order");
  ags_groupset_order_ = order == "descending" ? AGSGroupsetOrder::DESCENDING
                        : order == "auto"     ? AGSGroupsetOrder::AUTO
                                              : AGSGroupsetOrder::ASCENDING;
}

ScopedRestore
DiscreteOrdinatesSolver::PrepareSweepBuffers() const
{
  const auto Context = [this](int id) -> SweepWGSContext&
  { return dynamic_cast<SweepWGSContext&>(do_problem_->GetWGSContext(id)); };
  ScopedRestore release(
    [this, Context]
    {
      for (const auto& groupset : do_problem_->GetGroupsets())
        Context(groupset.id).sweep_chunk->FreeSweepBuffers();
    });
  for (const auto& groupset : do_problem_->GetGroupsets())
    Context(groupset.id).sweep_scheduler.PrepareForSolve();
  return release;
}

ScopedRestore
DiscreteOrdinatesSolver::ApplyAGSSettings() const
{
  auto ags_solver = do_problem_->GetAGSSolver();
  OpenSnLogicalErrorIf(not ags_solver, GetName() + ": AGS solver not available.");
  const unsigned int max_iterations = ags_solver->GetMaxIterations();
  const double tolerance = ags_solver->GetTolerance();
  const AGSConvergenceCheck check = ags_solver->GetConvergenceCheck();
  const AGSGroupsetOrder order = ags_solver->GetGroupsetOrder();
  // A lagged across-groupset source iterates even with one groupset.
  if (ags_solver->ReportsConvergence())
    ags_solver->SetMaxIterations(max_ags_iterations_);
  ags_solver->SetTolerance(ags_tolerance_);
  ags_solver->SetConvergenceCheck(ags_convergence_check_);
  ags_solver->SetGroupsetOrder(ags_groupset_order_);
  return ScopedRestore(
    [ags_solver, max_iterations, tolerance, check, order]
    {
      ags_solver->SetMaxIterations(max_iterations);
      ags_solver->SetTolerance(tolerance);
      ags_solver->SetConvergenceCheck(check);
      ags_solver->SetGroupsetOrder(order);
    });
}

void
DiscreteOrdinatesSolver::ValidateState() const
{
  OpenSnLogicalErrorIf(not do_problem_->IsBuilt(), GetName() + ": The problem has not been built.");
  do_problem_->ValidateConfiguration();

  std::vector<std::string> errors;
  CheckRequirements(errors);
  ThrowConfigurationErrors(GetName(), errors);
}

void
DiscreteOrdinatesSolver::RequireSteadyState(std::vector<std::string>& errors) const
{
  if (do_problem_->IsTimeDependent())
    errors.emplace_back("Problem is in time-dependent mode. Call problem.SetSteadyStateMode() "
                        "before using this solver.");
}

void
DiscreteOrdinatesSolver::RequireNoExternalSources(std::vector<std::string>& errors) const
{
  do_problem_->CheckNoExternalSources(
    "An eigenvalue problem has no external sources; remove them first.", errors);
}

void
DiscreteOrdinatesSolver::RequireFissionableMaterial(std::vector<std::string>& errors) const
{
  const auto& xs_map = do_problem_->GetBlockID2XSMap();
  int local_fissionable = 0;
  for (const auto& cell : do_problem_->GetGrid()->GetLocalCells())
  {
    const auto xs = xs_map.find(cell->block_id);
    if (xs != xs_map.end() and xs->second->IsFissionable())
    {
      local_fissionable = 1;
      break;
    }
  }
  int fissionable = 0;
  mpi_comm.all_reduce(local_fissionable, fissionable, mpi::op::max<int>());
  if (fissionable == 0)
    errors.emplace_back("A k-eigenvalue problem requires fissionable material in at least one "
                        "cell.");
}

void
DiscreteOrdinatesSolver::CheckKEigenRequirements(std::vector<std::string>& errors) const
{
  RequireSteadyState(errors);
  RequireNoExternalSources(errors);
  RequireFissionableMaterial(errors);
  if (do_problem_->HasUncollidedFlux())
    errors.emplace_back("uncollided flux is only supported by the steady-state fixed-source "
                        "solver.");
  if (do_problem_->GetOptions().csda_enabled)
    errors.emplace_back("CSDA is only supported by the steady-state fixed-source solver.");
}

std::size_t
DiscreteOrdinatesSolver::GetNumSweeps() const
{
  std::size_t total_num_sweeps = 0;
  for (size_t gsid = 0; gsid < do_problem_->GetNumWGSSolvers(); ++gsid)
  {
    auto wgs_solver = do_problem_->GetWGSSolver(gsid);
    auto context = wgs_solver->GetContext();
    auto wgs_context = std::dynamic_pointer_cast<WGSContext>(context);
    OpenSnLogicalErrorIf(not wgs_context, GetName() + ": Cast to WGSContext failed.");
    total_num_sweeps += wgs_context->counter_applications_of_inv_op;
  }
  return total_num_sweeps;
}

bool
DiscreteOrdinatesSolver::CheckTransportSolveConverged(const std::string& what) const
{
  IterationSummary summary;
  std::string label;
  auto ags_solver = do_problem_->GetAGSSolver();
  OpenSnLogicalErrorIf(not ags_solver, GetName() + ": AGS solver not available.");
  if (ags_solver->ReportsConvergence())
  {
    summary = ags_solver->GetLastSolveSummary();
    label = "AGS";
  }
  else
  {
    const auto context =
      std::dynamic_pointer_cast<WGSContext>(do_problem_->GetWGSSolver(0)->GetContext());
    OpenSnLogicalErrorIf(not context, GetName() + ": Cast to WGSContext failed.");
    summary = context->last_solve;
    label = "WGS";
  }

  if (summary.status == IterationStatus::CONVERGED)
    return true;
  // A single PETSc Richardson sweep (l_max_its = 1) applies no convergence test.
  if (summary.status == IterationStatus::NONE)
    log.Log0Warning() << GetName() << ": " << what
                      << " applied no convergence test (a single sweep), so it is not reported "
                         "as converged";
  else if (label == "AGS" and ags_convergence_check_ == AGSConvergenceCheck::RESIDUAL)
    // Each pass in which a groupset starts within l_abs_tol only sweeps it once, so a residual
    // below l_abs_tol falls at the rate of source iteration.
    log.Log0Warning() << GetName() << ": " << what << " did not converge ("
                      << FormatIterationSummary(label, summary)
                      << "). Increase max_ags_iterations or loosen ags_tolerance, and keep "
                         "ags_tolerance at or above l_abs_tol of the groupsets.";
  else if (label == "AGS")
    // The change between across-groupset iterates includes the error of the within-group solves,
    // so it stalls above ags_tolerance when they are not tight enough.
    log.Log0Warning() << GetName() << ": " << what << " did not converge ("
                      << FormatIterationSummary(label, summary)
                      << "). Increase max_ags_iterations or loosen ags_tolerance, or tighten "
                         "l_abs_tol of the groupsets: the across-groupset change cannot fall "
                         "below the error of the within-group solves. The residual check does "
                         "not stall this way.";
  else
    log.Log0Warning() << GetName() << ": " << what << " did not converge ("
                      << FormatIterationSummary(label, summary)
                      << "). Increase the iteration limit or loosen the tolerance.";
  return false;
}

void
DiscreteOrdinatesSolver::SetFlatFlux() const
{
  do_problem_->ZeroPhi();
  do_problem_->ZeroIncomingDelayedPsi();
  LBSVecOps::SetPhiVectorScalarValues(*do_problem_, PhiSTLOption::PHI_OLD, 1.0);
}

namespace
{
// For a matrix with nonpositive off-diagonals, elimination with positive pivots preserves
// those signs. All pivots are positive exactly for a nonsingular M-matrix. Stop before
// dividing by a marginal pivot. A zero column has no measured rate and supplies no evidence.
std::optional<bool>
IsSubcritical(std::span<double> matrix, const size_t n)
{
  for (size_t j = 0; j < n; ++j)
  {
    double norm = 0.0;
    for (size_t i = 0; i < n; ++i)
    {
      const double entry = matrix[i * n + j];
      if (not std::isfinite(entry) or (i != j and entry > 0.0))
        return std::nullopt;
      norm = std::max(norm, std::abs(entry));
    }
    if (norm == 0.0)
      matrix[j * n + j] = 1.0;
    else
      for (size_t i = 0; i < n; ++i)
        matrix[i * n + j] /= norm;
  }

  const double tolerance = 64.0 * static_cast<double>(n) * std::numeric_limits<double>::epsilon();
  for (size_t j = 0; j < n; ++j)
  {
    const double pivot = matrix[j * n + j];
    if (not std::isfinite(pivot) or std::abs(pivot) <= tolerance)
      return std::nullopt;
    if (pivot < 0.0)
      return false;
    for (size_t i = j + 1; i < n; ++i)
    {
      const double factor = matrix[i * n + j] / pivot;
      if (factor != 0.0)
        for (size_t k = j + 1; k < n; ++k)
          matrix[i * n + k] -= factor * matrix[j * n + k];
    }
  }
  return true;
}

// The group balance at the returned k should change sign across this interval.
constexpr double kMargin = 1.e-3;
// Resolve the regional part down to one millionth of the total production.
constexpr double kMinProductionShare = 1.e-6;
// At most three tables of 128 squared doubles (384 KiB) plus vectors linear in groups.
constexpr unsigned int kMaxBins = 128;

// Newton can leave a multiplying region without a measurable flux shape. Use the
// same relative scale as the power iteration check, applied to cell averages.
double
UnresolvedThreshold(const DiscreteOrdinatesProblem& problem)
{
  const auto blocks =
    problem.GetPhiNewLocal().ConstBlocks().GetGroupBlocks(problem.GetFluxMomentLayout());
  double sums[2] = {};
  for (const auto& cell : problem.GetGrid()->GetLocalCells())
  {
    const auto id = cell->local_id;
    const auto& view = problem.GetCellTransportViews()[id];
    const auto& weights = problem.GetUnitCellMatrices()[id].intV_shapeI;
    for (int i = 0; i < view.GetNumNodes(); ++i)
    {
      sums[1] += weights(i);
      for (unsigned int g = 0; g < problem.GetNumGroups(); ++g)
        sums[0] += weights(i) * std::abs(blocks[g][view.MapBlockDOF(i, 0, g)]);
    }
  }
  double global[2] = {};
  mpi_comm.all_reduce(sums, 2, global, mpi::op::sum<double>());
  return global[1] > 0.0 ? 1.e-6 * global[0] / global[1] : 0.0;
}

// Integrate loss and birth rates over owned cells. With no partition, retain just the
// row sums for choosing the partition. The two projections use the same transfer data.
void
ProjectBalance(const DiscreteOrdinatesProblem& problem,
               const std::vector<size_t>& bin,
               const std::vector<double>* previous,
               std::span<double> rates,
               std::optional<double> threshold = std::nullopt)
{
  const auto groups = problem.GetNumGroups();
  const size_t rows = bin.empty() ? groups : std::min(groups, kMaxBins);
  const size_t columns = bin.empty() ? 1 : rows;
  const auto Index = [&](unsigned int g, unsigned int gp)
  { return bin.empty() ? g : bin[g] * columns + bin[gp]; };
  const auto& layout = problem.GetFluxMomentLayout();
  const auto blocks = problem.GetPhiNewLocal().ConstBlocks().GetGroupBlocks(layout);
  const auto old = (previous == nullptr)
                     ? std::vector<std::span<const double>>{}
                     : GroupsetBlockedSpan<const double>(*previous, layout).GetGroupBlocks(layout);
  const bool adjoint = problem.IsAdjoint();
  const bool delayed = UseDelayedNeutronProduction(problem);
  const double upper_scale = (1.0 - kMargin) / problem.GetKEigenvalue();

  // Integrate consecutive cells of one material before applying its cross sections.
  // Keep signed cell integrals and exterior currents together. A negative tail in an
  // optically thick absorber is part of the discrete balance, even in the dominant mode.
  const size_t count = rows * columns;
  auto loss = rates.first(count);
  auto birth = rates.subspan(count, count);
  auto orientation = rates.subspan(2 * count, rows);
  // Newton tests each unresolved material subset separately. Combining the rates
  // of two fuels can conceal the more reactive one. Reduce only a flag in that case.
  std::vector<double> trial(threshold ? count + 1 : 0, 0.0);
  auto regional = threshold ? std::span<double>(trial) : rates.subspan(2 * count + rows);
  // After the restricted table, keep its production. For PI, split the positive
  // flux increment in fuel into contributions inside and outside the region.
  auto increments = previous ? regional.last(2) : std::span<double>{};
  std::vector<double> flux(groups, 0.0);
  std::vector<double> shape(groups, 0.0);
  bool selected = false;
  bool unresolved_mode = false;
  const auto Accumulate = [&](const MultiGroupXS& xs)
  {
    const auto& transfer = xs.GetTransferMatrices(adjoint);
    for (unsigned int g = 0; g < groups; ++g)
    {
      orientation[bin.empty() ? g : bin[g]] += flux[g];
      double removal = xs.GetSigmaTotal()[g];
      if (not transfer.empty())
        for (const auto& [_, gp, value] : transfer.front().Row(g))
        {
          if (gp == g)
            removal -= value;
          else if (gp < groups)
          {
            loss[Index(g, gp)] -= value * flux[gp];
            if (selected and (not threshold or shape[g] > 0.0))
              regional[Index(g, gp)] -= value * shape[gp];
          }
        }
      loss[Index(g, g)] += removal * flux[g];
      if (selected)
        regional[Index(g, g)] += removal * shape[g];
      if (xs.IsFissionable())
      {
        const auto& production = xs.GetProductionMatrix(adjoint)[g];
        for (unsigned int gp = 0; gp < groups; ++gp)
        {
          double yield = production[gp];
          if (delayed)
            yield += adjoint ? ComputeDelayedFissionProduction(xs, gp, g)
                             : ComputeDelayedFissionProduction(xs, g, gp);
          birth[Index(g, gp)] += yield * flux[gp];
          if (selected and (not threshold or shape[g] > 0.0))
          {
            const double added = yield * shape[gp];
            regional[Index(g, gp)] -= upper_scale * added;
            regional[count] += added;
          }
        }
      }
    }
    if (threshold and selected)
    {
      if (regional[count] > 0.0 and IsSubcritical(regional.first(count), rows) == false)
        unresolved_mode = true;
      std::fill(trial.begin(), trial.end(), 0.0);
    }
    std::fill(flux.begin(), flux.end(), 0.0);
    std::fill(shape.begin(), shape.end(), 0.0);
    selected = false;
  };

  const auto& boundaries = problem.GetSweepBoundaries();
  const MultiGroupXS* current = nullptr;
  std::vector<double> cell_flux(groups);
  for (const auto& cell : problem.GetGrid()->GetLocalCells())
  {
    const auto id = cell->local_id;
    const auto& view = problem.GetCellTransportViews()[id];
    const bool same_material = current == &view.GetXS();
    if (current and not same_material)
      Accumulate(*current);
    current = &view.GetXS();
    const auto& weights = problem.GetUnitCellMatrices()[id].intV_shapeI;
    double updated = 0.0, before = 0.0;
    for (unsigned int g = 0; g < groups; ++g)
    {
      double integral = 0.0;
      for (int i = 0; i < view.GetNumNodes(); ++i)
      {
        const auto dof = view.MapBlockDOF(i, 0, g);
        integral += weights(i) * blocks[g][dof];
        if (not old.empty())
          before += weights(i) * old[g][dof];
      }
      updated += integral;
      cell_flux[g] = integral;
    }
    // For unresolved groups in fuel, use a unit trial flux and restrict both
    // transfer indices to the same subset. Flush a material run if the subset changes.
    if (threshold and current->IsFissionable() and not unresolved_mode)
    {
      const double volume = view.GetVolume();
      const auto unresolved = [&](unsigned int g) { return cell_flux[g] <= *threshold * volume; };
      for (unsigned int g = 0; g < groups; ++g)
        if (same_material and unresolved(g) != (shape[g] > 0.0))
        {
          Accumulate(*current);
          break;
        }
      for (unsigned int g = 0; g < groups; ++g)
        if (not unresolved_mode and unresolved(g))
        {
          shape[g] = 1.0;
          selected = true;
        }
    }
    for (unsigned int g = 0; g < groups; ++g)
      flux[g] += cell_flux[g];

    // A spatially localized growing mode can disappear from a domain integral. Project
    // the same balance over the fissile cells growing in the last plain PI step.
    const bool retain =
      current->IsFissionable() and before > 0.0 and (1.0 - kMargin) * updated > before;
    if (previous and current->IsFissionable() and updated > before)
      increments[retain ? 0 : 1] += updated - before;
    if (retain)
    {
      selected = true;
      for (unsigned int g = 0; g < groups; ++g)
        shape[g] += cell_flux[g];
    }

    // Interior currents cancel over the domain. For the regional subset neglect
    // exchange with the rest of the mesh. Reflection has zero net current.
    for (size_t f = 0; f < cell->faces.size(); ++f)
    {
      const auto& face = cell->faces[f];
      if (not face.has_neighbor and not boundaries.at(face.neighbor_id)->IsReflecting())
        for (unsigned int g = 0; g < groups; ++g)
        {
          const double leakage = problem.GetCellOutflowViews()[id].Get(f, g);
          loss[Index(g, g)] += leakage;
          if (retain)
            regional[Index(g, g)] += leakage;
        }
    }
  }
  if (current)
    Accumulate(*current);
  if (threshold)
    rates.back() = unresolved_mode ? 1.0 : 0.0;
}

// Keep the loss and gain sides of the trial balance separate when coarsening. Otherwise
// a tiny supercritical group can disappear if it shares a bin with a well converged one.
std::vector<size_t>
BalanceBins(const DiscreteOrdinatesProblem& problem, double k_eff)
{
  const auto groups = problem.GetNumGroups();
  std::vector<size_t> bin(groups);
  if (groups <= kMaxBins)
  {
    std::iota(bin.begin(), bin.end(), 0);
    return bin;
  }
  std::vector<double> sums(3 * static_cast<size_t>(groups), 0.0);
  ProjectBalance(problem, {}, nullptr, sums);
  mpi_comm.all_reduce(sums, mpi::op::sum<double>());
  size_t positive = 0;
  for (unsigned int g = 0; g < groups; ++g)
  {
    const double sign = sums[2 * groups + g] < 0.0 ? -1.0 : 1.0;
    bin[g] = sign * sums[g] < sign * (1.0 - kMargin) * sums[groups + g] / k_eff;
    positive += bin[g];
  }
  if (positive == 0 or positive == groups)
  {
    for (size_t g = 0; g < groups; ++g)
      bin[g] = g * kMaxBins / groups;
    return bin;
  }
  const size_t split = std::clamp(positive * kMaxBins / groups, size_t{1}, size_t{kMaxBins - 1});
  size_t left = 0, right = 0;
  for (auto& b : bin)
    b = b ? left++ * split / positive : split + right++ * (kMaxBins - split) / (groups - positive);
  return bin;
}
} // namespace

void
DiscreteOrdinatesSolver::ObserveKEigenvalue(const bool nonlinear,
                                            const std::vector<double>* previous,
                                            const bool steady_decay,
                                            const bool flat_power_iteration) const
{
  const auto& problem = *do_problem_;
  const double k_eff = problem.GetKEigenvalue();
  const auto groups = problem.GetNumGroups();
  if (not std::isfinite(k_eff) or k_eff <= 0.0 or groups == 0 or
      groups > std::numeric_limits<int>::max() / 3)
    return;
  problem.PublishOutflowForHost();
  const auto bin = BalanceBins(problem, k_eff);
  const size_t n = std::min(groups, kMaxBins);
  const size_t count = n * n;
  std::vector<double> rates(2 * count + n + (previous ? count + 3 : (nonlinear ? 1 : 0)), 0.0);
  ProjectBalance(problem,
                 bin,
                 previous,
                 rates,
                 nonlinear ? std::optional{UnresolvedThreshold(problem)} : std::nullopt);
  mpi_comm.reduce(rates, mpi::op::sum<double>(), 0);
  if (mpi_comm.rank() != 0)
    return;

  // At k_eff / (1 - margin) the projected problem should be subcritical, at
  // k_eff / (1 + margin) supercritical. Reuse the rate tables for the two tests.
  std::span<double> upper(rates.data(), count);
  std::span<double> lower(rates.data() + count, count);
  // Orient whole columns by their integrated flux. This preserves spatial cancellations
  // while allowing a signed component of a higher mode to point in the positive direction.
  const std::span<const double> orientation(rates.data() + 2 * count, n);
  double total = 0.0;
  bool valid = true;
  // Bias marginal cancellations toward silence before normalizing columns.
  const double slack = 64.0 * static_cast<double>(n) * std::numeric_limits<double>::epsilon();
  for (size_t i = 0; i < count; ++i)
  {
    if (orientation[i % n] < 0.0)
    {
      upper[i] = -upper[i];
      lower[i] = -lower[i];
    }
    total += lower[i];
  }
  // A group that holds only round-off flux has rates of either sign. They carry no evidence.
  // Drop such a column if one of its rates has the wrong sign and all of them are negligible.
  for (size_t j = 0; j < n; ++j)
  {
    bool wrong_sign = false;
    double largest = 0.0;
    for (size_t i = 0; i < n; ++i)
    {
      const double loss = upper[i * n + j];
      const double birth = lower[i * n + j];
      wrong_sign = wrong_sign or birth < 0.0 or (i == j ? loss < 0.0 : loss > 0.0);
      largest = std::max({largest, std::abs(birth), k_eff * std::abs(loss)});
    }
    if (wrong_sign and largest <= kMinProductionShare * total)
      for (size_t i = 0; i < n; ++i)
        upper[i * n + j] = lower[i * n + j] = 0.0;
  }
  for (size_t i = 0; i < count; ++i)
  {
    if (lower[i] < 0.0)
      valid = false;
    const double source = lower[i] / k_eff;
    const double uncertainty = slack * std::abs(upper[i]);
    lower[i] = upper[i] - (1.0 + kMargin) * source - uncertainty;
    upper[i] -= (1.0 - kMargin) * source - uncertainty;
  }
  valid = valid and total > 0.0 and std::isfinite(total);
  // Global decay can conceal a smaller growing component. Attribute it to
  // this region only if almost all positive change in fuel occurs there.
  auto regional = std::span<double>(rates).subspan(2 * count + n);
  const bool relaxing =
    steady_decay and previous and regional[count + 2] <= kMargin * regional[count + 1];
  const bool probe =
    previous and valid and not relaxing and regional[count] > kMinProductionShare * total;
  if (not((nonlinear and rates.back() > 0.0) or
          (valid and (IsSubcritical(upper, n) == false or IsSubcritical(lower, n) == true)) or
          (probe and IsSubcritical(regional.first(count), n) == false)))
    return;
  // An unaccelerated power iteration from a flat flux is the comparison that the warning recommends
  // for every other solve. It can still stop at a smaller eigenvalue if its iterations do not
  // converge the scattering source. The mode of the largest eigenvalue then grows so slowly that
  // the tolerances are met first.
  std::string advice = "Check it with unaccelerated power iteration from a flat flux "
                       "(reset_phi0=True) without reading a restart.";
  if (flat_power_iteration)
    advice = "An unaccelerated power iteration from a flat flux can meet its tolerances before a "
             "slowly growing mode appears if its iterations do not converge the scattering "
             "source. Solve the groups that scatter into each other in one groupset, or converge "
             "the iterations between the groupsets (max_ags_iterations, ags_tolerance) and within "
             "them (l_max_its, l_abs_tol).";
  else if (problem.GetGroupsets().size() > 1)
    advice += " Converge the scattering between the groupsets in each power iteration of that "
              "check (max_ags_iterations, ags_tolerance).";
  log.Log0Warning() << GetName()
                    << ": The projected neutron balance suggests that k_eff may not be the "
                       "largest eigenvalue. "
                    << advice;
}

bool
DiscreteOrdinatesSolver::CheckLargestEigenvalue(const GroupsetBlockedSpan<const double>& phi,
                                                const double k_eff) const
{
  const auto result = CheckLargestKEigenvalue(*do_problem_, phi, k_eff);
  if (result == LargestKEigenvalueCheck::PASSED)
    return false;
  if (result == LargestKEigenvalueCheck::PASSED_WITH_NEGATIVE_FLUX)
  {
    if (ComputeMinoritySignFissionFraction(*do_problem_, phi) > 0.0)
      log.Log0Warning()
        << GetName()
        << ": The fission source is negative in some cells. The check that k_eff is "
           "the largest eigenvalue passed, but it is not a proof for a negative "
           "flux. Refine optically thick cells.";
    return false;
  }
  // The check neglects leakage, so it also fails for the largest eigenvalue if material that could
  // sustain k_eff in an infinite medium has almost no flux. A failure is evidence, not a proof
  // that k_eff is wrong. It therefore warns and leaves the status of the solve as it is.
  log.Log0Warning() << GetName() << ": k_eff = " << k_eff
                    << " may not be the largest eigenvalue. The cells and groups in which the "
                       "solution has no positive flux could sustain a larger one on their own. "
                       "Compare with unaccelerated power iteration from a flat flux "
                       "(reset_phi0=True) without reading a restart.";
  return true;
}

bool
DiscreteOrdinatesSolver::CheckFundamentalMode(const GroupsetBlockedSpan<const double>& phi) const
{
  const double fraction = ComputeMinoritySignFissionFraction(*do_problem_, phi);
  if (fraction <= kFundamentalModeTolerance)
    return true;
  log.Log0Warning() << GetName() << ": " << fraction
                    << " of the fission production has the opposite sign of the rest. The "
                       "fundamental mode has one sign everywhere, so the solution is either a "
                       "higher mode or a fundamental mode whose discretization does not preserve "
                       "positivity, as discontinuous elements in optically thick cells do. The "
                       "solve is reported as not converged. Refine optically thick cells, or "
                       "check k_eff with unaccelerated power iteration from a flat flux "
                       "(reset_phi0=True) without reading a restart.";
  return false;
}

} // namespace opensn
