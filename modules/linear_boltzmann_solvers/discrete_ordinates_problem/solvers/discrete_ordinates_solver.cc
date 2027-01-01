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

bool
DiscreteOrdinatesSolver::CheckLargestEigenvalue(const GroupsetBlockedSpan<const double>& phi,
                                                const double k_eff) const
{
  const auto result = CheckLargestKEigenvalue(*do_problem_, phi, k_eff);
  if (result == LargestKEigenvalueCheck::PASSED)
    return true;
  if (result == LargestKEigenvalueCheck::PASSED_WITH_NEGATIVE_FLUX)
  {
    if (not CheckFundamentalMode(phi))
      return false;
    if (ComputeMinoritySignFissionFraction(*do_problem_, phi) > 0.0)
      log.Log0Warning()
        << GetName()
        << ": The fission source is negative in some cells. The check that k_eff is "
           "the largest eigenvalue passed, but it is not a proof for a negative "
           "flux. Refine optically thick cells.";
    return true;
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
                       "compare with an unaccelerated power iteration from a flat start, which "
                       "cannot converge to a higher mode.";
  return false;
}

} // namespace opensn
