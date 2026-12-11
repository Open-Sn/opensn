// SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/solvers/transient_solver.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/iterative_methods/ags_linear_solver.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/iterative_methods/sweep_wgs_context.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/discrete_ordinates_problem.h"
#include "modules/linear_boltzmann_solvers/lbs_problem/iterative_methods/iteration_logging.h"
#include "modules/linear_boltzmann_solvers/lbs_problem/compute/lbs_compute.h"
#include "framework/logging/log.h"
#include "framework/math/math_time_stepping.h"
#include "framework/utils/error.h"
#include "framework/utils/caliper_scopes.h"
#include "framework/utils/hdf_utils.h"
#include "framework/runtime.h"
#include "caliper/cali.h"
#include <algorithm>
#include <cmath>
#include <iomanip>
#include <limits>
#include <utility>

namespace opensn
{

namespace
{

/// Includes the RHS time term in the sweeps of `problem` until destroyed.
class ScopedRHSTimeTerm
{
public:
  explicit ScopedRHSTimeTerm(DiscreteOrdinatesProblem& problem)
  {
    for (size_t gsid = 0; gsid < problem.GetNumWGSSolvers(); ++gsid)
      if (auto context =
            std::dynamic_pointer_cast<SweepWGSContext>(problem.GetWGSSolver(gsid)->GetContext()))
      {
        context->sweep_chunk->IncludeRHSTimeTerm(true);
        contexts_.push_back(std::move(context));
      }
  }
  ScopedRHSTimeTerm(const ScopedRHSTimeTerm&) = delete;
  ScopedRHSTimeTerm& operator=(const ScopedRHSTimeTerm&) = delete;
  ScopedRHSTimeTerm(ScopedRHSTimeTerm&&) = delete;
  ScopedRHSTimeTerm& operator=(ScopedRHSTimeTerm&&) = delete;
  ~ScopedRHSTimeTerm()
  {
    for (const auto& context : contexts_)
      context->sweep_chunk->IncludeRHSTimeTerm(false);
  }

private:
  std::vector<std::shared_ptr<SweepWGSContext>> contexts_;
};

/// Sets the time step of `problem` until destroyed, then restores the previous one.
class ScopedTimeStep
{
public:
  ScopedTimeStep(LBSProblem& problem, double dt) : problem_(problem), dt_(problem.GetTimeStep())
  {
    problem_.SetTimeStep(dt);
  }
  ScopedTimeStep(const ScopedTimeStep&) = delete;
  ScopedTimeStep& operator=(const ScopedTimeStep&) = delete;
  ScopedTimeStep(ScopedTimeStep&&) = delete;
  ScopedTimeStep& operator=(ScopedTimeStep&&) = delete;
  ~ScopedTimeStep() { problem_.SetTimeStep(dt_); }

private:
  LBSProblem& problem_;
  const double dt_;
};

/// Sets `result` to the BDF2 starting state (1 + weight) current - weight previous. `result` may
/// be `previous`.
void
FormBDF2StartingState(const std::vector<double>& current,
                      const std::vector<double>& previous,
                      double weight,
                      std::vector<double>& result)
{
  if (weight == 0.0)
  {
    result = current;
    return;
  }
  result.resize(current.size());
  for (size_t i = 0; i < current.size(); ++i)
    result[i] = (1.0 + weight) * current[i] - weight * previous[i];
}

} // namespace
namespace
{

bool
HasFissionableMaterial(const DiscreteOrdinatesProblem& do_problem)
{
  for (const auto& [_, xs] : do_problem.GetBlockID2XSMap())
    if (xs->IsFissionable())
      return true;

  return false;
}

bool
HasPrecursorData(const DiscreteOrdinatesProblem& do_problem)
{
  for (const auto& [_, xs] : do_problem.GetBlockID2XSMap())
    if (xs->IsFissionable() and not xs->GetPrecursors().empty())
      return true;

  return false;
}

} // namespace

InputParameters
TransientSolver::GetInputParameters()
{
  InputParameters params = DiscreteOrdinatesSolver::GetInputParameters();
  params.ChangeExistingParamToOptional("name", "TransientSolver");
  params.AddOptionalParameter<double>("dt", 2.0e-3, "Time step");
  params.ConstrainParameterRange("dt", AllowableRangeLowLimit::New(1.0e-18));
  params.AddOptionalParameter<double>("stop_time", 0.1, "Final (absolute) time of the transient");
  params.ConstrainParameterRange("stop_time", AllowableRangeLowLimit::New(1.0e-16));
  params.AddOptionalParameter<double>("theta", 0.5, "Time differencing scheme");
  params.ConstrainParameterRange("theta", AllowableRangeLowLimit::New(1.0e-16));
  params.ConstrainParameterRange("theta", AllowableRangeHighLimit::New(1.0));
  params.AddOptionalParameter("time_scheme", "theta", "Time discretization: theta or bdf2.");
  params.ConstrainParameterRange("time_scheme", AllowableRangeList::New({"theta", "bdf2"}));
  params.AddOptionalParameter("verbose", true, "Verbose logging");
  params.AddOptionalParameter(
    "initial_state", "existing", "Initial state for the transient solve.");
  params.ConstrainParameterRange("initial_state", AllowableRangeList::New({"existing", "zero"}));

  return params;
}

void
TransientSolver::SetTimeStep(double dt)
{
  do_problem_->SetTimeStep(dt);
  dt_ = dt;
}

void
TransientSolver::SetTheta(double theta)
{
  OpenSnInvalidArgumentIf(bdf2_, GetName() + ": SetTheta applies only to time_scheme=\"theta\".");
  do_problem_->SetTheta(theta);
  theta_ = theta;
}

void
TransientSolver::ApplyTimeParameters()
{
  do_problem_->SetTimeStep(dt_);
  do_problem_->SetTheta(theta_);
}

BalanceTable
TransientSolver::ComputeBalanceTable() const
{
  // Before the first step there is no step to balance; report the current state.
  if (step_ == 0 or phi_prev_local_.empty() or last_dt_ <= 0.0 or last_theta_ <= 0.0)
    return opensn::ComputeBalanceTable(*do_problem_);

  // The theta scheme satisfies (N^{n+1} - N^n) / dt = R(t^{n+theta}) exactly, where N is the
  // inventory and R the net rate. Evaluate the rates at the intermediate state:
  // phi^{n+theta} = theta phi^{n+1} + (1 - theta) phi^n and t^{n+theta} = t^n + theta dt. The
  // outflow tallies come from the sweep of the last solve, which is at t^{n+theta}.
  const double theta = last_theta_;
  auto& phi_new_vector = do_problem_->GetPhiNewLocal();
  const auto phi_new = phi_new_vector.Data();
  const std::vector<double> phi_final(phi_new.begin(), phi_new.end());
  const double time_final = do_problem_->GetTime();
  const double dt_final = do_problem_->GetTimeStep();
  const double theta_final = do_problem_->GetTheta();

  BalanceTable table;
  try
  {
    for (size_t i = 0; i < phi_new.size(); ++i)
      phi_new[i] = theta * phi_final[i] + (1.0 - theta) * phi_prev_local_[i];
    do_problem_->SetTimeStep(last_solve_dt_);
    do_problem_->SetTheta(theta);
    do_problem_->SetTime(time_final - (1.0 - theta) * last_dt_);
    table = opensn::ComputeBalanceTable(*do_problem_, 1.0, &phi_prev_local_, &phi_final);

    // A BDF2 step balances exactly from its starting state N_hat = (1 + w) N^n - w N^{n-1}:
    // N^{n+1} - N_hat = theta_n dt R(t^{n+1}). Report the change from N^n, whose prediction adds
    // the history term N_hat - N^n = w (N^n - N^{n-1}). The inventories are always present in
    // time-dependent mode.
    if (last_history_weight_ > 0.0 and table.predicted_inventory_change and
        table.initial_inventory and table.final_inventory)
    {
      const double initial_inventory = ComputeParticleInventory(*do_problem_, phi_history_local_);
      table.predicted_inventory_change =
        *table.predicted_inventory_change + *table.initial_inventory - initial_inventory;
      table.initial_inventory = initial_inventory;
      table.actual_inventory_change = *table.final_inventory - initial_inventory;
    }
  }
  catch (...)
  {
    phi_new_vector.Assign(phi_final);
    do_problem_->SetTimeStep(dt_final);
    do_problem_->SetTheta(theta_final);
    do_problem_->SetTime(time_final);
    throw;
  }
  phi_new_vector.Assign(phi_final);
  do_problem_->SetTimeStep(dt_final);
  do_problem_->SetTheta(theta_final);
  do_problem_->SetTime(time_final);
  return table;
}

std::shared_ptr<TransientSolver>
TransientSolver::Create(const ParameterBlock& params)
{
  return CreateObject<TransientSolver>("lbs::TransientSolver", params);
}

TransientSolver::TransientSolver(const InputParameters& params) : DiscreteOrdinatesSolver(params)
{
  stop_time_ = params.GetParamValue<double>("stop_time");
  verbose_ = params.GetParamValue<bool>("verbose");
  initial_state_ = params.GetParamValue<std::string>("initial_state");
  // Applied to the problem by Initialize() and before each step, not here, so that constructing
  // a solver does not change a problem that another solver may be using.
  dt_ = params.GetParamValue<double>("dt");
  bdf2_ = params.GetParamValue<std::string>("time_scheme") == "bdf2";
  theta_specified_ = params.GetParametersAtAssignment().Has("theta");
  theta_ = bdf2_ ? 1.0 : params.GetParamValue<double>("theta");
}

void
TransientSolver::CheckPrecursorStatus()
{
  const auto& options = do_problem_->GetOptions();
  const bool use_precursors = options.use_precursors;
  const bool has_fissionable_material = HasFissionableMaterial(*do_problem_);
  const bool has_precursor_data = HasPrecursorData(*do_problem_);

  const bool unchanged = precursor_status_reported_ and use_precursors == last_use_precursors_ and
                         has_fissionable_material == last_has_fissionable_material_ and
                         has_precursor_data == last_has_precursor_data_;
  if (unchanged)
    return;

  const bool was_active = precursor_status_reported_ and last_use_precursors_ and
                          last_has_fissionable_material_ and last_has_precursor_data_;
  const bool is_active = use_precursors and has_fissionable_material and has_precursor_data;

  // The "fissionable material present but no precursor data" case is intentionally not warned
  // about here: LBSProblem::InitializeMaterials() already emits that warning, re-evaluated live
  // on every cross-section assignment (construction and SetXSMap), so duplicating it here would
  // just print the same information twice.
  if (use_precursors and not has_fissionable_material)
    log.Log0Warning() << GetName()
                      << ": use_precursors is enabled but no fissionable material is present";
  else if ((not use_precursors) and has_fissionable_material)
    log.Log0Warning() << GetName()
                      << ": fissionable material is present but use_precursors is disabled. "
                         "Running prompt-only transient.";
  else if (is_active and precursor_status_reported_ and not was_active)
    log.Log() << GetName() << ": Delayed-neutron precursor coupling is now active";

  last_use_precursors_ = use_precursors;
  last_has_fissionable_material_ = has_fissionable_material;
  last_has_precursor_data_ = has_precursor_data;
  precursor_status_reported_ = true;
}

void
TransientSolver::CheckRequirements(std::vector<std::string>& errors) const
{
  // A pending initial condition is loaded by InitializeSolver(), which then switches the problem to
  // time-dependent mode. Once loaded, it is not loaded again by this or any other solver. The
  // problem rejects setting it together with `read_restart_path`.
  if (do_problem_->HasPendingInitialCondition())
  {
    if (do_problem_->IsTimeDependent())
      errors.emplace_back(
        "`read_initial_condition_path` must be used with a problem that has not already been "
        "placed in time-dependent mode. The transient solver loads the initial condition and "
        "then switches the problem to time-dependent mode.");
  }
  else if (not do_problem_->IsTimeDependent())
    errors.emplace_back("Problem is in steady-state mode. Call problem.SetTimeDependentMode() "
                        "before using this solver.");

  if (bdf2_ and theta_specified_)
    errors.emplace_back("`theta` applies only to time_scheme=\"theta\".");
}

void
TransientSolver::InitializeSolver()
{
  CaliperPhaseScope cali_solve_phase("Solve", CaliperSolvePhaseDepth());
  CaliperRegionScope cali_transient("Transient", CaliperTransientScopeDepth());
  CALI_CXX_MARK_SCOPE("Initialize");

  log.Log() << "Initializing solver " << GetName();
  enforce_stop_time_ = false;
  converged_.reset();
  ApplyTimeParameters();

  const auto& options = do_problem_->GetOptions();
  bool restart_successful = false;
  bool initial_condition_successful = false;
  // Without restart data, "existing" continues the problem's state at the problem's time; "zero"
  // starts a new transient from a zero state at t = 0.
  const double start_time = initial_state_ == "zero" ? 0.0 : do_problem_->GetTime();

  auto& phi_new_local = do_problem_->GetPhiNewLocal();
  auto& precursor_new_local = do_problem_->GetPrecursorsNewLocal();
  auto& psi_new_local = do_problem_->GetPsiNewLocal();
  OpenSnLogicalErrorIf(phi_new_local.Empty(),
                       GetName() + ": Problem must be fully constructed before "
                                   "TransientSolver initialization.");

  // BDF2 starts with a backward-Euler step unless restart data restores the history.
  std::vector<std::vector<double>>().swap(psi_history_local_);
  std::vector<double>().swap(phi_history_local_);
  std::vector<double>().swap(precursor_history_local_);
  history_dt_ = 0.0;
  last_history_weight_ = 0.0;

  if (not options.restart.read_path.empty())
    restart_successful = ReadRestartData();
  else if (do_problem_->HasPendingInitialCondition())
    initial_condition_successful = ReadInitialConditionData();

  // Restart data or an initial condition sets the state and time; otherwise initial_state does.
  const bool state_loaded = restart_successful or initial_condition_successful;
  if (not state_loaded)
    do_problem_->SetTime(start_time);

  if (initial_state_ == "zero" and not state_loaded)
  {
    do_problem_->ZeroPhi();
    do_problem_->ZeroPrecursors();
    for (auto& psi : psi_new_local)
      std::fill(psi.begin(), psi.end(), 0.0);
  }

  CheckPrecursorStatus();

  if (not restart_successful)
  {
    // Sync psi_old with the steady-state angular flux before enabling RHS time term
    do_problem_->UpdatePsiOld();

    // Keep initialization side-effect free: zero/existing differ only by
    // initial-condition setup, not by additional sweeps.
    do_problem_->CopyPhiNewToOld();
  }

  // Sync with the current solution
  current_time_ = do_problem_->GetTime();
  const auto phi_current = std::as_const(phi_new_local).Data();
  phi_prev_local_.assign(phi_current.begin(), phi_current.end());
  precursor_prev_local_ = precursor_new_local;
}

void
TransientSolver::ExecuteSolver()
{
  CaliperPhaseScope cali_solve_phase("Solve", CaliperSolvePhaseDepth());
  CaliperRegionScope cali_transient("Transient", CaliperTransientScopeDepth());

  log.Log() << "Starting solver execution " << GetName();

  const auto& options = do_problem_->GetOptions();
  const double t0 = current_time_;
  const double tf = stop_time_;
  const double dt_nominal = dt_;

  OpenSnInvalidArgumentIf(tf < t0, GetName() + ": stop_time must be >= current_time");

  const double tol =
    64.0 * std::numeric_limits<double>::epsilon() * std::max({1.0, std::abs(tf), std::abs(t0)});
  if (tf - t0 <= tol)
    log.Log0Warning() << GetName() << ": stop_time (" << tf << ") is already reached at time " << t0
                      << "; no steps are taken. stop_time is an absolute time.";

  enforce_stop_time_ = true;
  CALI_CXX_MARK_LOOP_BEGIN(time_step, "TimeStep");
  try
  {
    while (true)
    {
      const double remaining = tf - current_time_;

      if (remaining <= tol)
      {
        current_time_ = tf;
        do_problem_->SetTime(current_time_);
        break;
      }

      CALI_CXX_MARK_LOOP_ITERATION(time_step, step_);

      if (pre_advance_callback_)
        pre_advance_callback_();

      const double dt = dt_;
      OpenSnLogicalErrorIf(dt <= 0.0, GetName() + ": dt must be positive");
      double step_dt = (remaining < dt) ? remaining : dt;
      // A BDF2 step may not grow by 1 + sqrt(2) or more. After a shorter step, such as the
      // shortened last step of a previous Execute, the steps double until they reach dt.
      if (bdf2_ and history_dt_ > 0.0)
        step_dt = std::min(step_dt, 2.0 * history_dt_);
      do_problem_->SetTimeStep(step_dt);
      do_problem_->SetTheta(theta_);
      do_problem_->SetTime(current_time_);

      // The public Advance() revalidates the problem if the callback changed it.
      Advance();

      if (post_advance_callback_)
        post_advance_callback_();

      if (options.restart.writes_enabled and do_problem_->TriggerRestartDump())
        WriteRestartData();

      if (std::abs(tf - current_time_) <= tol)
      {
        current_time_ = tf;
        do_problem_->SetTime(current_time_);
      }
    }
  }
  catch (...)
  {
    CALI_CXX_MARK_LOOP_END(time_step);
    SetTimeStep(dt_nominal);
    enforce_stop_time_ = false;
    throw;
  }
  CALI_CXX_MARK_LOOP_END(time_step);

  SetTimeStep(dt_nominal);
  enforce_stop_time_ = false;

  if (options.restart.writes_enabled)
    WriteRestartData();

  log.Log() << "Finished solver execution " << GetName();
}

void
TransientSolver::AdvanceSolver()
{
  CaliperPhaseScope cali_solve_phase("Solve", CaliperSolvePhaseDepth());
  CaliperRegionScope cali_transient("Transient", CaliperTransientScopeDepth());
  CALI_CXX_MARK_SCOPE("Advance");

  const auto& options = do_problem_->GetOptions();
  // Execute() applies the (possibly shortened) step itself.
  if (not enforce_stop_time_)
    ApplyTimeParameters();
  if (enforce_stop_time_ and stop_time_ <= current_time_)
  {
    if (verbose_)
      log.Log() << GetName() << " Advance skipped (stop_time <= current_time)";
    return;
  }
  CheckPrecursorStatus();
  do_problem_->RequireSourceMoments();

  const double dt = do_problem_->GetTimeStep();
  const double theta = do_problem_->GetTheta();
  auto& phi_new_local = do_problem_->GetPhiNewLocal();
  auto& precursor_new_local = do_problem_->GetPrecursorsNewLocal();
  auto& psi_old_local = do_problem_->GetPsiOldLocal();
  const bool has_fissionable_material = HasFissionableMaterial(*do_problem_);

  // A BDF2 step is a backward-Euler solve of size theta_n dt from the starting state
  // (1 + w) y^n - w y^{n-1} (see ComputeBDF2StepCoefficients).
  BDF2StepCoefficients bdf2;
  if (bdf2_)
  {
    if (history_dt_ > 0.0)
    {
      bool history_matches = phi_history_local_.size() == phi_new_local.Size() and
                             psi_history_local_.size() == psi_old_local.size();
      for (size_t gs = 0; history_matches and gs < psi_old_local.size(); ++gs)
        history_matches = psi_history_local_[gs].size() == psi_old_local[gs].size();
      if (options.use_precursors)
        history_matches &= precursor_history_local_.size() == precursor_new_local.size();
      if (not history_matches)
      {
        log.Log0Warning() << GetName()
                          << ": the problem's unknowns changed since the last step. BDF2 restarts "
                             "with a backward-Euler step.";
        history_dt_ = 0.0;
      }
    }
    OpenSnInvalidArgumentIf(history_dt_ > 0.0 and dt >= (1.0 + std::sqrt(2.0)) * history_dt_,
                            GetName() +
                              ": BDF2 is unstable when the time step grows by a factor "
                              "of 1 + sqrt(2) or more. The step after dt = " +
                              std::to_string(history_dt_) +
                              " cannot be dt = " + std::to_string(dt) + ".");
    bdf2 = ComputeBDF2StepCoefficients(dt, history_dt_);
  }
  const double history_weight = bdf2.history_weight;
  const double solve_dt = bdf2.theta * dt;
  const ScopedTimeStep solve_time_step(*do_problem_, solve_dt);

  // The diffusion acceleration operators must include the time absorption 1/(v theta dt) of this
  // step; they are rebuilt only when dt or theta changes.
  do_problem_->UpdateDSATimeAbsorption();

  // The state at the start of the step. For BDF2, phi_prev_local_, precursor_prev_local_ and
  // psi_old hold the starting state, and psi_history_local_ holds psi^n during the solve.
  std::vector<double> phi_start;
  std::vector<double> precursor_start;
  if (bdf2_)
  {
    const auto phi_current = std::as_const(phi_new_local).Data();
    phi_start.assign(phi_current.begin(), phi_current.end());
    FormBDF2StartingState(phi_start, phi_history_local_, history_weight, phi_prev_local_);
    if (options.use_precursors)
    {
      precursor_start = precursor_new_local;
      FormBDF2StartingState(
        precursor_start, precursor_history_local_, history_weight, precursor_prev_local_);
    }
    else
      precursor_prev_local_.clear();
    psi_history_local_.resize(psi_old_local.size());
    for (size_t gs = 0; gs < psi_old_local.size(); ++gs)
    {
      FormBDF2StartingState(
        psi_old_local[gs], psi_history_local_[gs], history_weight, psi_history_local_[gs]);
      psi_old_local[gs].swap(psi_history_local_[gs]);
    }
  }
  else
  {
    const auto phi_current = std::as_const(phi_new_local).Data();
    phi_prev_local_.assign(phi_current.begin(), phi_current.end());
    if (options.use_precursors)
      precursor_prev_local_ = precursor_new_local;
    else
      precursor_prev_local_.clear();
  }

  auto ags_solver = do_problem_->GetAGSSolver();
  OpenSnLogicalErrorIf(not ags_solver, GetName() + ": AGS solver not available.");

  try
  {
    const ScopedRHSTimeTerm rhs_time_term(*do_problem_);

    // The theta scheme solves for the state at t^{n+theta} and BDF2 for the state at t^{n+1};
    // evaluate time-dependent sources and boundaries there.
    do_problem_->SetTime(current_time_ + (bdf2_ ? dt : theta * dt));

    // Zero source moments before recomputing sources for this step
    do_problem_->ZeroQMoments();

    // Solve
    do_problem_->SetPhiOldFrom(phi_prev_local_);
    if (options.use_precursors)
      do_problem_->SetPrecursorsOldFrom(precursor_prev_local_);
    ags_solver->Solve();
  }
  catch (...)
  {
    // Leave the problem at the start of the step: a failed solve leaves a partial phi and psi.
    if (bdf2_)
    {
      phi_new_local.Assign(phi_start);
      // psi_old holds the starting state, which replaced psi^{n-1}, and psi_history_local_ holds
      // psi^n. Restore psi^n. psi^{n-1} cannot be recovered exactly from the starting state, so
      // the history is dropped and the next step is a backward-Euler step from the state at t^n.
      for (size_t gs = 0; gs < psi_old_local.size(); ++gs)
        psi_old_local[gs].swap(psi_history_local_[gs]);
      std::vector<std::vector<double>>().swap(psi_history_local_);
      history_dt_ = 0.0;
    }
    else
      phi_new_local.Assign(phi_prev_local_);
    do_problem_->GetPsiNewLocal() = psi_old_local;
    do_problem_->SetTime(current_time_);
    // phi_prev_local_ now holds the start of the failed step, not of the last completed step, so
    // that step can no longer be balanced.
    last_dt_ = 0.0;
    throw;
  }
  const bool step_converged =
    CheckTransportSolveConverged("Time step " + std::to_string(step_ + 1));
  converged_ = step_converged and converged_.value_or(true);
  // Recorded at the evaluation time of the solve, where the sweeps evaluated the boundaries.
  do_problem_->RecordBoundaryInflow();

  if (verbose_)
  {
    std::vector<IterationSummary> wgs_summaries;
    wgs_summaries.reserve(do_problem_->GetNumWGSSolvers());
    for (size_t gsid = 0; gsid < do_problem_->GetNumWGSSolvers(); ++gsid)
    {
      auto wgs_context =
        std::dynamic_pointer_cast<WGSContext>(do_problem_->GetWGSSolver(gsid)->GetContext());
      if (wgs_context and HasIterationStatus(wgs_context->last_solve))
        wgs_summaries.emplace_back(wgs_context->last_solve);
    }

    const auto ags_summary = ags_solver->GetLastSolveSummary();
    log.Log() << FormatTransientStepSummary(
      "TS", step_ + 1, dt, current_time_ + dt, ags_summary, wgs_summaries);
  }

  // The solve produced phi^{n+theta}. Advance the precursors with it, consistent with the delayed
  // source used in the solve, before extrapolating the flux to t^{n+1}.
  if (options.use_precursors)
    StepPrecursors();

  // Compute t^{n+1}
  const double inv_theta = 1.0 / theta;
  const auto& phi_prev = phi_prev_local_;
  const auto phi_new = phi_new_local.Data();
  for (size_t i = 0; i < phi_new.size(); ++i)
    phi_new[i] = inv_theta * (phi_new[i] + (theta - 1.0) * phi_prev[i]);

  if (verbose_ and has_fissionable_material and options.use_precursors)
  {
    const double FP_new = ComputeFissionProduction(*do_problem_, phi_new_local.ConstBlocks());
    log.Log() << GetName() << " FP = " << std::scientific << std::setprecision(6) << FP_new;
  }

  if (bdf2_)
  {
    phi_history_local_ = std::move(phi_start);
    precursor_history_local_ = std::move(precursor_start);
    history_dt_ = dt;
  }
  current_time_ += dt;
  last_dt_ = dt;
  last_theta_ = theta;
  last_solve_dt_ = solve_dt;
  last_history_weight_ = history_weight;
  do_problem_->SetTime(current_time_);
  do_problem_->UpdatePsiOld();
  ++step_;

  if (IsBalanceEnabled())
  {
    CALI_CXX_MARK_SCOPE("Balance");
    LogBalanceTable(ComputeBalanceTable(), last_dt_);
  }
}

void
TransientSolver::StepPrecursors()
{
  // Theta scheme for dC_j/dt = gamma_j sum_g nu_d sigma_f,g phi_g - lambda_j C_j at each node,
  // with phi = phi^{n+theta} (the current phi_new):
  //   C_j^{n+theta} = (C_j^n + theta dt gamma_j F_d phi^{n+theta}) / (1 + theta dt lambda_j),
  //   C_j^{n+1} = (C_j^{n+theta} - (1 - theta) C_j^n) / theta.
  const double theta = do_problem_->GetTheta();
  const double eff_dt = theta * do_problem_->GetTimeStep();
  const double inv_theta = 1.0 / theta;
  const auto phi_theta = std::as_const(do_problem_->GetPhiNewLocal()).Data();
  auto& precursor_new_local = do_problem_->GetPrecursorsNewLocal();
  const auto& discretization = do_problem_->GetSpatialDiscretization();
  const auto max_precursors = do_problem_->GetMaxPrecursorsPerMaterial();

  const auto& transport_views = do_problem_->GetCellTransportViews();
  for (const auto& cell : do_problem_->GetGrid()->GetLocalCells())
  {
    const auto& transport_view = transport_views[cell->local_id];
    const auto& xs = do_problem_->GetBlockID2XSMap().at(cell->block_id);
    const auto& precursors = xs->GetPrecursors();
    if (precursors.empty())
      continue;

    const auto& nu_delayed_sigma_f = xs->GetNuDelayedSigmaF();
    for (int i = 0; i < transport_view.GetNumNodes(); ++i)
    {
      double delayed_production = 0.0;
      for (unsigned int g = 0; g < do_problem_->GetNumGroups(); ++g)
        delayed_production += nu_delayed_sigma_f[g] * phi_theta[transport_view.MapDOF(i, 0, g)];

      const size_t node_base = discretization.MapDOFLocal(*cell, i) * max_precursors;
      for (unsigned int j = 0; j < precursors.size(); ++j)
      {
        const auto& precursor = precursors[j];
        const double c_old = precursor_prev_local_[node_base + j];
        const double c_theta = (c_old + eff_dt * precursor.fractional_yield * delayed_production) /
                               (1.0 + eff_dt * precursor.decay_constant);
        precursor_new_local[node_base + j] = inv_theta * (c_theta + (theta - 1.0) * c_old);
      }
    }
  }
}

bool
TransientSolver::ReadInitialConditionData()
{
  // CheckRequirements has checked that the problem is still in steady-state mode.

  double reconstruction_keff = 1.0;
  bool success = do_problem_->ReadRestartData(
    [&reconstruction_keff](hid_t file_id)
    { return H5ReadOptionalAttribute<double>(file_id, "keff", reconstruction_keff); },
    do_problem_->GetOptions().restart.read_initial_condition_path,
    true);
  OpenSnInvalidArgumentIf(
    not success, GetName() + ": failed to read transient initial condition from restart data.");

  // The restart data holds the steady-state time parameters; use this solver's.
  ApplyTimeParameters();
  current_time_ = do_problem_->GetTime();
  step_ = 0;

  do_problem_->SetTimeDependentMode(reconstruction_keff);
  do_problem_->MarkInitialConditionLoaded();

  return success;
}

bool
TransientSolver::ReadRestartData()
{
  bool success = do_problem_->ReadRestartData(
    [this](hid_t file_id)
    {
      bool read = true;
      if (H5Aexists(file_id, "transient_step") > 0)
        read &= H5ReadAttribute<unsigned int>(file_id, "transient_step", step_);

      bool file_bdf2 = false;
      read &= H5ReadOptionalAttribute<bool>(file_id, "bdf2", file_bdf2);
      const auto scheme_name = [](bool bdf2) { return bdf2 ? "\"bdf2\"" : "\"theta\""; };
      OpenSnInvalidArgumentIf(
        file_bdf2 != bdf2_,
        GetName() + ": the restart data was written with time_scheme=" + scheme_name(file_bdf2) +
          ", but this solver uses time_scheme=" + scheme_name(bdf2_) + ".");
      if (not bdf2_)
        return read;

      // The BDF2 history. Without it, the next step is a backward-Euler step.
      read &= H5ReadOptionalAttribute<double>(file_id, "bdf2_history_dt", history_dt_);
      if (history_dt_ <= 0.0)
        return read;
      const auto read_history =
        [&](const std::string& name, std::vector<double>& history, size_t expected_size)
      {
        read &= H5ReadDataset1D<double>(file_id, name, history);
        OpenSnInvalidArgumentIf(history.size() != expected_size,
                                GetName() + ": restart dataset `" + name + "` has size " +
                                  std::to_string(history.size()) + " but expected " +
                                  std::to_string(expected_size) + ".");
      };
      const auto& psi_old_local = do_problem_->GetPsiOldLocal();
      psi_history_local_.resize(psi_old_local.size());
      for (size_t gs = 0; gs < psi_old_local.size(); ++gs)
        read_history("bdf2_psi_history_gs" + std::to_string(gs),
                     psi_history_local_[gs],
                     psi_old_local[gs].size());
      // The scalar flux history is stored in [node][moment][group] order, like phi_new.
      read_history("bdf2_phi_history", phi_history_local_, do_problem_->GetPhiNewLocal().Size());
      phi_history_local_ =
        do_problem_->GetFluxMomentLayout().FromNodeMomentGroupOrder(phi_history_local_);
      if (H5Has(file_id, "bdf2_precursor_history"))
        read_history("bdf2_precursor_history",
                     precursor_history_local_,
                     do_problem_->GetPrecursorsNewLocal().size());
      return read;
    });

  if (success)
  {
    current_time_ = do_problem_->GetTime();
    // A resumed transient continues with the time step and theta stored in the restart data.
    dt_ = do_problem_->GetTimeStep();
    theta_ = do_problem_->GetTheta();
  }

  return success;
}

bool
TransientSolver::WriteRestartData()
{
  do_problem_->SetTime(current_time_);
  // Inside Execute, the problem holds the length of the current step, which can be shorter than
  // dt. Store dt, so that a resumed transient returns to it.
  ScopedTimeStep nominal_dt(*do_problem_, dt_);
  return do_problem_->WriteRestartData(
    [this](hid_t file_id)
    {
      bool written = H5CreateAttribute<unsigned int>(file_id, "transient_step", step_);
      written &= H5CreateAttribute<bool>(file_id, "bdf2", bdf2_);
      if (not bdf2_)
        return written;
      written &= H5CreateAttribute<double>(file_id, "bdf2_history_dt", history_dt_);
      if (history_dt_ <= 0.0)
        return written;
      for (size_t gs = 0; gs < psi_history_local_.size(); ++gs)
        written &= H5WriteDataset1D<double>(
          file_id, "bdf2_psi_history_gs" + std::to_string(gs), psi_history_local_[gs]);
      written &= H5WriteDataset1D<double>(
        file_id,
        "bdf2_phi_history",
        do_problem_->GetFluxMomentLayout().ToNodeMomentGroupOrder(phi_history_local_));
      if (not precursor_history_local_.empty())
        written &=
          H5WriteDataset1D<double>(file_id, "bdf2_precursor_history", precursor_history_local_);
      return written;
    });
}

void
TransientSolver::SetPreAdvanceCallback(std::function<void()> callback)
{
  pre_advance_callback_ = std::move(callback);
}

void
TransientSolver::SetPreAdvanceCallback(std::nullptr_t)
{
  pre_advance_callback_ = nullptr;
}

void
TransientSolver::SetPostAdvanceCallback(std::function<void()> callback)
{
  post_advance_callback_ = std::move(callback);
}

void
TransientSolver::SetPostAdvanceCallback(std::nullptr_t)
{
  post_advance_callback_ = nullptr;
}

} // namespace opensn
