// SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/solvers/transient_solver.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/iterative_methods/ags_linear_solver.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/iterative_methods/sweep_wgs_context.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/discrete_ordinates_problem.h"
#include "modules/linear_boltzmann_solvers/lbs_problem/io/moment_order.h"
#include "modules/linear_boltzmann_solvers/lbs_problem/iterative_methods/iteration_logging.h"
#include "modules/linear_boltzmann_solvers/lbs_problem/compute/lbs_compute.h"
#include "framework/logging/log.h"
#include "framework/math/math_time_stepping.h"
#include "framework/utils/error.h"
#include "framework/utils/caliper_scopes.h"
#include "framework/utils/collective_error.h"
#include "framework/utils/hdf_utils.h"
#include "framework/runtime.h"
#include "caliper/cali.h"
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <format>
#include <iomanip>
#include <limits>
#include <utility>

namespace opensn
{

namespace
{

/**
 * Sets up the sweeps of `problem` for a time step until destroyed: they include the RHS time term,
 * and the groupset solves leave their final sweep to AdvanceAngularFlux.
 */
class ScopedTimeStepSweeps
{
public:
  explicit ScopedTimeStepSweeps(DiscreteOrdinatesProblem& problem)
  {
    for (size_t gsid = 0; gsid < problem.GetNumWGSSolvers(); ++gsid)
      if (auto context =
            std::dynamic_pointer_cast<SweepWGSContext>(problem.GetWGSSolver(gsid)->GetContext()))
      {
        context->sweep_chunk->IncludeRHSTimeTerm(true);
        context->DeferFinalSweep(true);
        contexts_.push_back(std::move(context));
      }
  }
  ScopedTimeStepSweeps(const ScopedTimeStepSweeps&) = delete;
  ScopedTimeStepSweeps& operator=(const ScopedTimeStepSweeps&) = delete;
  ScopedTimeStepSweeps(ScopedTimeStepSweeps&&) = delete;
  ScopedTimeStepSweeps& operator=(ScopedTimeStepSweeps&&) = delete;
  ~ScopedTimeStepSweeps()
  {
    for (const auto& context : contexts_)
    {
      context->sweep_chunk->IncludeRHSTimeTerm(false);
      context->DeferFinalSweep(false);
    }
  }

private:
  std::vector<std::shared_ptr<SweepWGSContext>> contexts_;
};

/**
 * Overwrites the stored angular flux psi^n of every groupset with psi^{n+1}, by one sweep per
 * groupset with the converged flux moments. The problem stores one angular flux, which the sweeps
 * of the step read as psi^n, so this follows the last of them. The sweep also recovers the solution
 * of a Krylov groupset solve, whose own final sweep the time step defers to this one.
 */
void
AdvanceAngularFlux(DiscreteOrdinatesProblem& problem)
{
  for (size_t gsid = 0; gsid < problem.GetNumWGSSolvers(); ++gsid)
  {
    auto context =
      std::dynamic_pointer_cast<SweepWGSContext>(problem.GetWGSSolver(gsid)->GetContext());
    OpenSnLogicalErrorIf(not context, "AdvanceAngularFlux: groupset solver is not a sweep solver.");
    context->AdvanceAngularFlux();
  }
}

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

TransientSolver::~TransientSolver() = default;

InputParameters
TransientSolver::GetInputParameters()
{
  InputParameters params = DiscreteOrdinatesSolver::GetInputParameters();
  params.ChangeExistingParamToOptional("name", "TransientSolver");
  params.AddOptionalParameter<double>("dt", 2.0e-3, "Time step");
  params.ConstrainParameterRange(
    "dt", AllowableRangeLowHighLimit::New(1.0e-18, std::numeric_limits<double>::max()));
  params.AddOptionalParameter<double>("stop_time", 0.1, "Final (absolute) time of the transient");
  params.ConstrainParameterRange(
    "stop_time", AllowableRangeLowHighLimit::New(1.0e-16, std::numeric_limits<double>::max()));
  params.AddOptionalParameter<double>("theta", 0.5, "Time differencing scheme");
  params.ConstrainParameterRange("theta", AllowableRangeLowHighLimit::New(1.0e-16, 1.0));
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
    // Computing this time backwards from the end can round to the other side of a pulse edge.
    do_problem_->SetTime(last_solve_time_);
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
  return CreateObject<TransientSolver>("TransientSolver", params);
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
  OpenSnLogicalErrorIf(phi_new_local.Empty(),
                       GetName() + ": Problem must be fully constructed before "
                                   "TransientSolver initialization.");

  // BDF2 starts with a backward-Euler step unless restart data restores the history.
#ifdef __OPENSN_WITH_GPU__
  device_psi_history_.reset();
#endif
  std::vector<std::vector<double>>().swap(psi_history_local_);
  std::vector<double>().swap(phi_history_local_);
  std::vector<double>().swap(precursor_history_local_);
  history_dt_ = 0.0;
  last_history_weight_ = 0.0;
  // phi_prev_local_ is set to the initial state below, so the last step can no longer be balanced.
  last_dt_ = 0.0;

  // Older restart files and new transients start with no clock correction.
  time_remainder_ = 0.0;
  // A failed restart read throws rather than continuing from a partly read state.
  if (not options.restart.read_path.empty())
    restart_successful = ReadRestartData();
  else if (do_problem_->HasPendingInitialCondition())
    initial_condition_successful = ReadInitialConditionData();

  // Restart data or an initial condition sets the state and time; otherwise initial_state does.
  const bool state_loaded = restart_successful or initial_condition_successful;
  if (not state_loaded)
    do_problem_->SetTime(start_time);

  // Zeroing the angular flux, like reading restart data, replaces an angular flux that a failed
  // step left mixed. "existing" keeps it, and stepping stays refused. The lagged angular flux is
  // zeroed first, so that the first sweep starts from a zero state even where a sweep reads it,
  // such as a classic Richardson AAH sweep across cycles. "existing" and restart data keep it.
  if (initial_state_ == "zero" and not state_loaded)
  {
    do_problem_->ZeroPhi();
    do_problem_->ZeroPrecursors();
    do_problem_->ZeroIncomingDelayedPsi();
    do_problem_->ZeroPsi();
  }

  CheckPrecursorStatus();

  // Keep initialization side-effect free: zero/existing differ only by initial-condition setup, not
  // by additional sweeps. The stored angular flux is the psi^n of the first step.
  if (not restart_successful)
    do_problem_->CopyPhiNewToOld();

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

  CheckAngularFluxValid();
  log.Log() << "Starting solver execution " << GetName();

  const auto& options = do_problem_->GetOptions();
  const double t0 = current_time_;
  const double tf = stop_time_;

  OpenSnInvalidArgumentIf(tf < t0,
                          std::format("{}: stop_time ({}) must not be earlier than the current "
                                      "time ({}).",
                                      GetName(),
                                      tf,
                                      t0));

  const auto first_step = step_;
  constexpr double roundoff = 64.0 * std::numeric_limits<double>::epsilon();
  const double interval_tol = roundoff * (tf - t0);
  if (tf == t0)
    log.Log0Warning() << GetName() << ": stop_time (" << tf << ") is already reached at time " << t0
                      << "; no steps are taken. stop_time is an absolute time.";

  enforce_stop_time_ = true;
  CALI_CXX_MARK_LOOP_BEGIN(time_step, "TimeStep");
  try
  {
    while (true)
    {
      if (current_time_ >= tf)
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
      const double remaining = (tf - current_time_) - time_remainder_;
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

      // Allow accumulated roundoff relative to the interval advanced here. Bound it
      // by the step size as well if a callback has reduced dt near the end of the run.
      const double step_tol = roundoff * step_dt * (step_ - first_step);
      if (current_time_ >= tf or
          std::abs((tf - current_time_) - time_remainder_) <= std::min(interval_tol, step_tol))
      {
        current_time_ = tf;
        time_remainder_ = 0.0;
        do_problem_->SetTime(current_time_);
      }
    }
  }
  catch (...)
  {
    CALI_CXX_MARK_LOOP_END(time_step);
    do_problem_->SetTimeStep(dt_);
    enforce_stop_time_ = false;
    throw;
  }
  CALI_CXX_MARK_LOOP_END(time_step);

  // Only the problem holds a step clipped to the stop time or BDF2 growth limit.
  // A callback may have changed the solver's nominal dt since Execute began.
  do_problem_->SetTimeStep(dt_);
  enforce_stop_time_ = false;

  if (options.restart.writes_enabled)
    WriteRestartData();

  log.Log() << "Finished solver execution " << GetName();
}

void
TransientSolver::PrepareBDF2AngularFlux(PsiLocalStorage& psi,
                                        double history_weight,
                                        [[maybe_unused]] bool use_device_history,
                                        size_t& num_psi_starting_states)
{
#ifdef __OPENSN_WITH_GPU__
  if (use_device_history)
  {
    if (not device_psi_history_)
    {
      auto storage = do_problem_->CreateAngularFluxStorage(0);
      for (size_t gs = 0; gs < psi.GetNumGroupsets(); ++gs)
      {
        if (not psi.IsAllocated(gs))
          storage->Release(gs);
        else if (history_weight > 0.0)
          storage->SetNodalVector(gs, psi_history_local_[gs]);
        else
          storage->Allocate(gs);
      }
      device_psi_history_ = std::move(storage);
      std::vector<std::vector<double>>().swap(psi_history_local_);
    }
    for (size_t gs = 0; gs < psi.GetNumGroupsets(); ++gs)
    {
      FormDevicePsiBDF2StartingState(psi, *device_psi_history_, gs, history_weight);
      ++num_psi_starting_states;
    }
    return;
  }
#endif
  // The sweeps read the stored angular flux as the state at the start of the step. Replace
  // psi^n with the starting state (1 + w) psi^n - w psi^{n-1}, and keep psi^n as the history
  // of the next step. The history is kept in nodal order, which every storage layout shares.
  psi_history_local_.resize(psi.GetNumGroupsets());
  for (size_t gs = 0; gs < psi.GetNumGroupsets(); ++gs)
  {
    auto psi_current = psi.GetNodalVector(gs);
    if (history_weight > 0.0)
    {
      FormBDF2StartingState(
        psi_current, psi_history_local_[gs], history_weight, psi_history_local_[gs]);
      psi.SetNodalVector(gs, psi_history_local_[gs]);
    }
    psi_history_local_[gs] = std::move(psi_current);
    ++num_psi_starting_states;
  }
}

void
TransientSolver::AdvanceSolver()
{
  CaliperPhaseScope cali_solve_phase("Solve", CaliperSolvePhaseDepth());
  CaliperRegionScope cali_transient("Transient", CaliperTransientScopeDepth());
  CALI_CXX_MARK_SCOPE("Advance");

  CheckAngularFluxValid();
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
  // Carry the roundoff of each addition into the next clock update. Otherwise a short
  // pulse at a large time origin can gain or lose a step. Keep the physical dt unchanged.
  const double clock_step = dt + time_remainder_;
  const double end_time = current_time_ + clock_step;
  const double solve_time = bdf2_ ? end_time : current_time_ + (theta * dt + time_remainder_);
  OpenSnInvalidArgumentIf(not std::isfinite(end_time) or end_time <= current_time_,
                          GetName() +
                            ": dt is too small or too large to advance the current time.");
  auto& phi_new_local = do_problem_->GetPhiNewLocal();
  auto& precursor_new_local = do_problem_->GetPrecursorsNewLocal();
  auto& psi = do_problem_->GetPsiNewLocal();
  const bool has_fissionable_material = HasFissionableMaterial(*do_problem_);

  // A BDF2 step is a backward-Euler solve of size theta_n dt from the starting state
  // (1 + w) y^n - w y^{n-1} (see ComputeBDF2StepCoefficients).
  BDF2StepCoefficients bdf2;
#ifdef __OPENSN_WITH_GPU__
  const bool use_device_history =
    bdf2_ and do_problem_->UseGPUs() and LBSProblem::HasIntegratedMemory();
#else
  constexpr bool use_device_history = false;
#endif
  if (bdf2_)
  {
    if (history_dt_ > 0.0)
    {
      bool history_matches = phi_history_local_.size() == phi_new_local.Size();
#ifdef __OPENSN_WITH_GPU__
      if (device_psi_history_)
        history_matches &=
          use_device_history and DevicePsiHistoryMatches(psi, *device_psi_history_);
      else
#endif
      {
        history_matches &= psi_history_local_.size() == psi.GetNumGroupsets();
        for (size_t gs = 0; history_matches and gs < psi.GetNumGroupsets(); ++gs)
          history_matches =
            psi_history_local_[gs].size() == (psi.IsAllocated(gs) ? psi.Size(gs) : 0);
      }
      if (options.use_precursors)
        history_matches &= precursor_history_local_.size() == precursor_new_local.size();
      if (not history_matches)
      {
        log.Log0Warning() << GetName()
                          << ": the problem's unknowns changed since the last step. BDF2 restarts "
                             "with a backward-Euler step.";
#ifdef __OPENSN_WITH_GPU__
        device_psi_history_.reset();
#endif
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

  // The state at the start of the step. For BDF2, phi_prev_local_ and precursor_prev_local_ hold
  // the starting state. The stored angular flux becomes the starting state during the step, and
  // psi_history_local_ then holds psi^n (see the start of the solve below).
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
  const auto sweep_buffers = PrepareSweepBuffers();
  const auto ags_settings = ApplyAGSSettings();

  // Everything up to the commit of the new time and step runs here, so that a failure anywhere in
  // it leaves the problem at the start of the step, or marks the angular flux mixed if it was
  // already being overwritten.
  bool angular_flux_overwritten = false;
  bool step_converged = false;
  // The number of groupsets whose stored angular flux holds the BDF2 starting state.
  size_t num_psi_starting_states = 0;
  try
  {
    if (bdf2_)
      PrepareBDF2AngularFlux(psi, history_weight, use_device_history, num_psi_starting_states);

    {
      const ScopedTimeStepSweeps time_step_sweeps(*do_problem_);

      // The theta scheme solves for the state at t^{n+theta} and BDF2 for the state at t^{n+1}.
      // Evaluate time-dependent sources and boundaries there.
      do_problem_->SetTime(solve_time);

      // Zero source moments before recomputing sources for this step
      do_problem_->ZeroQMoments();

      // Solve
      do_problem_->SetPhiOldFrom(phi_prev_local_);
      if (options.use_precursors)
        do_problem_->SetPrecursorsOldFrom(precursor_prev_local_);
      ags_solver->Solve();

      // The sweeps of the solve read psi^n. The final sweep overwrites it with psi^{n+1}.
      angular_flux_overwritten = true;
      AdvanceAngularFlux(*do_problem_);
    }

    // The work up to the end time is rank-local and can fail on some ranks only. A failure on any
    // rank is raised on every rank before the next collective, so that all of them take the
    // failure path below and none commits the step.
    RunWithCollectiveErrors(
      [&]
      {
        step_converged = CheckTransportSolveConverged("Time step " + std::to_string(step_ + 1));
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
            "TS", step_ + 1, dt, end_time, ags_summary, wgs_summaries);
        }

        // The solve produced phi^{n+theta}. Advance the precursors with it, consistent with the
        // delayed source used in the solve, before extrapolating the flux to t^{n+1}.
        if (options.use_precursors)
          StepPrecursors();

        // Compute t^{n+1}
        const double inv_theta = 1.0 / theta;
        const auto& phi_prev = phi_prev_local_;
        const auto phi_new = phi_new_local.Data();
        for (size_t i = 0; i < phi_new.size(); ++i)
          phi_new[i] = inv_theta * (phi_new[i] + (theta - 1.0) * phi_prev[i]);

        // The problem moves to the end time before the solver commits the step, so that a failure
        // here leaves both at the start time.
        do_problem_->SetTime(end_time);
      });

    if (verbose_ and has_fissionable_material and options.use_precursors)
    {
      const double FP_new = ComputeFissionProduction(*do_problem_, phi_new_local.ConstBlocks());
      log.Log() << GetName() << " FP = " << std::scientific << std::setprecision(6) << FP_new;
    }
  }
  catch (...)
  {
    // Leave the problem at the start of the step: a failed solve leaves a partial phi, and a later
    // failure may leave phi^{n+theta} or phi^{n+1} and stepped precursors. The angular flux
    // changes only from the final sweeps on. Once they began, psi^n cannot be restored, so the
    // problem marks the angular flux mixed and no solver steps until it is replaced. It is marked
    // first, so that a failure of the cleanup below cannot leave it unmarked.
    if (angular_flux_overwritten)
      do_problem_->MarkAngularFluxMixed();
    if (bdf2_)
    {
      phi_new_local.Assign(phi_start);
      if (options.use_precursors)
        precursor_new_local = precursor_start;
      // Before the final sweeps, the groupsets that hold the starting state get psi^n back from
      // the history. psi^{n-1} cannot be recovered exactly from the starting state, so the history
      // is dropped and the next step is a backward-Euler step from the state at t^n.
      if (not angular_flux_overwritten)
        for (size_t gs = 0; gs < num_psi_starting_states; ++gs)
          if (history_weight > 0.0)
          {
#ifdef __OPENSN_WITH_GPU__
            if (device_psi_history_)
              psi.AdoptFrom(*device_psi_history_, gs);
            else
#endif
              psi.SetNodalVector(gs, psi_history_local_[gs]);
          }
#ifdef __OPENSN_WITH_GPU__
      device_psi_history_.reset();
#endif
      std::vector<std::vector<double>>().swap(psi_history_local_);
      history_dt_ = 0.0;
    }
    else
    {
      phi_new_local.Assign(phi_prev_local_);
      if (options.use_precursors)
        precursor_new_local = precursor_prev_local_;
    }
    do_problem_->SetTime(current_time_);
    // phi_prev_local_ now holds the start of the failed step, not of the last completed step, so
    // that step can no longer be balanced.
    last_dt_ = 0.0;
    throw;
  }

  converged_ = step_converged and converged_.value_or(true);
  if (bdf2_)
  {
    phi_history_local_ = std::move(phi_start);
    precursor_history_local_ = std::move(precursor_start);
    history_dt_ = dt;
  }
  // FastTwoSum with the larger addend first. Commit only after a successful step.
  time_remainder_ = std::abs(current_time_) >= std::abs(clock_step)
                      ? (current_time_ - end_time) + clock_step
                      : (clock_step - end_time) + current_time_;
  current_time_ = end_time;
  last_dt_ = dt;
  last_theta_ = theta;
  last_solve_time_ = solve_time;
  last_solve_dt_ = solve_dt;
  last_history_weight_ = history_weight;
  ++step_;

  if (IsBalanceEnabled())
  {
    CALI_CXX_MARK_SCOPE("Balance");
    LogBalanceTable(ComputeBalanceTable(), last_dt_);
  }
}

void
TransientSolver::CheckAngularFluxValid() const
{
  // A step can fail on some ranks only, and the other ranks then complete it. The ranks agree, so
  // that all of them refuse to step, and the marker is set on every rank, so that the problem is
  // in the same state on all of them until the angular flux is replaced.
  const bool mixed = do_problem_->IsAngularFluxMixedOnAnyRank();
  if (mixed)
    do_problem_->MarkAngularFluxMixed();
  OpenSnLogicalErrorIf(
    mixed,
    GetName() + ": a previous time step on this problem failed, on this or another rank, while it "
                "overwrote the stored angular flux with the state at the end of the step, so the "
                "angular flux mixes two time levels. Call Initialize() with "
                "initial_state=\"zero\" or restart data before taking another step.");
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
  const bool success = do_problem_->ReadRestartData(
    [this](hid_t file_id)
    {
      bool read = true;
      if (H5Aexists(file_id, "transient_step") > 0)
        read &= H5ReadAttribute<unsigned int>(file_id, "transient_step", step_);

      read &= H5ReadOptionalAttribute<double>(file_id, "transient_time_remainder", time_remainder_);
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
      // The size of each dataset is checked before it is read, so that a malformed file cannot make
      // the reader allocate an arbitrary amount of memory. Only the dataset is read, never an
      // attribute of the same name.
      const auto read_history =
        [&](const std::string& name, std::vector<double>& history, size_t expected_size)
      {
        std::uint64_t size = 0;
        if (not H5GetDataset1DSize(file_id, name, size))
        {
          read = false;
          return;
        }
        OpenSnInvalidArgumentIf(size != expected_size,
                                GetName() + ": restart dataset `" + name + "` has size " +
                                  std::to_string(size) + " but expected " +
                                  std::to_string(expected_size) + ".");
        read &= H5ReadDataset1DRanges<double>(file_id, name, {{0, size}}, history);
      };
      // The angular flux history is stored in nodal order (PsiLocalStorage::GetNodalVector). The
      // problem reads its own angular flux after this, so the expected size comes from the layout.
      const auto& psi = std::as_const(*do_problem_).GetPsiNewLocal();
      psi_history_local_.resize(psi.GetNumGroupsets());
      for (size_t gs = 0; gs < psi.GetNumGroupsets(); ++gs)
        read_history(
          "bdf2_psi_history_gs" + std::to_string(gs), psi_history_local_[gs], psi.Size(gs));
      // Both time levels use the writer's [node][moment][group] order.
      // Recover the same physical harmonic in the reader's groupset blocks.
      std::vector<double> history;
      const auto& layout = do_problem_->GetFluxMomentLayout();
      read_history("bdf2_phi_history", history, layout.GetNumLocalDOFs());
      if (read)
      {
        const auto order = detail::ReadMomentOrder(file_id, *do_problem_, GetName(), false);
        phi_history_local_.assign(layout.GetStorageSize(), 0.0);
        size_t k = 0;
        for (uint64_t node = 0; node < layout.GetNumLocalNodes(); ++node)
          for (const auto m : order)
            for (unsigned int g = 0; g < layout.GetNumGroups(); ++g)
              phi_history_local_[layout.MapDOF(node, m, g)] = history[k++];
      }
      // Each rank reads its own file, so a rank-local fallback to backward Euler would make the
      // ranks take different steps. The writer stores the precursor history whenever the problem
      // has precursors and uses them, so here it is required, and its absence fails on every rank.
      const size_t precursor_size = do_problem_->GetPrecursorsNewLocal().size();
      if (do_problem_->GetOptions().use_precursors and precursor_size > 0)
        OpenSnInvalidArgumentIf(not H5Has(file_id, "bdf2_precursor_history"),
                                GetName() +
                                  ": the BDF2 restart data has no precursor history, but the "
                                  "problem uses precursors. Set use_precursors to the value it had "
                                  "when the restart data was written.");
      if (H5Has(file_id, "bdf2_precursor_history"))
        read_history("bdf2_precursor_history", precursor_history_local_, precursor_size);
      return read;
    });

#ifdef __OPENSN_WITH_GPU__
  if (success)
    device_psi_history_.reset();
#endif
  // A failed read throws on every rank, so the transient never starts from a partly read state.
  current_time_ = do_problem_->GetTime();
  // A resumed transient continues with the time step and theta stored in the restart data.
  dt_ = do_problem_->GetTimeStep();
  theta_ = do_problem_->GetTheta();

  return success;
}

bool
TransientSolver::WriteRestartData()
{
  do_problem_->SetTime(current_time_);
  // Inside Execute, the problem holds the length of the current step, which can be shorter than
  // dt. Store dt, so that a resumed transient returns to it.
  ScopedTimeStep nominal_dt(*do_problem_, dt_);

  // A post-advance callback can replace the material map before the automatic restart write.
  // If that resized the precursor state, the next step is a backward-Euler step, so write no
  // history. The precursor stride is the largest family count over the whole material map, so
  // every rank takes the same branch.
  double restart_history_dt = history_dt_;
  if (bdf2_ and history_dt_ > 0.0)
  {
    const auto expected =
      do_problem_->GetOptions().use_precursors ? do_problem_->GetPrecursorsNewLocal().size() : 0;
    if (precursor_history_local_.size() != expected)
      restart_history_dt = 0.0;
  }

  return do_problem_->WriteRestartData(
    [this, restart_history_dt](hid_t file_id)
    {
      bool written = H5CreateAttribute<unsigned int>(file_id, "transient_step", step_);
      written &= H5CreateAttribute<double>(file_id, "transient_time_remainder", time_remainder_);
      written &= H5CreateAttribute<bool>(file_id, "bdf2", bdf2_);
      if (not bdf2_)
        return written;
      written &= H5CreateAttribute<double>(file_id, "bdf2_history_dt", restart_history_dt);
      if (restart_history_dt <= 0.0)
        return written;
      const auto WritePsiHistory = [file_id](size_t gs, const auto& values)
      {
        return H5WriteDataset1D<double>(
          file_id, "bdf2_psi_history_gs" + std::to_string(gs), values);
      };
#ifdef __OPENSN_WITH_GPU__
      if (device_psi_history_)
      {
        for (size_t gs = 0; gs < device_psi_history_->GetNumGroupsets(); ++gs)
          written &= WritePsiHistory(gs, device_psi_history_->GetNodalVector(gs));
      }
      else
#endif
      {
        for (size_t gs = 0; gs < psi_history_local_.size(); ++gs)
          written &= WritePsiHistory(gs, psi_history_local_[gs]);
      }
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
