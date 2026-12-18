// SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#pragma once

#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/solvers/discrete_ordinates_solver.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/compute/discrete_ordinates_compute.h"
#include <memory>
#include <string>
#include <functional>
#include <optional>
#include <vector>

namespace opensn
{

class DiscreteOrdinatesProblem;
class PsiLocalStorage;

class TransientSolver : public DiscreteOrdinatesSolver
{
public:
  explicit TransientSolver(const InputParameters& params);

  ~TransientSolver() override;

  void SetTimeStep(double dt);
  void SetTheta(double theta);
  void StepPrecursors();
  void SetPreAdvanceCallback(std::function<void()> callback);
  void SetPreAdvanceCallback(std::nullptr_t);
  void SetPostAdvanceCallback(std::function<void()> callback);
  void SetPostAdvanceCallback(std::nullptr_t);
  double GetCurrentTime() const { return current_time_; }
  unsigned int GetStep() const { return step_; }
  /**
   * Return true if a time step was taken since the last Initialize() and the transport solve of
   * every such step converged. A step whose solve did not converge makes this false until the next
   * Initialize().
   */
  bool IsConverged() const { return converged_.value_or(false); }
  BalanceTable ComputeBalanceTable() const;

protected:
  /// Requires time-dependent mode, except while the problem's steady-state initial condition
  /// (`read_initial_condition_path`) is still pending: Initialize() loads it once and switches the
  /// mode itself. Later initializations, by this or another solver, use the current state.
  void CheckRequirements(std::vector<std::string>& errors) const override;
  void InitializeSolver() override;
  void ExecuteSolver() override;
  void AdvanceSolver() override;

private:
  /// Sets this solver's time step and theta on the problem.
  void ApplyTimeParameters();

  /// Form the BDF2 starting angular flux for each allocated groupset and keep psi^n as history.
  /// Count completed groupsets so a failed step can restore their angular flux.
  void PrepareBDF2AngularFlux(PsiLocalStorage& psi,
                              double history_weight,
                              bool use_device_history,
                              size_t& num_psi_starting_states);

  /// Reads the restart data. Throws on every rank if the read failed on any rank. Collective.
  bool ReadRestartData();
  bool ReadInitialConditionData();
  bool WriteRestartData();

  /**
   * Re-evaluates the current precursor state (use_precursors vs. presence of fissionable
   * material and delayed-neutron data in the active cross-section map) and logs a warning
   * or informational message only when that status has changed since the last check. This
   * keeps the reported status accurate across cross-section swaps (e.g. via
   * Problem.SetXSMap), rather than reflecting only a one-time check made at Initialize().
   */
  void CheckPrecursorStatus();

  /**
   * Throws on every rank if a failed step, of this or another solver, left the problem's stored
   * angular flux mixing two time levels (DiscreteOrdinatesProblem::IsAngularFluxMixed()) on any
   * rank, and then marks it on every rank. Collective.
   */
  void CheckAngularFluxValid() const;

  /// Unset until a step is taken after Initialize(), then whether every step converged.
  std::optional<bool> converged_;

  /// Scalar flux and precursors that the last step started from: the state at t^n for the theta
  /// scheme and the BDF2 starting state (1 + w) y^n - w y^{n-1} for BDF2.
  std::vector<double> phi_prev_local_;
  std::vector<double> precursor_prev_local_;

  /// BDF2 history: the state at the start of the last step and that step's size. Initialize()
  /// clears it, unless restart data restores it, and the next step is a backward-Euler step. The
  /// host and checkpoint representation uses the nodal order of GetNodalVector.
  std::vector<std::vector<double>> psi_history_local_;
  std::unique_ptr<PsiLocalStorage> device_psi_history_;
  std::vector<double> phi_history_local_;
  std::vector<double> precursor_history_local_;
  double history_dt_ = 0.0;

  /// State tracked by CheckPrecursorStatus() to detect transitions.
  bool precursor_status_reported_ = false;
  bool last_use_precursors_ = false;
  bool last_has_fissionable_material_ = false;
  bool last_has_precursor_data_ = false;

  /// Time discretization values and methods. dt_ and theta_ are this solver's settings; the
  /// problem holds the values of the step being taken.
  double dt_ = 0.0;
  /// 1 for BDF2, whose steps are backward-Euler solves.
  double theta_ = 0.0;
  bool bdf2_ = false;
  bool theta_specified_ = false;
  double stop_time_ = 0.1;
  double current_time_ = 0.0;
  /// Rounding remainder of the clock. The accumulated time is current_time_ + time_remainder_.
  double time_remainder_ = 0.0;
  /// Time-discretization parameters used by the most recent completed Advance.
  double last_dt_ = 0.0;
  double last_theta_ = 0.0;
  double last_solve_time_ = 0.0;
  /// Size of the solve of the last step (theta_n dt for BDF2) and its BDF2 history weight w.
  double last_solve_dt_ = 0.0;
  double last_history_weight_ = 0.0;
  unsigned int step_ = 0;
  bool verbose_ = true;
  bool enforce_stop_time_ = false;
  std::string initial_state_;
  std::function<void()> pre_advance_callback_;
  std::function<void()> post_advance_callback_;

public:
  static InputParameters GetInputParameters();

  static std::shared_ptr<TransientSolver> Create(const ParameterBlock& params);
};

} // namespace opensn
