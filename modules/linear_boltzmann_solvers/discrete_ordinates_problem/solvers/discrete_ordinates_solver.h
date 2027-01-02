// SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#pragma once

#include "modules/linear_boltzmann_solvers/lbs_problem/groupset_blocked_vector.h"
#include "modules/linear_boltzmann_solvers/lbs_problem/lbs_structs.h"
#include "modules/solver.h"
#include <memory>
#include <optional>
#include <string>
#include <vector>

namespace opensn
{

class DiscreteOrdinatesProblem;
class ScopedRestore;

/**
 * Base class for solvers that drive a DiscreteOrdinatesProblem.
 *
 * Solution and time state remain in the shared problem. A solver restores its temporary settings
 * before returning. Validation is collective.
 */
class DiscreteOrdinatesSolver : public Solver
{
public:
  /// Return the cumulative number of transport sweeps applied by all WGS solvers of the problem.
  std::size_t GetNumSweeps() const;

  /**
   * Returns whether the solution of this solver since the last Initialize() is converged.
   *
   * For the steady-state and k-eigenvalue solvers it describes the last Execute(). For the
   * transient solver it is true if every time step since Initialize() converged. It is false when
   * there has been no such solve, and after a solve that threw. It is also false after the
   * transient solver refuses to step because an earlier failed step left the angular flux invalid.
   * The value is the same on every rank.
   */
  bool IsConverged() const { return converged_.value_or(false); }

protected:
  explicit DiscreteOrdinatesSolver(const InputParameters& params);

  /// Requires a built problem, validates its configuration, then checks solver requirements.
  void ValidateState() const final;

  /**
   * Appends one message for each solver-specific requirement the problem violates.
   *
   * Problem-wide rules belong in DiscreteOrdinatesProblem::CheckConfigurationErrors. Requirements
   * based on rank-local state reduce it before appending an error.
   */
  virtual void CheckRequirements(std::vector<std::string>& errors) const = 0;

  /// Appends the error for a solver that requires steady-state mode.
  void RequireSteadyState(std::vector<std::string>& errors) const;

  /// Appends an error for each external source (volumetric, point, or incoming-flux boundary).
  void RequireNoExternalSources(std::vector<std::string>& errors) const;

  /// Appends an error if no cell has fissionable cross sections. Collective.
  void RequireFissionableMaterial(std::vector<std::string>& errors) const;

  /// Appends the requirements common to k-eigenvalue solvers. Collective.
  void CheckKEigenRequirements(std::vector<std::string>& errors) const;

  /**
   * Returns whether the last transport solve converged: the across-groupset iteration when the
   * problem has more than one groupset or a lagged across-groupset source, otherwise the
   * within-group solve. Only a solve whose
   * convergence test passed counts as converged; a single sweep without a test does not. If the
   * solve did not converge, logs a warning on rank 0. `what` names the solve in the message, for
   * example "Time step 3".
   */
  bool CheckTransportSolveConverged(const std::string& what) const;

  /**
   * Applies this solver's across-groupset settings to the problem's AGS solver and returns a guard
   * that restores the previous settings. With one groupset and no lagged across-groupset source,
   * the AGS solver keeps its single pass.
   */
  [[nodiscard]] ScopedRestore ApplyAGSSettings() const;

  /// Reserve sweep buffers for the solve. The guard frees them on exit.
  [[nodiscard]] ScopedRestore PrepareSweepBuffers() const;

  /**
   * Sets the old scalar flux to one and all other flux moments and lagged angular fluxes to zero,
   * so that the next solve does not depend on an earlier one, even one that failed.
   */
  void SetFlatFlux() const;

  /**
   * Return whether the minority sign accounts for at most kFundamentalModeTolerance
   * of the absolute cell fission production in `phi`. Warn on rank zero otherwise.
   * This diagnostic cannot identify the dominant eigenpair. Collective.
   */
  bool CheckFundamentalMode(const GroupsetBlockedSpan<const double>& phi) const;

  /// Print the comparison procedure on rank zero. Does not inspect or change the solution.
  void LogKEigenvalueGuidance() const;

  /**
   * Threshold for the sign check. A higher mode can have very little production of
   * one sign. Conversely, discontinuous elements in optically thick cells can give
   * the fundamental mode a negative tail. No threshold separates the two cases.
   */
  static constexpr double kFundamentalModeTolerance = 1.0e-3;

  std::shared_ptr<DiscreteOrdinatesProblem> do_problem_;

  /**
   * Result of the convergence test that IsConverged() reports, or unset without one. Every solver
   * unsets it when it initializes. A solver whose Execute() is one solve also unsets it when that
   * starts, before anything that can throw.
   */
  std::optional<bool> converged_;

private:
  unsigned int max_ags_iterations_;
  double ags_tolerance_;
  AGSConvergenceCheck ags_convergence_check_;
  AGSGroupsetOrder ags_groupset_order_;

public:
  static InputParameters GetInputParameters();
};

} // namespace opensn
