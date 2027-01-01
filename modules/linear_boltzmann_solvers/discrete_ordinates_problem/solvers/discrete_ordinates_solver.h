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
   * Warn on rank zero when the projected neutron balance suggests a non-dominant solution.
   * Collective. Call after convergence, before reorienting an adjoint solution. Do not call it
   * after CheckLargestEigenvalue() has warned, so that a solve warns once.
   *
   * \param nonlinear Whether to probe unresolved fuel in a Newton solution.
   * \param previous Flux moments at the start of the last plain power iteration, borrowed
   * for this call. Pass null on all ranks for a nonlinear or accelerated solve.
   * \param steady_decay Whether recent estimates indicate geometric decay of the global
   * flux change. Used only when the growing region accounts for the positive change in fuel.
   * \param flat_power_iteration Whether the solve is an unaccelerated power iteration from a flat
   * flux, which the warning recommends as the comparison for every other solve. The warning then
   * advises to converge the scattering source in each power iteration instead.
   */
  void ObserveKEigenvalue(bool nonlinear,
                          const std::vector<double>* previous = nullptr,
                          bool steady_decay = false,
                          bool flat_power_iteration = false) const;

  /**
   * Returns whether `phi` can be the fundamental k-eigenvalue mode: the fraction of the cell
   * fission productions with the less common sign is at most kFundamentalModeTolerance. Otherwise
   * warns on rank 0 that the solution is a higher mode. Collective.
   */
  bool CheckFundamentalMode(const GroupsetBlockedSpan<const double>& phi) const;

  /**
   * Runs CheckLargestKEigenvalue() for the solution `phi` and `k_eff`. Unlike
   * CheckFundamentalMode(), it also detects a higher mode that has no flux in the cells or groups
   * of the fundamental mode. If the check fails, warns on rank 0 that `k_eff` may not be the
   * largest eigenvalue. The check neglects leakage, so it also fails for the largest eigenvalue.
   * It therefore only warns and never changes the status of the solve. The check is not a proof
   * for a flux that is negative in some cells. Warns on rank 0 if such a solution passes with a
   * negative fission source in some cells. A higher mode with a negative flux nearly always has
   * one, while a small negative flux at a node of a thick cell does not show a higher mode.
   * Collective.
   *
   * \return Whether the check failed and warned that `k_eff` may not be the largest eigenvalue,
   * on every rank.
   */
  bool CheckLargestEigenvalue(const GroupsetBlockedSpan<const double>& phi, double k_eff) const;

  /**
   * Largest fraction of the cell fission production that may have the less common sign before a
   * converged solve is reported as not converged. The fundamental mode of the transport
   * k-eigenproblem has a positive fission source (Krein-Rutman theorem). A higher mode f_n is
   * orthogonal to the positive fundamental adjoint: with w_c > 0 the fission-spectrum-weighted
   * importance of cell c, sum_c w_c f_c = 0 (Bell and Glasstone, Nuclear Reactor Theory, 1970). So
   * each sign carries at least w_min / (w_min + w_max) of its production, and this value detects
   * every higher mode whose importance varies by less than a factor of 999 over the fissile cells.
   * The value is a choice, not a bound. A discretization that does not preserve positivity, such as
   * discontinuous finite elements in optically thick cells, gives a fundamental mode a part of the
   * other sign that grows with the cell thickness, so no value separates both cases. The check is
   * therefore a diagnostic: the solve is reported as not converged with the possible causes, and
   * the user decides.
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
