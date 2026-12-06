// SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#pragma once

#include "modules/solver.h"
#include <memory>
#include <string>
#include <vector>

namespace opensn
{

class DiscreteOrdinatesProblem;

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
   * problem has more than one groupset, otherwise the within-group solve. Only a solve whose
   * convergence test passed counts as converged; a single sweep without a test does not. If the
   * solve did not converge, logs a warning on rank 0. `what` names the solve in the message, for
   * example "Time step 3".
   */
  bool CheckTransportSolveConverged(const std::string& what) const;

  /**
   * Returns whether `phi` can be the fundamental k-eigenvalue mode: the fraction of the cell
   * fission productions with the less common sign is at most kFundamentalModeTolerance. Otherwise
   * warns on rank 0 that the solution is a higher mode. Collective.
   */
  bool CheckFundamentalMode(const std::vector<double>& phi) const;

  /**
   * Largest fraction of the cell fission production that may have the less common sign in a
   * fundamental mode. The spatial discretization can leave small negative cell fluxes in optically
   * thick cells; a higher mode puts a sizable fraction of the production on each side.
   */
  static constexpr double kFundamentalModeTolerance = 1.0e-3;

  std::shared_ptr<DiscreteOrdinatesProblem> do_problem_;

public:
  static InputParameters GetInputParameters();
};

} // namespace opensn
