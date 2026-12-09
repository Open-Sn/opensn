// SPDX-FileCopyrightText: 2024 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#pragma once

#include "modules/linear_boltzmann_solvers/lbs_problem/lbs_problem.h"
#include "modules/linear_boltzmann_solvers/lbs_problem/iterative_methods/iteration_logging.h"
#include "framework/math/linear_solver/linear_system_solver.h"
#include "framework/utils/timer.h"
#include <string>
#include <vector>

namespace opensn
{

/**Solver for Across-Groupset (AGS) solves.*/
class AGSLinearSolver : public LinearSystemSolver
{
public:
  AGSLinearSolver(LBSProblem& lbs_problem, std::vector<std::shared_ptr<LinearSolver>> wgs_solvers)
    : LinearSystemSolver(IterativeMethod::CLASSIC_RICHARDSON, nullptr),
      lbs_problem_(lbs_problem),
      wgs_solvers_(std::move(wgs_solvers)),
      max_iterations_(100),
      tolerance_(1.0e-6),
      verbose_(true)
  {
  }

  ~AGSLinearSolver() override = default;

  void Solve() override;

  bool IsVerbose() const { return verbose_; }

  void SetVerbosity(bool verbose) { verbose_ = verbose; }

  double GetTolerance() const { return tolerance_; }

  void SetTolerance(double tolerance) { tolerance_ = tolerance; }

  unsigned int GetMaxIterations() const { return max_iterations_; }

  void SetMaxIterations(unsigned int max_iterations) { max_iterations_ = max_iterations; }

  const IterationSummary& GetLastSolveSummary() const { return last_solve_; }

  /**
   * Sets whether the problem has an across-groupset source that lags the flux by one iteration,
   * such as CSDA positron annihilation. Such a solve never stops after one pass, and it iterates
   * and reports its convergence even with one groupset.
   */
  void SetHasLaggedSource(bool has_lagged_source) { has_lagged_source_ = has_lagged_source; }

  /// True when Solve reports its own convergence: with several groupsets or a lagged source.
  bool ReportsConvergence() const { return wgs_solvers_.size() > 1 or has_lagged_source_; }

private:
  LBSProblem& lbs_problem_; // NOLINT(clang-diagnostic-unused-private-field)
  std::vector<std::shared_ptr<LinearSolver>> wgs_solvers_;
  unsigned int max_iterations_;
  double tolerance_;
  bool verbose_;
  bool has_lagged_source_ = false;
  IterationSummary last_solve_;
  /// Why the last solve could not stop after one pass over the groupsets (empty when it could). A
  /// solve logs its reason only when it differs from this one.
  std::string logged_inexact_reason_;
};

} // namespace opensn
