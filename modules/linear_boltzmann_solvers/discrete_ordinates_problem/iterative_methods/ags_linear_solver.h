// SPDX-FileCopyrightText: 2024 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#pragma once

#include "modules/linear_boltzmann_solvers/lbs_problem/lbs_problem.h"
#include "modules/linear_boltzmann_solvers/lbs_problem/iterative_methods/iteration_logging.h"
#include "framework/math/linear_solver/linear_system_solver.h"
#include "framework/utils/timer.h"
#include <stdexcept>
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
      convergence_check_(AGSConvergenceCheck::RESIDUAL),
      groupset_order_(AGSGroupsetOrder::ASCENDING),
      verbose_(true)
  {
  }

  ~AGSLinearSolver() override = default;

  /// Raised collectively when a within-group solve returns non-finite flux moments.
  struct NonFiniteFlux : std::runtime_error
  {
    using std::runtime_error::runtime_error;
  };

  void Solve() override;

  bool IsVerbose() const { return verbose_; }

  void SetVerbosity(bool verbose) { verbose_ = verbose; }

  double GetTolerance() const { return tolerance_; }

  void SetTolerance(double tolerance) { tolerance_ = tolerance; }

  unsigned int GetMaxIterations() const { return max_iterations_; }

  void SetMaxIterations(unsigned int max_iterations) { max_iterations_ = max_iterations; }

  AGSConvergenceCheck GetConvergenceCheck() const { return convergence_check_; }

  void SetConvergenceCheck(AGSConvergenceCheck check) { convergence_check_ = check; }

  AGSGroupsetOrder GetGroupsetOrder() const { return groupset_order_; }

  void SetGroupsetOrder(AGSGroupsetOrder order) { groupset_order_ = order; }

  /// Whether Solve solves the last groupset first.
  bool SolvesInDescendingOrder() const;

  const IterationSummary& GetLastSolveSummary() const { return last_solve_; }

  /**
   * True when Solve iterates and reports its own convergence: with several groupsets, or with a
   * lagged across-groupset source (LBSProblem::HasLaggedAGSSource()) even with one groupset.
   */
  bool ReportsConvergence() const
  {
    return wgs_solvers_.size() > 1 or lbs_problem_.HasLaggedAGSSource();
  }

private:
  LBSProblem& lbs_problem_; // NOLINT(clang-diagnostic-unused-private-field)
  std::vector<std::shared_ptr<LinearSolver>> wgs_solvers_;
  unsigned int max_iterations_;
  double tolerance_;
  AGSConvergenceCheck convergence_check_;
  AGSGroupsetOrder groupset_order_;
  bool verbose_;
  IterationSummary last_solve_;
  /// Why the last solve could not stop after one pass over the groupsets (empty when it could). A
  /// solve logs its reason only when it differs from this one.
  std::string logged_inexact_reason_;
};

} // namespace opensn
