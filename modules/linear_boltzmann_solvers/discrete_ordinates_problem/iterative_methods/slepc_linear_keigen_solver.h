// SPDX-FileCopyrightText: 2025 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#pragma once

#include "framework/math/linear_solver/slepc_linear_eigen_solver.h"
#include "framework/math/linear_solver/linear_solver_context.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/discrete_ordinates_problem.h"
#include "modules/linear_boltzmann_solvers/lbs_problem/iterative_methods/iteration_logging.h"
#include <memory>
#include <vector>

namespace opensn
{

/// Context of the SLEPc k-eigenvalue solve.
struct SLEPcLinearKEigenContext : public LinearEigenContext
{
  std::shared_ptr<DiscreteOrdinatesProblem> do_problem;
  double last_eps_residual = 1.0;
  double last_operator_residual = 1.0;
  IterationSummary last_eps_solve;
  IterationSummary last_ags_solve;
  std::vector<IterationSummary> last_wgs_solves;
  /// The most severe status of the inner transport solves of all operator applications of the
  /// current solve. A groupset solve without a convergence test counts as LIMIT.
  IterationStatus inner_status = IterationStatus::NONE;

  explicit SLEPcLinearKEigenContext(std::shared_ptr<DiscreteOrdinatesProblem> do_problem)
    : do_problem(std::move(do_problem))
  {
    eigenvalue = 1.0;
  }
};

/**
 * Finds the dominant eigenpair of the k-eigenvalue operator
 * A phi = (I - D L^-1 M S)^-1 D L^-1 F phi with a SLEPc EPS. Each application of A is a transport
 * solve of the problem's AGS solver with the fission source of phi. The EPS starts from the
 * problem's phi_old.
 */
class SLEPcLinearKEigenSolver : public SLEPcLinearEigenSolver
{
public:
  explicit SLEPcLinearKEigenSolver(std::shared_ptr<SLEPcLinearKEigenContext> context)
    : SLEPcLinearEigenSolver(IterativeMethod::KRYLOV_SCHUR, std::move(context))
  {
  }

  /**
   * Solves the eigenproblem. Leaves the eigenvector, scaled to positive fission production, in
   * phi_old and A phi_old / kr in phi_new, where kr is the EPS eigenvalue. Throws if no eigenpair
   * converged.
   */
  void Solve() override;

protected:
  void SetMonitor() override;
  void SetSystemSize() override;
  void SetSystem() override;
  void SetInitialGuess() override;
};

} // namespace opensn
