// SPDX-FileCopyrightText: 2024 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/iterative_methods/power_iteration_keigen.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/discrete_ordinates_problem.h"
#include "modules/linear_boltzmann_solvers/lbs_problem/lbs_problem.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/iterative_methods/ags_linear_solver.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/iterative_methods/wgs_context.h"
#include "modules/linear_boltzmann_solvers/lbs_problem/iterative_methods/iteration_logging.h"
#include "modules/linear_boltzmann_solvers/lbs_problem/compute/lbs_compute.h"
#include "framework/runtime.h"
#include "framework/logging/log.h"
#include "framework/utils/caliper_scopes.h"
#include "framework/utils/error.h"
#include "caliper/cali.h"
#include <cmath>
#include <string>
#include <utility>

namespace opensn
{

void
PowerIterationKEigen(LBSProblem& lbs_problem,
                     double tolerance,
                     unsigned int max_iterations,
                     double& k_eff)
{
  PowerIterationKEigen(lbs_problem, tolerance, max_iterations, 1.0, k_eff);
}

void
PowerIterationKEigen(LBSProblem& lbs_problem,
                     double tolerance,
                     unsigned int max_iterations,
                     double initial_k_eff,
                     double& k_eff)
{
  OpenSnInvalidArgumentIf(not std::isfinite(initial_k_eff) or initial_k_eff <= 0.0,
                          "PowerIterationKEigen: initial_k_eff = " + std::to_string(initial_k_eff) +
                            " is not finite and positive.");
  CaliperPhaseScope cali_solve_phase("Solve", CaliperSolvePhaseDepth());
  CaliperRegionScope cali_pi("PI", CaliperPIScopeDepth());

  auto* do_problem = dynamic_cast<DiscreteOrdinatesProblem*>(&lbs_problem);
  if (not do_problem)
    throw std::logic_error("Power iteration requires a DiscreteOrdinatesProblem.");

  k_eff = initial_k_eff;
  if (max_iterations == 0)
    return;

  // Fission is the power-iteration source, not part of the WGS operator. Restored on return.
  const auto scopes =
    WGSContext::OverrideSourceScopes(*do_problem,
                                     [](SourceFlags& lhs_scope, SourceFlags& rhs_scope)
                                     {
                                       lhs_scope = APPLY_WGS_SCATTER_SOURCES;
                                       rhs_scope = APPLY_AGS_SCATTER_SOURCES | APPLY_FIXED_SOURCES;
                                     });

  const auto& phi_old_local = lbs_problem.GetPhiOldLocal();
  const auto& phi_new_local = lbs_problem.GetPhiNewLocal();
  auto ags_solver = do_problem->GetAGSSolver();
  const auto& groupsets = lbs_problem.GetGroupsets();

  double k_eff_prev = k_eff;
  double k_eff_change = 1.0;
  double F_prev = ComputeFissionProduction(lbs_problem, phi_old_local.ConstBlocks());
  OpenSnLogicalErrorIf(
    not std::isfinite(F_prev) or F_prev <= 0.0,
    "PowerIterationKEigen requires positive, finite initial fission production.");

  // Start power iterations
  const bool print_ags_iters =
    lbs_problem.GetOptions().verbose_inner_iterations and groupsets.size() > 1;
  const ScopedRestore restore_verbosity([ags_solver, verbose = ags_solver->IsVerbose()]
                                        { ags_solver->SetVerbosity(verbose); });
  ags_solver->SetVerbosity(print_ags_iters);
  unsigned int nit = 0;
  bool converged = false;
  CALI_CXX_MARK_LOOP_BEGIN(pi_iteration, "PIIteration");
  while (nit < max_iterations)
  {
    CALI_CXX_MARK_LOOP_ITERATION(pi_iteration, nit);

    {
      const auto fission_source =
        do_problem->BeginPIFissionSource(std::as_const(phi_old_local).Data(), 1.0 / k_eff);
      ags_solver->Solve();
    }

    // Recompute k-eigenvalue
    double F_new = ComputeFissionProduction(lbs_problem, phi_new_local.ConstBlocks());
    // A subsequent solver can continue from any completed step, including an iteration limit.
    const double next_k = F_new / F_prev * k_eff;
    lbs_problem.SetKEigenvalue(next_k);
    k_eff = next_k;
    double reactivity = (k_eff - 1.0) / k_eff;

    // Check convergence, bookkeeping
    k_eff_change = fabs(k_eff - k_eff_prev) / k_eff;
    k_eff_prev = k_eff;
    F_prev = F_new;
    nit += 1;

    if (k_eff_change < std::max(tolerance, 1.0e-12))
      converged = true;

    // Print iteration summary
    if (lbs_problem.GetOptions().verbose_outer_iterations)
    {
      std::vector<IterationSummary> wgs_summaries;
      wgs_summaries.reserve(do_problem->GetNumWGSSolvers());
      for (size_t gsid = 0; gsid < do_problem->GetNumWGSSolvers(); ++gsid)
      {
        auto wgs_context =
          std::dynamic_pointer_cast<WGSContext>(do_problem->GetWGSSolver(gsid)->GetContext());
        if (wgs_context and HasIterationStatus(wgs_context->last_solve))
          wgs_summaries.emplace_back(wgs_context->last_solve);
      }

      const auto ags_summary = ags_solver->GetLastSolveSummary();
      const auto outer_status = IterationStatusFromSolve(converged, nit >= max_iterations);
      log.Log() << no_wrap
                << FormatKEigenOuterIteration("PI",
                                              nit,
                                              k_eff,
                                              k_eff_change,
                                              reactivity * 1.0e5,
                                              ags_summary,
                                              wgs_summaries,
                                              outer_status);
    }

    if (converged)
      break;
  } // for k iterations
  CALI_CXX_MARK_LOOP_END(pi_iteration);

  // Print summary
  size_t total_sweeps = 0;
  for (const auto& groupset : groupsets)
  {
    auto wgs_solver = do_problem->GetWGSSolver(groupset.id);
    auto wgs_context = std::dynamic_pointer_cast<WGSContext>(wgs_solver->GetContext());
    if (wgs_context)
      total_sweeps += wgs_context->counter_applications_of_inv_op;
  }

  log.Log() << no_wrap
            << FormatKEigenFinalSummary("PI",
                                        k_eff,
                                        k_eff_change,
                                        total_sweeps,
                                        "sweeps",
                                        IterationStatusFromSolve(converged, true));
}

} // namespace opensn
