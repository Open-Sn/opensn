// SPDX-FileCopyrightText: 2024 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/iterative_methods/nonlinear_keigen_ags_solver.h"
#include "modules/linear_boltzmann_solvers/lbs_problem/iterative_methods/iteration_logging.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/iterative_methods/snes_k_monitor.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/iterative_methods/nonlinear_keigen_ags_residual_func.h"
#include "modules/linear_boltzmann_solvers/lbs_problem/vecops/lbs_vecops.h"
#include "modules/linear_boltzmann_solvers/lbs_problem/compute/lbs_compute.h"
#include "framework/math/petsc_utils/petsc_utils.h"
#include "framework/runtime.h"
#include "framework/logging/log.h"
#include "framework/utils/caliper_scopes.h"
#include "framework/utils/error.h"
#include "caliper/cali.h"
#include <petscsnes.h>
#include <cmath>

namespace opensn
{

namespace
{

std::shared_ptr<NLKEigenAGSContext>
GetNLKAGSContextPtr(const std::shared_ptr<NonLinearSolverContext>& context,
                    const std::string& operation)
{
  auto nlk_ags_context = std::dynamic_pointer_cast<NLKEigenAGSContext>(context);
  if (not nlk_ags_context)
    throw std::runtime_error("Cannot " + operation +
                             ": the nonlinear k-eigenvalue AGS solver does not have a "
                             "k-eigenvalue AGS context.");
  return nlk_ags_context;
}

} // namespace

void
NLKEigenvalueAGSSolver::Solve()
{
  CaliperRegionScope cali_nl_method(options_.nl_method.c_str(), CaliperNLKEMethodScopeDepth());
  PETScNonLinearSolver::Solve();
}

void
NLKEigenvalueAGSSolver::PreSetupCallback()
{
  auto nl_context_ptr =
    GetNLKAGSContextPtr(context_ptr_, "set up the nonlinear k-eigenvalue solve");

  auto& lbs_problem = nl_context_ptr->lbs_problem;
  nl_context_ptr->groupset_ids.clear();
  for (const auto& groupset : lbs_problem->GetGroupsets())
  {
    // NonLinearKEigenSolver::CheckRequirements rejects this before the solve.
    OpenSnLogicalErrorIf((groupset.apply_wgdsa or groupset.apply_tgdsa) and
                           lbs_problem->GetNumGroupsets() > 1,
                         "A multi-groupset nonlinear k-eigenvalue solve does not support DSA "
                         "preconditioning.");
    nl_context_ptr->groupset_ids.push_back(groupset.id);
  }
}

void
NLKEigenvalueAGSSolver::SetMonitor()
{
  auto nl_context_ptr = GetNLKAGSContextPtr(context_ptr_, "set the nonlinear k-eigenvalue monitor");

  auto& lbs_problem = nl_context_ptr->lbs_problem;
  if (lbs_problem->GetOptions().verbose_outer_iterations)
    OpenSnPETScCall(SNESMonitorSet(
      nl_solver_, &KEigenSNESMonitor, &nl_context_ptr->kresid_func_context, nullptr));

  if (lbs_problem->GetOptions().verbose_inner_iterations)
  {
    KSP ksp = nullptr;
    OpenSnPETScCall(SNESGetKSP(nl_solver_, &ksp));
    OpenSnPETScCall(
      KSPMonitorSet(ksp, &KEigenKSPMonitor, &nl_context_ptr->kresid_func_context, nullptr));
  }
}

void
NLKEigenvalueAGSSolver::SetSystemSize()
{
  auto nl_context_ptr = GetNLKAGSContextPtr(context_ptr_, "size the nonlinear k-eigenvalue system");

  auto& lbs_problem = nl_context_ptr->lbs_problem;
  std::tie(num_local_dofs_, num_global_dofs_) = lbs_problem->GetNumPhiIterativeUnknowns();
}

void
NLKEigenvalueAGSSolver::SetSystem()
{
  // Create the vectors
  x_ = CreateVector(num_local_dofs_, num_global_dofs_);
  OpenSnPETScCall(VecDuplicate(x_, &r_));
}

void
NLKEigenvalueAGSSolver::SetFunction()
{
  auto nl_context_ptr =
    GetNLKAGSContextPtr(context_ptr_, "set the nonlinear k-eigenvalue residual");

  OpenSnPETScCall(SNESSetFunction(
    nl_solver_, r_, NLKEigenResidualFunction, &nl_context_ptr->kresid_func_context));
}

void
NLKEigenvalueAGSSolver::SetJacobian()
{
  OpenSnPETScCall(MatCreateSNESMF(nl_solver_, &J_));
  OpenSnPETScCall(SNESSetJacobian(nl_solver_, J_, J_, MatMFFDComputeJacobian, nullptr));
}

void
NLKEigenvalueAGSSolver::SetInitialGuess()
{
  auto nl_context_ptr =
    GetNLKAGSContextPtr(context_ptr_, "set the nonlinear k-eigenvalue initial guess");

  auto& lbs_problem = nl_context_ptr->lbs_problem;
  const auto& groupset_ids = nl_context_ptr->groupset_ids;

  LBSVecOps::SetMultiGSPETScVecFromPrimarySTLvector(
    *lbs_problem, groupset_ids, x_, PhiSTLOption::PHI_OLD);
}

void
NLKEigenvalueAGSSolver::PostSolveCallback()
{
  auto nl_context_ptr =
    GetNLKAGSContextPtr(context_ptr_, "finish the nonlinear k-eigenvalue solve");

  auto& lbs_problem = nl_context_ptr->lbs_problem;
  const auto& groupset_ids = nl_context_ptr->groupset_ids;

  // Unpack solution
  LBSVecOps::SetPrimarySTLvectorFromMultiGSPETScVec(
    *lbs_problem, groupset_ids, x_, PhiSTLOption::PHI_NEW);
  LBSVecOps::SetPrimarySTLvectorFromMultiGSPETScVec(
    *lbs_problem, groupset_ids, x_, PhiSTLOption::PHI_OLD);

  // Compute final k_eff
  double k_eff =
    ComputeFissionProduction(*lbs_problem, lbs_problem->GetPhiNewLocal().ConstBlocks());
  OpenSnLogicalErrorIf(k_eff <= 0.0 or not std::isfinite(k_eff),
                       "NLKE produced a non-positive or non-finite final k-effective.");
  nl_context_ptr->kresid_func_context.k_eff = k_eff;

  PetscInt number_of_func_evals = 0;
  OpenSnPETScCall(SNESGetNumberFunctionEvals(nl_solver_, &number_of_func_evals));
  SNESConvergedReason reason = SNES_CONVERGED_ITERATING;
  OpenSnPETScCall(SNESGetConvergedReason(nl_solver_, &reason));
  const auto status = SNESReasonToPETScSolverStatus(reason);

  // Print summary. The status is that of SNES. The owning solver checks the solution afterwards
  // and reports its own status.
  std::stringstream summary;
  summary << FormatKEigenFinalSummary("NLKE",
                                      k_eff,
                                      -1.0,
                                      static_cast<std::size_t>(number_of_func_evals),
                                      "func evals",
                                      PETScSolverStatusToIterationStatus(status),
                                      "snes_status");
  if (log.GetVerbosity() >= 2)
    summary << ", detail = " << GetPETScConvergedReasonstring(reason);
  log.Log() << no_wrap << summary.str();
}

} // namespace opensn
