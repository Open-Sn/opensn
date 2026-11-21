// SPDX-FileCopyrightText: 2024 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/iterative_methods/wgs_linear_solver.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/iterative_methods/wgs_convergence_test.h"
#include "modules/linear_boltzmann_solvers/lbs_problem/vecops/lbs_vecops.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/discrete_ordinates_problem.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/iterative_methods/sweep_wgs_context.h"
#include "framework/math/petsc_utils/petsc_utils.h"
#include "framework/logging/log.h"
#include "framework/utils/caliper_scopes.h"
#include "framework/utils/timer.h"
#include "framework/runtime.h"
#include <petscksp.h>
#include "caliper/cali.h"
#include <memory>

namespace opensn
{

namespace
{

const char*
WGSMethodName(LinearSystemSolver::IterativeMethod method)
{
  switch (method)
  {
    case LinearSystemSolver::IterativeMethod::PETSC_RICHARDSON:
      return "Richardson";
    case LinearSystemSolver::IterativeMethod::PETSC_GMRES:
      return "GMRES";
    case LinearSystemSolver::IterativeMethod::PETSC_FGMRES:
      return "FGMRES";
    case LinearSystemSolver::IterativeMethod::PETSC_BICGSTAB:
      return "BiCGSTAB";
    default:
      return "WGSIteration";
  }
}

} // namespace

WGSLinearSolver::WGSLinearSolver(const std::shared_ptr<WGSContext>& gs_context_ptr)
  : PETScLinearSolver(gs_context_ptr->groupset.iterative_method, gs_context_ptr),
    rhs_preconditioned_work_(nullptr)
{
  auto& groupset = gs_context_ptr->groupset;
  auto& solver_tol_options = this->GetToleranceOptions();
  solver_tol_options.residual_absolute = groupset.residual_tolerance;
  solver_tol_options.maximum_iterations = static_cast<PetscInt>(groupset.max_iterations);
  solver_tol_options.gmres_restart_interval = static_cast<PetscInt>(groupset.gmres_restart_intvl);
}

WGSLinearSolver::~WGSLinearSolver()
{
  OpenSnPETScCall(VecDestroy(&rhs_preconditioned_work_));
}

void
WGSLinearSolver::ReleaseWorkspace()
{
  OpenSnPETScCall(VecDestroy(&rhs_preconditioned_work_));
  saved_q_moments_local_ = std::vector<double>();
  PETScLinearSolver::ReleaseWorkspace();
}

void
WGSLinearSolver::Solve()
{
  CaliperPhaseScope cali_solve_phase("Solve", CaliperSolvePhaseDepth());
  CaliperRegionScope cali_wgs("WGS", CaliperWGSScopeDepth());
  CaliperRegionScope cali_method(WGSMethodName(method_), CaliperWGSMethodScopeDepth());
  PETScLinearSolver::Solve();
}

void
WGSLinearSolver::PreSetupCallback()
{
  auto gs_context_ptr = std::dynamic_pointer_cast<WGSContext>(context_ptr_);
  gs_context_ptr->PreSetupCallback();
}

void
WGSLinearSolver::SetConvergenceTest()
{
  OpenSnPETScCall(KSPSetConvergenceTest(ksp_, &GSConvergenceTest, nullptr, nullptr));
}

void
WGSLinearSolver::SetSystemSize()
{
  auto gs_context_ptr = std::dynamic_pointer_cast<WGSContext>(context_ptr_);
  const auto sizes = gs_context_ptr->GetSystemSize();
  num_local_dofs_ = sizes.first;
  num_global_dofs_ = sizes.second;
}

void
WGSLinearSolver::SetSystem()
{
  if (IsSystemSet())
    return;

  x_ = CreateVector(num_local_dofs_, num_global_dofs_);

  OpenSnPETScCall(VecSet(x_, 0.0));
  OpenSnPETScCall(VecDuplicate(x_, &b_));
  OpenSnPETScCall(VecDuplicate(x_, &rhs_preconditioned_work_));

  // Create the matrix-shell
  OpenSnPETScCall(MatCreateShell(opensn::mpi_comm,
                                 num_local_dofs_,
                                 num_local_dofs_,
                                 num_global_dofs_,
                                 num_global_dofs_,
                                 &(*context_ptr_),
                                 &A_));

  // Set the action-operator
  // NOLINTNEXTLINE(cppcoreguidelines-pro-type-cstyle-cast,modernize-redundant-void-arg)
  OpenSnPETScCall(MatShellSetOperation(A_, MATOP_MULT, (void (*)(void))LinearSolverMatrixAction));

  // Set solver operators
  OpenSnPETScCall(KSPSetOperators(ksp_, A_, A_));
  OpenSnPETScCall(KSPSetUp(ksp_));
}

void
WGSLinearSolver::SetPreconditioner()
{
  if (IsSystemSet())
    return;
  auto gs_context_ptr = std::dynamic_pointer_cast<WGSContext>(context_ptr_);
  gs_context_ptr->SetPreconditioner(ksp_);
}

void
WGSLinearSolver::PostSetupCallback()
{
  auto gs_context_ptr = std::dynamic_pointer_cast<WGSContext>(context_ptr_);
  gs_context_ptr->PostSetupCallback();
}

void
WGSLinearSolver::PreSolveCallback()
{
  auto gs_context_ptr = std::dynamic_pointer_cast<WGSContext>(context_ptr_);
  gs_context_ptr->last_solve = {};
  gs_context_ptr->PreSolveCallback();
}

void
WGSLinearSolver::SetInitialGuess()
{
  // The current flux of the groupset is the initial guess unless it is zero, in which case PETSc
  // can skip the operator application that a nonzero guess needs. The flux has the scale of the
  // source, so any nonzero norm is meaningful: a solution whose norm happens to be small is still
  // the best guess, and discarding it restarts the solve from zero.

  auto gs_context_ptr = std::dynamic_pointer_cast<WGSContext>(context_ptr_);
  auto& groupset = gs_context_ptr->groupset;
  auto& do_problem = gs_context_ptr->do_problem;

  LBSVecOps::SetGSPETScVecFromPrimarySTLvector(do_problem, groupset, x_, PhiSTLOption::PHI_OLD);

  double init_guess_norm = 0.0;
  OpenSnPETScCall(VecNorm(x_, NORM_2, &init_guess_norm));
  OpenSnPETScCall(KSPSetInitialGuessNonzero(ksp_, PETSC_FALSE));

  if (init_guess_norm > 0.0)
    OpenSnPETScCall(KSPSetInitialGuessNonzero(ksp_, PETSC_TRUE));
}

void
WGSLinearSolver::SetRHS()
{
  CALI_CXX_MARK_SCOPE("SetRHS");

  auto gs_context_ptr = std::dynamic_pointer_cast<WGSContext>(context_ptr_);
  auto& groupset = gs_context_ptr->groupset;
  auto& do_problem = gs_context_ptr->do_problem;

  // The solve changes only the groupset part of the source moments, which it restores at the end.
  LBSVecOps::GetGSScopedValues(
    do_problem, groupset, do_problem.GetQMomentsLocal(), saved_q_moments_local_);

  const bool single_richardson =
    groupset.iterative_method == LinearSystemSolver::IterativeMethod::PETSC_RICHARDSON and
    tolerance_options.maximum_iterations == 1;

  if (not single_richardson)
  {
    const auto scope = gs_context_ptr->GetRHSSourceScope() | ZERO_INCOMING_DELAYED_PSI;
    {
      CALI_CXX_MARK_SCOPE("Source");
      gs_context_ptr->set_source_function(groupset,
                                          do_problem.GetQMomentsLocal().Blocks(),
                                          do_problem.GetPhiOldLocal().ConstBlocks(),
                                          scope);
    }

    // Enable RHS time (tau*psi^n)
    auto sweep_ctx = std::dynamic_pointer_cast<SweepWGSContext>(gs_context_ptr);
    if (sweep_ctx && sweep_ctx->sweep_chunk->IsTimeDependent())
      sweep_ctx->sweep_chunk->IncludeRHSTimeTerm(true);

    // Apply transport operator
    gs_context_ptr->ApplyInverseTransportOperator(scope);

    // Assemble PETSc vector
    LBSVecOps::SetGSPETScVecFromPrimarySTLvector(do_problem, groupset, b_, PhiSTLOption::PHI_NEW);

    // Compute RHS norm
    OpenSnPETScCall(VecNorm(b_, NORM_2, &gs_context_ptr->rhs_norm));

    // Compute precondition RHS norm
    PC pc = nullptr;
    OpenSnPETScCall(KSPGetPC(ksp_, &pc));
    OpenSnPETScCall(PCApply(pc, b_, rhs_preconditioned_work_));
    OpenSnPETScCall(
      VecNorm(rhs_preconditioned_work_, NORM_2, &gs_context_ptr->rhs_preconditioned_norm));
  }
  // If we have a single richardson iteration then the user probably wants
  // only a single sweep. Therefore, we are going to combine the scattering
  // source (normally included in the lhs_src_scope) into the sweep for the
  // RHS, and just suppress the kspsolve part.
  else
  {
    const auto scope = gs_context_ptr->GetRHSSourceScope() | gs_context_ptr->GetLHSSourceScope();
    {
      CALI_CXX_MARK_SCOPE("Source");
      gs_context_ptr->set_source_function(groupset,
                                          do_problem.GetQMomentsLocal().Blocks(),
                                          do_problem.GetPhiOldLocal().ConstBlocks(),
                                          scope);
    }

    // Apply transport operator
    gs_context_ptr->ApplyInverseTransportOperator(scope);

    // Assemble PETSc vector
    LBSVecOps::SetGSPETScVecFromPrimarySTLvector(do_problem, groupset, x_, PhiSTLOption::PHI_NEW);

    // Compute RHS norm
    OpenSnPETScCall(VecNorm(x_, NORM_2, &gs_context_ptr->rhs_norm));

    // Compute precondition RHS norm
    PC pc = nullptr;
    OpenSnPETScCall(KSPGetPC(ksp_, &pc));
    OpenSnPETScCall(PCApply(pc, x_, rhs_preconditioned_work_));
    OpenSnPETScCall(
      VecNorm(rhs_preconditioned_work_, NORM_2, &gs_context_ptr->rhs_preconditioned_norm));

    SetKSPSolveSuppressionFlag(true);
  }
}

void
WGSLinearSolver::PostSolveCallback()
{
  auto gs_context_ptr = std::dynamic_pointer_cast<WGSContext>(context_ptr_);
  auto& groupset = gs_context_ptr->groupset;
  auto& do_problem = gs_context_ptr->do_problem;
  const bool report_nonfatal = do_problem.GetOptions().verbose_inner_iterations;

  // Get convergence reason
  if (not GetKSPSolveSuppressionFlag())
  {
    KSPConvergedReason reason = KSP_CONVERGED_ITERATING;
    OpenSnPETScCall(KSPGetConvergedReason(ksp_, &reason));
    PetscInt its = 0;
    OpenSnPETScCall(KSPGetIterationNumber(ksp_, &its));
    gs_context_ptr->last_solve.num_iterations = static_cast<unsigned int>(its);
    gs_context_ptr->last_solve.status = KSPReasonToIterationStatus(reason);
    gs_context_ptr->last_solve.detail = GetPETScConvergedReasonstring(reason);
    if (report_nonfatal and (gs_context_ptr->last_solve.status == IterationStatus::FAILED or
                             gs_context_ptr->last_solve.status == IterationStatus::LIMIT))
    {
      log.Log() << no_wrap << program_timer.GetTimeString() << " "
                << FormatIterationSummary("WGS groups [" + std::to_string(groupset.first_group) +
                                            "-" + std::to_string(groupset.last_group) + "]",
                                          gs_context_ptr->last_solve);
    }
  }

  // Copy x to local solution
  LBSVecOps::SetPrimarySTLvectorFromGSPETScVec(do_problem, groupset, x_, PhiSTLOption::PHI_NEW);
  LBSVecOps::SetPrimarySTLvectorFromGSPETScVec(do_problem, groupset, x_, PhiSTLOption::PHI_OLD);

  // Restore the source moments for the final sweep of the context, which adds its sources to them,
  // and again after it, so the solve leaves them as it found them.
  LBSVecOps::SetGSScopedValues(
    do_problem, groupset, saved_q_moments_local_, do_problem.GetQMomentsLocal());
  gs_context_ptr->PostSolveCallback();
  LBSVecOps::SetGSScopedValues(
    do_problem, groupset, saved_q_moments_local_, do_problem.GetQMomentsLocal());
}

} // namespace opensn
