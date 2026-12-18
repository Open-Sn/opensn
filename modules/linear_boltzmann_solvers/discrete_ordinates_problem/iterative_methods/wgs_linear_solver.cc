// SPDX-FileCopyrightText: 2024 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/iterative_methods/wgs_linear_solver.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/iterative_methods/wgs_convergence_test.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/iterative_methods/device_krylov.h"
#include "modules/linear_boltzmann_solvers/lbs_problem/vecops/lbs_vecops.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/discrete_ordinates_problem.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/iterative_methods/sweep_wgs_context.h"
#include "framework/math/petsc_utils/petsc_utils.h"
#include "framework/logging/log.h"
#include "framework/utils/caliper_scopes.h"
#include "framework/utils/collective_error.h"
#include "framework/utils/error.h"
#include "framework/runtime.h"
#include <petscksp.h>
#include "caliper/cali.h"
#include <algorithm>
#include <cmath>
#include <memory>
#include <optional>
#include <span>
#include <string>
#include <utility>
#include <vector>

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
  OpenSnPETScCall(VecDestroy(&rhs_sources_));
}

void
WGSLinearSolver::ReleaseWorkspace()
{
  OpenSnPETScCall(VecDestroy(&rhs_preconditioned_work_));
  OpenSnPETScCall(VecDestroy(&rhs_sources_));
  rhs_sources_current_ = false;
  auto gs_context_ptr = std::dynamic_pointer_cast<WGSContext>(context_ptr_);
  gs_context_ptr->ReleaseSourceScratch();
  gs_context_ptr->device_krylov = false;
  gs_context_ptr->delayed_staging = std::vector<double>();
  gs_context_ptr->krylov_in = std::vector<double>();
  gs_context_ptr->krylov_out = std::vector<double>();
  PETScLinearSolver::ReleaseWorkspace();
  aliases_flux_ = false;
  device_krylov_ = false;
}

void
WGSLinearSolver::Solve()
{
  CaliperPhaseScope cali_solve_phase("Solve", CaliperSolvePhaseDepth());
  CaliperRegionScope cali_wgs("WGS", CaliperWGSScopeDepth());
  CaliperRegionScope cali_method(WGSMethodName(method_), CaliperWGSMethodScopeDepth());
  // Vectors that view phi_old and phi_new are stale once either is reallocated.
  if (aliases_flux_)
  {
    const auto& do_problem = std::dynamic_pointer_cast<WGSContext>(context_ptr_)->do_problem;
    if (do_problem.GetPhiOldLocal().GetGeneration() != phi_old_generation_ or
        do_problem.GetPhiNewLocal().GetGeneration() != phi_new_generation_)
      ReleaseWorkspace();
  }
  try
  {
    PETScLinearSolver::Solve();
  }
  catch (...)
  {
    // A failed solve may already have written to the owned flux through x_.
    if (aliases_flux_)
    {
      auto& context = *std::static_pointer_cast<WGSContext>(context_ptr_);
      auto& problem = context.do_problem;
      problem.GetPhiOldLocal().OwnedBlock(problem.GetFluxBlock(context.groupset));
    }
    throw;
  }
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

  // The solution and right-hand-side vectors are the groupset's flux block followed by its local
  // delayed angular unknowns. Without delayed unknowns, x_ and b_ view the groupset's owned blocks
  // of phi_old and phi_new. The last block can also hold the delayed unknowns in the tail after it,
  // which the problem reserves when it builds the solvers. The owned phi_new block is free while
  // the right-hand side is needed: the Krylov operator redirects phi_new to its output, and
  // phi_new is next written after the solve.
  // All ranks must take the same PETSc branch, even ranks with no local work.
  auto gs_context_ptr = std::dynamic_pointer_cast<WGSContext>(context_ptr_);
  auto& groupset = gs_context_ptr->groupset;
  auto& do_problem = gs_context_ptr->do_problem;
  auto& phi_old = do_problem.GetPhiOldLocal();
  auto& phi_new = do_problem.GetPhiNewLocal();
  const auto num_delayed_psi = groupset.angle_agg ? groupset.angle_agg->GetNumDelayedAngularDOFs()
                                                  : std::pair<std::size_t, std::size_t>{0, 0};
  device_krylov_ = UseDeviceKrylovVectors(do_problem.UseGPUs());
  const auto groupset_name = "WGSLinearSolver: groups [" + std::to_string(groupset.first_group) +
                             "-" + std::to_string(groupset.last_group) + "]";
  bool aliases_flux = false;
  std::span<double> x_storage;
  std::span<double> b_storage;
  RunWithCollectiveErrors(
    [&]()
    {
      const auto& layout = do_problem.GetFluxMomentLayout();
      OpenSnLogicalErrorIf(
        groupset.first_group > groupset.last_group or
          groupset.last_group >= do_problem.GetNumGroups() or
          groupset.GetNumGroups() != groupset.last_group - groupset.first_group + 1 or
          std::cmp_not_equal(layout.GetGroupBlock(groupset.first_group), groupset.id) or
          std::cmp_not_equal(layout.GetGroupBlock(groupset.last_group), groupset.id),
        groupset_name + " of groupset " + std::to_string(groupset.id) + " with " +
          std::to_string(groupset.GetNumGroups()) + " groups on rank " +
          std::to_string(opensn::mpi_comm.rank()) + " do not match flux block " +
          std::to_string(groupset.id) + ".");
      const auto block = do_problem.GetFluxBlock(groupset);
      aliases_flux =
        not device_krylov_ and (num_delayed_psi.second == 0 or block + 1 == phi_old.GetNumBlocks());
      if (not aliases_flux)
        return;
      const auto tail_size = num_delayed_psi.first;
      // The solver must not reallocate the flux storage, which others may be viewing.
      OpenSnLogicalErrorIf(tail_size > phi_old.GetTailCapacity() or
                             tail_size > phi_new.GetTailCapacity(),
                           groupset_name + " on rank " + std::to_string(opensn::mpi_comm.rank()) +
                             " require " + std::to_string(tail_size) +
                             " entries for delayed angular unknowns in each flux vector. " +
                             "phi_old has " + std::to_string(phi_old.GetTailCapacity()) +
                             " and phi_new has " + std::to_string(phi_new.GetTailCapacity()) + ".");
      x_storage = phi_old.OwnedBlockWithTail(block, tail_size);
      b_storage = phi_new.OwnedBlockWithTail(block, tail_size);
      OpenSnLogicalErrorIf(std::cmp_not_equal(x_storage.size(), num_local_dofs_),
                           groupset_name + " have " + std::to_string(x_storage.size()) +
                             " flux and delayed unknowns on rank " +
                             std::to_string(opensn::mpi_comm.rank()) + ", but the system has " +
                             std::to_string(num_local_dofs_) + ".");
    });
  aliases_flux_ = aliases_flux;
  if (aliases_flux_)
  {
    OpenSnPETScCall(VecCreateMPIWithArray(
      opensn::mpi_comm, 1, num_local_dofs_, num_global_dofs_, x_storage.data(), &x_));
    OpenSnPETScCall(VecCreateMPIWithArray(
      opensn::mpi_comm, 1, num_local_dofs_, num_global_dofs_, b_storage.data(), &b_));
    OpenSnPETScCall(VecSetOption(x_, VEC_IGNORE_NEGATIVE_INDICES, PETSC_TRUE));
    OpenSnPETScCall(VecSetOption(b_, VEC_IGNORE_NEGATIVE_INDICES, PETSC_TRUE));
    phi_old_generation_ = phi_old.GetGeneration();
    phi_new_generation_ = phi_new.GetGeneration();
  }
  else if (device_krylov_)
  {
    // The vectors live in device memory. Their flux parts are copied directly from and to the
    // groupset's blocks of phi_old and phi_new, and their delayed angular unknowns pass through a
    // host buffer of the context.
    // VecDuplicate would allocate a host array as well with some PETSc versions.
    x_ = CreateDeviceVector(num_local_dofs_, num_global_dofs_);
    OpenSnPETScCall(VecSet(x_, 0.0));
    b_ = CreateDeviceVector(num_local_dofs_, num_global_dofs_);
    rhs_preconditioned_work_ = CreateDeviceVector(num_local_dofs_, num_global_dofs_);
    if (UseDeviceSourceMoments(do_problem.UseGPUs()))
      rhs_sources_ = CreateDeviceVector(
        static_cast<PetscInt>(phi_old.GetBlockSize(do_problem.GetFluxBlock(groupset))),
        PETSC_DETERMINE);
    gs_context_ptr->device_krylov = true;
    int host_tail = 0;
    if (num_delayed_psi.second != 0)
    {
      const int reflecting =
        std::ranges::any_of(groupset.angle_agg->GetSimBoundaries(),
                            [&](const auto& entry)
                            { return entry.second->CountDelayedAngularDOFsNew(groupset.id) != 0; });
      mpi_comm.all_reduce(reflecting, host_tail, mpi::op::max<int>());
    }
    gs_context_ptr->device_delayed_flux = host_tail == 0;
    gs_context_ptr->delayed_staging.assign(num_delayed_psi.first, 0.0);
  }
  else
  {
    x_ = CreateVector(num_local_dofs_, num_global_dofs_);
    OpenSnPETScCall(VecSet(x_, 0.0));
    OpenSnPETScCall(VecDuplicate(x_, &b_));
  }

  if (not device_krylov_)
  {
    // The work vector is used only after the sources of the right-hand side are built, so it can
    // use the source scratch. Request its full size first, so that later redirects keep its
    // address.
    const auto work_storage =
      gs_context_ptr->GetSourceScratch(static_cast<std::size_t>(num_local_dofs_));
    OpenSnPETScCall(VecCreateMPIWithArray(opensn::mpi_comm,
                                          1,
                                          num_local_dofs_,
                                          num_global_dofs_,
                                          work_storage.data(),
                                          &rhs_preconditioned_work_));
    OpenSnPETScCall(
      VecSetOption(rhs_preconditioned_work_, VEC_IGNORE_NEGATIVE_INDICES, PETSC_TRUE));
  }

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
  if (device_krylov_)
    SetDeviceVectorType(A_);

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
  gs_context_ptr->initial_residual = -1.0;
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

  if (device_krylov_)
  {
    auto& delayed = gs_context_ptr->delayed_staging;
    if (groupset.angle_agg)
    {
      int64_t index = -1;
      groupset.angle_agg->AppendOldDelayedAngularDOFsToArray(index, delayed.data());
    }
    const auto& phi_old = std::as_const(do_problem.GetPhiOldLocal());
    CopyHostToVec(phi_old.Block(do_problem.GetFluxBlock(groupset)), delayed, x_);
  }
  else if (aliases_flux_)
  {
    // The flux part of x_ is phi_old; append the delayed unknowns. Getting and restoring the array
    // also tells PETSc that x_ may have changed, since phi_old is written outside PETSc, so that
    // VecNorm does not return a norm it cached before.
    ScopedVecArray<false> x_checkout(x_);
    if (groupset.angle_agg)
    {
      const auto block_size =
        do_problem.GetPhiOldLocal().GetBlockSize(do_problem.GetFluxBlock(groupset));
      auto index = static_cast<int64_t>(block_size) - 1;
      groupset.angle_agg->AppendOldDelayedAngularDOFsToArray(index, x_checkout.Get());
    }
    x_checkout.Restore();
  }
  else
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
  rhs_sources_current_ = false;
  CALI_CXX_MARK_SCOPE("SetRHS");

  auto gs_context_ptr = std::dynamic_pointer_cast<WGSContext>(context_ptr_);
  auto& groupset = gs_context_ptr->groupset;
  auto& do_problem = gs_context_ptr->do_problem;

  // If we have a single richardson iteration then the user probably wants only a single sweep.
  // Therefore, we are going to combine the scattering source (normally included in the
  // lhs_src_scope) into the sweep for the RHS, sweep into the solution, and just suppress the
  // kspsolve part.
  const bool single_richardson =
    groupset.iterative_method == LinearSystemSolver::IterativeMethod::PETSC_RICHARDSON and
    tolerance_options.maximum_iterations == 1;
  const auto scope = single_richardson
                       ? gs_context_ptr->GetRHSSourceScope() | gs_context_ptr->GetLHSSourceScope()
                       : gs_context_ptr->GetRHSSourceScope() | ZERO_INCOMING_DELAYED_PSI;
  Vec rhs = single_richardson ? x_ : b_;
  // A single Richardson iteration sweeps the initial iterate in place, so it is kept to measure the
  // change of the sweep, which is the residual of the initial iterate. It needs its own storage:
  // the work vector views the source scratch, which the sources overwrite. A device x_ is copied,
  // because a host checkout would allocate a host copy that PETSc keeps.
  std::vector<double> initial_iterate;
  if (single_richardson)
  {
    PetscInt local_size = 0;
    OpenSnPETScCall(VecGetLocalSize(x_, &local_size));
    initial_iterate.resize(static_cast<std::size_t>(local_size));
    if (device_krylov_)
      CopyVecToHost(x_, initial_iterate);
    else
    {
      ScopedVecArray<true> x_checkout(x_);
      std::copy_n(x_checkout.Get(), initial_iterate.size(), initial_iterate.begin());
      x_checkout.Restore();
    }
  }

  auto& phi_new = do_problem.GetPhiNewLocal();
  const auto block = do_problem.GetFluxBlock(groupset);
  const auto block_size = phi_new.GetBlockSize(block);
  {
    // Sources go to scratch, so q is left unchanged, and the sweep writes the flux part of the
    // right-hand side directly.
    const auto* sweep_ctx = dynamic_cast<const SweepWGSContext*>(gs_context_ptr.get());
    const auto q_override = gs_context_ptr->RedirectSourceMoments(false);
    if (device_krylov_)
    {
      {
        CALI_CXX_MARK_SCOPE("Source");
        gs_context_ptr->set_source_function(groupset,
                                            do_problem.GetQMomentsLocal().Blocks(),
                                            do_problem.GetPhiOldLocal().ConstBlocks(),
                                            scope | gs_context_ptr->DeviceSourceFlags());
      }

      // The built-in operator redirects q to scratch and changes only this groupset's flux.
      // Keep sources independent of that flux when no moment callback can change the inputs.
      if (rhs_sources_ and not single_richardson and sweep_ctx and
          sweep_ctx->RebuildsFluxAfterSolve() and
          sweep_ctx->sweep_chunk->moment_callbacks.empty() and
          not(scope & APPLY_WGS_SCATTER_SOURCES) and not(scope & APPLY_WGS_FISSION_SOURCES) and
          not gs_context_ptr->DeviceSourceFlags().Empty() and
          do_problem.IsSourceBlockOnDevice(block))
      {
        ScopedDeviceVecArray<false> rhs_sources(rhs_sources_);
        CopyDeviceToDeviceArray(
          rhs_sources.Get(), do_problem.GetSourceBlockDevicePtr(block), block_size);
        rhs_sources.Restore();
        rhs_sources_current_ = true;
      }
    }

    // Enable RHS time (tau*psi^n)
    const auto rhs_time_term =
      not single_richardson and sweep_ctx and sweep_ctx->sweep_chunk->IsTimeDependent()
        ? std::optional<bool>{true}
        : std::nullopt;

    if (device_krylov_ and rhs_time_term)
      sweep_ctx->sweep_chunk->IncludeRHSTimeTerm(*rhs_time_term);
    if (device_krylov_ and gs_context_ptr->KeepsSweepFluxOnDevice())
    {
      gs_context_ptr->SweepToDeviceVec(scope, rhs);
    }
    else if (device_krylov_)
    {
      // The sweep writes the flux part of the right-hand side into the owned phi_new block, which
      // is free until the solution is copied into it after the solve.
      gs_context_ptr->ApplyInverseTransportOperator(scope);
      auto& delayed = gs_context_ptr->delayed_staging;
      if (groupset.angle_agg)
      {
        int64_t index = -1;
        groupset.angle_agg->AppendNewDelayedAngularDOFsToArray(index, delayed.data());
      }
      CopyHostToVec(std::as_const(phi_new).Block(block), delayed, rhs);
    }
    else
    {
      // Apply transport operator. The guard restores the array if the sweep or the append throws;
      // it outlives the override, which is released first.
      ScopedVecArray<false> rhs_checkout(rhs);
      PetscScalar* rhs_array = rhs_checkout.Get();
      {
        const GroupsetBlockedVector::ScopedBlockOverride phi_new_override(
          phi_new, block, std::span<double>(rhs_array, block_size));
        gs_context_ptr->AssembleAndSweep(scope, false, rhs_time_term);
      }

      if (groupset.angle_agg)
      {
        auto index = static_cast<int64_t>(block_size) - 1;
        groupset.angle_agg->AppendNewDelayedAngularDOFsToArray(index, rhs_array);
      }
      rhs_checkout.Restore();
    }
  }

  // Compute RHS norm
  OpenSnPETScCall(VecNorm(rhs, NORM_2, &gs_context_ptr->rhs_norm));
  if (not single_richardson)
  {
    // With a zero initial guess the residual is the right-hand side. PETSc solves a zero
    // right-hand side without calling the convergence test, so this value then stands.
    PetscBool nonzero_guess = PETSC_FALSE;
    OpenSnPETScCall(KSPGetInitialGuessNonzero(ksp_, &nonzero_guess));
    if (not nonzero_guess)
      gs_context_ptr->initial_residual = gs_context_ptr->rhs_norm > 0.0 ? 1.0 : 0.0;
  }
  else
  {
    double local_sum = 0.0;
    const auto add_change = [&](const double* x)
    {
      for (std::size_t i = 0; i < initial_iterate.size(); ++i)
        local_sum += (x[i] - initial_iterate[i]) * (x[i] - initial_iterate[i]);
    };
    if (device_krylov_)
    {
      std::vector<double> final_iterate(initial_iterate.size());
      CopyVecToHost(x_, final_iterate);
      add_change(final_iterate.data());
    }
    else
    {
      ScopedVecArray<true> x_checkout(x_);
      add_change(x_checkout.Get());
      x_checkout.Restore();
    }
    double global_sum = 0.0;
    mpi_comm.all_reduce(local_sum, global_sum, mpi::op::sum<double>());
    const double change_norm = std::sqrt(global_sum);
    gs_context_ptr->initial_residual = gs_context_ptr->rhs_norm > 0.0
                                         ? change_norm / gs_context_ptr->rhs_norm
                                         : (change_norm > 0.0 ? 1.0 : 0.0);
  }

  // Compute precondition RHS norm
  PC pc = nullptr;
  OpenSnPETScCall(KSPGetPC(ksp_, &pc));
  PCType pc_type = nullptr;
  OpenSnPETScCall(PCGetType(pc, &pc_type));
  PetscBool identity = PETSC_FALSE;
  OpenSnPETScCall(PetscStrcmp(pc_type, PCNONE, &identity));
  if (identity)
    gs_context_ptr->rhs_preconditioned_norm = gs_context_ptr->rhs_norm;
  else
  {
    OpenSnPETScCall(PCApply(pc, rhs, rhs_preconditioned_work_));
    OpenSnPETScCall(
      VecNorm(rhs_preconditioned_work_, NORM_2, &gs_context_ptr->rhs_preconditioned_norm));
  }

  if (single_richardson)
    SetKSPSolveSuppressionFlag(true);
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
    // PETSc ends a solve whose initial residual is exactly zero before it calls the convergence
    // test, so the test did not record that residual.
    if (gs_context_ptr->initial_residual < 0.0 and its == 0 and reason == KSP_CONVERGED_ATOL)
      gs_context_ptr->initial_residual = 0.0;
    if (report_nonfatal and (gs_context_ptr->last_solve.status == IterationStatus::FAILED or
                             gs_context_ptr->last_solve.status == IterationStatus::LIMIT))
    {
      log.Log() << no_wrap
                << FormatIterationSummary("WGS groups [" + std::to_string(groupset.first_group) +
                                            "-" + std::to_string(groupset.last_group) + "]",
                                          gs_context_ptr->last_solve);
    }
  }

  // Copy x to the local solution. The flux part of x is the groupset's block in order. A view of
  // phi_old already holds it, and a context that rebuilds phi_new after the solve overwrites it.
  // When b_ views phi_new, this copy overwrites the right-hand side, which is no longer needed.
  const auto block = do_problem.GetFluxBlock(groupset);
  const auto block_size = do_problem.GetPhiOldLocal().GetBlockSize(block);
  if (device_krylov_)
  {
    const auto phi_old_block = do_problem.GetPhiOldLocal().Block(block);
    auto& delayed = gs_context_ptr->delayed_staging;
    CopyVecToHost(x_, phi_old_block, delayed);
    if (not gs_context_ptr->RebuildsFluxAfterSolve())
      std::copy_n(
        phi_old_block.begin(), block_size, do_problem.GetPhiNewLocal().Block(block).begin());
    if (groupset.angle_agg)
    {
      int64_t index = -1;
      groupset.angle_agg->SetNewDelayedAngularDOFsFromArray(index, delayed.data());
      index = -1;
      groupset.angle_agg->SetOldDelayedAngularDOFsFromArray(index, delayed.data());
    }
  }
  else
  {
    ScopedVecArray<true> x_checkout(x_);
    const PetscScalar* x = x_checkout.Get();
    if (aliases_flux_)
      do_problem.GetPhiOldLocal().OwnedBlock(block);
    else
      std::copy_n(x, block_size, do_problem.GetPhiOldLocal().Block(block).begin());
    if (not gs_context_ptr->RebuildsFluxAfterSolve())
      std::copy_n(x, block_size, do_problem.GetPhiNewLocal().Block(block).begin());
    if (groupset.angle_agg)
    {
      auto index = static_cast<int64_t>(block_size) - 1;
      groupset.angle_agg->SetNewDelayedAngularDOFsFromArray(index, x);
      index = static_cast<int64_t>(block_size) - 1;
      groupset.angle_agg->SetOldDelayedAngularDOFsFromArray(index, x);
    }
    x_checkout.Restore();
  }

  // Context specific callback. With device vectors, a rebuild may start from the kept
  // right-hand-side sources and read the converged flux from x_.
  // All ranks must use the same assembly path even if only one rank lacks saved sources.
  int reuse = 0;
  if (device_krylov_ and gs_context_ptr->RebuildsFluxAfterSolve())
  {
    const int valid =
      std::exchange(rhs_sources_current_, false) and
      DiscreteOrdinatesProblem::IsBuiltinSource(gs_context_ptr->set_source_function);
    mpi_comm.all_reduce(valid, reuse, mpi::op::min<int>());
  }
  if (reuse)
  {
    ScopedDeviceVecArray<true> rhs_sources(rhs_sources_);
    ScopedDeviceVecArray<true> x(x_);
    SynchronizeDeviceKrylov();
    gs_context_ptr->device_rebuild_inputs =
      WGSContext::DeviceRebuildInputs{rhs_sources.Get(), x.Get()};
    try
    {
      gs_context_ptr->PostSolveCallback();
    }
    catch (...)
    {
      DrainDeviceSource();
      gs_context_ptr->device_rebuild_inputs.reset();
      throw;
    }
    gs_context_ptr->device_rebuild_inputs.reset();
    x.Restore();
    rhs_sources.Restore();
  }
  else
    gs_context_ptr->PostSolveCallback();
}

} // namespace opensn
