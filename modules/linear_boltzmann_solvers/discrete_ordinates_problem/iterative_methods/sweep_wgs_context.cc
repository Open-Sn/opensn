// SPDX-FileCopyrightText: 2024 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/iterative_methods/sweep_wgs_context.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/discrete_ordinates_problem.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/preconditioning/lbs_shell_operations.h"
#include "modules/linear_boltzmann_solvers/lbs_problem/vecops/lbs_vecops.h"
#include "framework/math/petsc_utils/petsc_utils.h"
#include "framework/logging/log.h"
#include "framework/runtime.h"
#include "framework/utils/timer.h"
#include "framework/utils/caliper_scopes.h"
#include "caliper/cali.h"
#include <petscksp.h>

namespace opensn
{

using PCShellPtr = PetscErrorCode (*)(PC, Vec, Vec);
using namespace std::chrono;

namespace
{

inline SchedulingAlgorithm
GetSchedulingAlgorithm(const std::string& sweep_type, bool use_gpu, bool fused_aao)
{
  if (sweep_type == "AAH")
  {
    if (use_gpu)
      return fused_aao ? SchedulingAlgorithm::ALL_AT_ONCE_FUSED : SchedulingAlgorithm::ALL_AT_ONCE;
    else
      return SchedulingAlgorithm::DEPTH_OF_GRAPH;
  }
  else if (sweep_type == "CBC")
  {
    if (use_gpu)
      return SchedulingAlgorithm::ASYNC_FIFO;
    else
      return SchedulingAlgorithm::FIRST_IN_FIRST_OUT;
  }
  else
    throw std::runtime_error("Unsupported sweep scheduling algorithm: " + sweep_type + "\n");
}

} // namespace

SweepWGSContext::SweepWGSContext(DiscreteOrdinatesProblem& do_problem,
                                 LBSGroupset& groupset,
                                 const SetSourceFunction& set_source_function,
                                 SourceFlags lhs_scope,
                                 SourceFlags rhs_scope,
                                 bool log_info,
                                 std::shared_ptr<SweepChunk> swp_chnk)
  : WGSContext(do_problem, groupset, set_source_function, lhs_scope, rhs_scope, log_info),
    sweep_chunk(std::move(swp_chnk)),
    sweep_scheduler(GetSchedulingAlgorithm(
                      do_problem.GetSweepType(), do_problem.UseGPUs(), do_problem.UseFusedAAO()),
                    *groupset.angle_agg,
                    *sweep_chunk,
                    do_problem.GetOptions().deterministic_sweeps)
{
}

void
SweepWGSContext::RebuildAngularFluxFromConvergedPhi(bool include_rhs_time_term,
                                                    bool zero_incoming_delayed_psi)
{
  CALI_CXX_MARK_SCOPE("AngularFluxReconstruction");

  auto scope = GetLHSSourceScope() | GetRHSSourceScope();
  if (zero_incoming_delayed_psi)
    scope |= ZERO_INCOMING_DELAYED_PSI;
  {
    CALI_CXX_MARK_SCOPE("Source");
    set_source_function(groupset,
                        do_problem.GetQMomentsLocal().Blocks(),
                        do_problem.GetPhiOldLocal().ConstBlocks(),
                        scope);
  }

  sweep_chunk->IncludeRHSTimeTerm(include_rhs_time_term);
  ApplyInverseTransportOperator(scope);
  LBSVecOps::GSScopedCopyPrimarySTLvectors(
    do_problem, groupset, PhiSTLOption::PHI_NEW, PhiSTLOption::PHI_OLD);
}

void
SweepWGSContext::SetPreconditioner(KSP& solver)
{

  auto& ksp = solver;

  PC pc = nullptr;
  OpenSnPETScCall(KSPGetPC(ksp, &pc));

  if (groupset.apply_wgdsa or groupset.apply_tgdsa)
  {
    OpenSnPETScCall(PCSetType(pc, PCSHELL));
    OpenSnPETScCall(PCShellSetApply(pc, (PCShellPtr)WGDSA_TGDSA_PreConditionerMult));
    OpenSnPETScCall(PCShellSetContext(pc, &(*this)));
  }

  // Flexible GMRES admits a preconditioner that changes between applications, such as DSA with an
  // inexact diffusion solve, but only as a right preconditioner. Its convergence test then sees the
  // unpreconditioned residual, so it is scaled by the right-hand-side norm.
  if (groupset.iterative_method == LinearSystemSolver::IterativeMethod::PETSC_FGMRES)
  {
    OpenSnPETScCall(KSPSetPCSide(ksp, PC_RIGHT));
    residual_scale_type = ResidualScaleType::RHS_NORM;
  }
  else
    OpenSnPETScCall(KSPSetPCSide(ksp, PC_LEFT));
  OpenSnPETScCall(KSPSetUp(ksp));
}

std::pair<int64_t, int64_t>
SweepWGSContext::GetSystemSize()
{

  const size_t local_node_count = do_problem.GetLocalNodeCount();
  const auto global_node_count = do_problem.GetGlobalNodeCount();
  const auto num_moments = do_problem.GetNumMoments();

  const auto groupset_numgrps = groupset.GetNumGroups();
  const auto num_delayed_psi_info = groupset.angle_agg->GetNumDelayedAngularDOFs();
  const size_t local_size =
    local_node_count * num_moments * groupset_numgrps + num_delayed_psi_info.first;
  const auto global_size =
    global_node_count * num_moments * groupset_numgrps + num_delayed_psi_info.second;

  return {static_cast<int64_t>(local_size), static_cast<int64_t>(global_size)};
}

void
SweepWGSContext::PreSolveCallback()
{
}

void
SweepWGSContext::ApplyInverseTransportOperator(SourceFlags scope)
{
  CaliperRegionScope cali_sweep_region("Sweep", CaliperSweepScopeDepth());

  ++counter_applications_of_inv_op;

  // Sweep
  const bool use_bndry_source_flag =
    (scope & APPLY_FIXED_SOURCES) and (not do_problem.GetOptions().use_src_moments);
  const bool zero_incoming_delayed_psi = (scope & ZERO_INCOMING_DELAYED_PSI);
  do_problem.ZeroOutflowBalanceVars(groupset);
  sweep_scheduler.PrepareForSweep(use_bndry_source_flag, zero_incoming_delayed_psi);

  high_resolution_clock::time_point sweep_start = high_resolution_clock::now();
  sweep_scheduler.Sweep();
  high_resolution_clock::time_point sweep_end = high_resolution_clock::now();

  auto sweep_time =
    static_cast<double>(duration_cast<nanoseconds>(sweep_end - sweep_start).count()) / 1.0e+9;
  sweep_stats_.total_sweep_time += sweep_time;
  ++sweep_stats_.num_sweeps;
}

bool
SweepWGSContext::RebuildsFluxAfterSolve() const
{
  // Krylov methods need the final sweep to recover the actual solution. CSDA problems also need it
  // with classic Richardson to refresh angular, energy-slope, and outflow data from the final
  // scalar iterate.
  return (groupset.iterative_method == LinearSystemSolver::IterativeMethod::CLASSIC_RICHARDSON and
          do_problem.GetOptions().csda_enabled) or
         groupset.iterative_method == LinearSystemSolver::IterativeMethod::PETSC_GMRES or
         groupset.iterative_method == LinearSystemSolver::IterativeMethod::PETSC_FGMRES or
         groupset.iterative_method == LinearSystemSolver::IterativeMethod::PETSC_BICGSTAB or
         (groupset.iterative_method == LinearSystemSolver::IterativeMethod::PETSC_RICHARDSON and
          groupset.max_iterations > 1);
}

void
SweepWGSContext::PostSolveCallback()
{
  // Perform final sweep with converged phi and delayed psi dofs. Its sources go to scratch, so the
  // solve leaves q unchanged.
  if (RebuildsFluxAfterSolve())
  {
    const auto q_override = RedirectSourceMoments(false);
    RebuildAngularFluxFromConvergedPhi(sweep_chunk->IsTimeDependent());
  }

  // The positron outflow through the cutoff of this groupset is now consistent with its scalar
  // flux. It sources the annihilation photons of the next across-groupset iteration.
  do_problem.UpdateCSDAAnnihilationSource(groupset);
}

} // namespace opensn
