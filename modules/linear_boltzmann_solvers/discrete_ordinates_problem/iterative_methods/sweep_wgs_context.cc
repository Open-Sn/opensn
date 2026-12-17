// SPDX-FileCopyrightText: 2024 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/iterative_methods/sweep_wgs_context.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/discrete_ordinates_problem.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/preconditioning/lbs_shell_operations.h"
#include "modules/linear_boltzmann_solvers/lbs_problem/vecops/lbs_vecops.h"
#include "framework/math/petsc_utils/petsc_utils.h"
#include "framework/logging/log.h"
#include "framework/runtime.h"
#include "framework/utils/error.h"
#include "framework/utils/timer.h"
#include "framework/utils/collective_error.h"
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
  AssembleAndSweep(scope, true, include_rhs_time_term);
  LBSVecOps::GSScopedCopyPrimarySTLvectors(
    do_problem, groupset, PhiSTLOption::PHI_NEW, PhiSTLOption::PHI_OLD);
}

void
SweepWGSContext::AdvanceAngularFlux()
{
  OpenSnLogicalErrorIf(not sweep_chunk->IsTimeDependent(),
                       "AdvanceAngularFlux requires a time-dependent sweep chunk.");
  CALI_CXX_MARK_SCOPE("AngularFluxReconstruction");

  sweep_chunk->AdvanceAngularFlux(true);
  try
  {
    std::optional<GroupsetBlockedVector::ScopedBlockOverride> q_override;
    const auto scope = GetLHSSourceScope() | GetRHSSourceScope();
    if (do_problem.UseGPUs())
    {
      RunWithCollectiveErrors([&] { RedirectSourceMoments(false, q_override); });
      AssembleAndSweep(scope, false, true);
    }
    else
    {
      // Agree on host preparation before a rank can enter the communicating sweep.
      RunWithCollectiveErrors(
        [&]
        {
          do_problem.CheckSweepRuntime();
          RedirectSourceMoments(false, q_override);
          do_problem.AssembleSourceForSweep(
            groupset, scope, set_source_function, false, false, {}, false);
          sweep_chunk->IncludeRHSTimeTerm(true);
          PrepareScheduler(scope);
        });
      RunPreparedSweep(high_resolution_clock::duration::zero());
    }
    LBSVecOps::GSScopedCopyPrimarySTLvectors(
      do_problem, groupset, PhiSTLOption::PHI_NEW, PhiSTLOption::PHI_OLD);
  }
  catch (...)
  {
    sweep_chunk->AdvanceAngularFlux(false);
    throw;
  }
  sweep_chunk->AdvanceAngularFlux(false);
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
  RunSweep({scope, std::nullopt, std::nullopt});
}

void
SweepWGSContext::AssembleAndSweep(SourceFlags scope,
                                  bool require_host_moments,
                                  std::optional<bool> rhs_time_term,
                                  bool zero_base,
                                  std::optional<double> fission_scale)
{
  RunSweep({scope, SourceAssembly{require_host_moments, zero_base, fission_scale}, rhs_time_term});
}

void
SweepWGSContext::RunSweep(const SweepRequest& request)
{
  do_problem.CheckSweepRuntime();
  const bool use_gpus = do_problem.UseGPUs();
  const auto PrepareSweepScheduler = [&]()
  {
    if (request.rhs_time_term)
      sweep_chunk->IncludeRHSTimeTerm(*request.rhs_time_term);
    PrepareScheduler(request.scope);
  };

  auto upload_time = high_resolution_clock::duration::zero();
  const auto PrepareDevice = [&](bool on_device)
  {
    PrepareSweepScheduler();
    const auto start = high_resolution_clock::now();
    const auto slice = do_problem.PrepareDeviceSweep(groupset, on_device);
    sweep_chunk->PrepareDeviceSweep();
    upload_time = high_resolution_clock::now() - start;
    return slice;
  };

  if (request.assembly)
  {
    const auto& assembly = *request.assembly;
    do_problem.AssembleSourceForSweep(groupset,
                                      request.scope,
                                      set_source_function,
                                      not sweep_chunk->moment_callbacks.empty(),
                                      assembly.require_host_moments,
                                      std::cref(PrepareDevice),
                                      assembly.zero_base,
                                      assembly.fission_scale);
  }
  else if (use_gpus)
    RunWithCollectiveErrors(
      [&]()
      {
        do_problem.ValidateDeviceSweepGroupset(groupset);
        PrepareDevice(false);
      });

  if (not use_gpus)
    PrepareSweepScheduler();
  RunPreparedSweep(upload_time);
}

void
SweepWGSContext::PrepareScheduler(SourceFlags scope)
{
  const bool use_boundary_source =
    (scope & APPLY_FIXED_SOURCES) and (not do_problem.GetOptions().use_src_moments);
  if (not do_problem.UseGPUs())
    do_problem.ZeroOutflowBalanceVars(groupset);
  sweep_scheduler.PrepareForSweep(
    use_boundary_source,
    scope & ZERO_INCOMING_DELAYED_PSI,
    not do_problem.IsSweepFluxOnDevice(do_problem.GetFluxBlock(groupset)));
}

void
SweepWGSContext::RunPreparedSweep(high_resolution_clock::duration upload_time)
{
  CaliperRegionScope cali_sweep_region("Sweep", CaliperSweepScopeDepth());
  ++counter_applications_of_inv_op;
  high_resolution_clock::time_point sweep_start = high_resolution_clock::now();
  sweep_scheduler.Sweep();
  high_resolution_clock::time_point sweep_end = high_resolution_clock::now();

  auto sweep_time =
    static_cast<double>(duration_cast<nanoseconds>(sweep_end - sweep_start + upload_time).count()) /
    1.0e+9;
  sweep_stats_.total_sweep_time += sweep_time;
  ++sweep_stats_.num_sweeps;
}

bool
SweepWGSContext::RebuildsFluxAfterSolve() const
{
  // Krylov methods need the final sweep to recover the actual solution. CSDA problems also need it
  // with classic Richardson to refresh angular, energy-slope, and outflow data from the final
  // scalar iterate. A time step defers it to AdvanceAngularFlux, so the solver keeps its solution
  // in phi_new until then.
  if (defer_final_sweep_)
    return false;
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
  // solve leaves q unchanged. During a time step, AdvanceAngularFlux does this sweep instead.
  if (RebuildsFluxAfterSolve())
  {
    CALI_CXX_MARK_SCOPE("AngularFluxReconstruction");
    const auto q_override = RedirectSourceMoments(false);
    const auto scope = GetLHSSourceScope() | GetRHSSourceScope();
    if (device_rebuild_inputs and not DeviceSourceFlags().Empty() and
        do_problem.SupportsDeviceSourceMoments(GetLHSSourceScope()))
    {
      {
        CALI_CXX_MARK_SCOPE("Source");
        const bool built =
          do_problem.BuildSourceMomentsOnDevice(groupset,
                                                do_problem.GetPhiOldLocal().ConstBlocks(),
                                                GetLHSSourceScope(),
                                                device_rebuild_inputs->flux,
                                                {},
                                                device_rebuild_inputs->rhs_sources);
        OpenSnLogicalErrorIf(not built,
                             "SweepWGSContext: the GPU did not build the rebuild sources.");
      }
      sweep_chunk->IncludeRHSTimeTerm(sweep_chunk->IsTimeDependent());
      ApplyInverseTransportOperator(scope);
      ++sweep_stats_.num_rhs_reuses;
    }
    else
      AssembleAndSweep(scope, false, sweep_chunk->IsTimeDependent());
    LBSVecOps::GSScopedCopyPrimarySTLvectors(
      do_problem, groupset, PhiSTLOption::PHI_NEW, PhiSTLOption::PHI_OLD);
  }

  // The positron outflow through the cutoff of this groupset is now consistent with its scalar
  // flux. It sources the annihilation photons of the photon groupset solves that follow.
  do_problem.UpdateCSDAAnnihilationSource(groupset);
}

} // namespace opensn
