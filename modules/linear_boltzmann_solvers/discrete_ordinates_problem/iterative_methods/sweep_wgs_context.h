// SPDX-FileCopyrightText: 2024 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#pragma once

#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep/scheduler/sweep_scheduler.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/discrete_ordinates_problem.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/iterative_methods/wgs_context.h"
#include "modules/linear_boltzmann_solvers/lbs_problem/groupset/lbs_groupset.h"
#include <chrono>

namespace opensn
{

struct SweepWGSContext : public WGSContext
{
  struct SweepStats
  {
    double total_sweep_time = 0.0;
    size_t num_sweeps = 0;
    /// Final sweeps that used the saved right-hand-side sources.
    size_t num_rhs_reuses = 0;
  };

  SweepWGSContext(DiscreteOrdinatesProblem& do_problem,
                  LBSGroupset& groupset,
                  const SetSourceFunction& set_source_function,
                  SourceFlags lhs_scope,
                  SourceFlags rhs_scope,
                  bool log_info,
                  std::shared_ptr<SweepChunk> swp_chnk);

  void SetPreconditioner(KSP& solver) override;

  std::pair<int64_t, int64_t> GetSystemSize() override;

  void PreSolveCallback() override;

  void ApplyInverseTransportOperator(SourceFlags scope) override;
  /**
   * Assemble the requested groupset source and apply the inverse transport operator.
   * All ranks in the problem communicator must call this function.
   *
   * \param scope Source terms to assemble.
   * \param require_host_moments Whether to make the resulting source moments current on the host.
   * \param rhs_time_term Optional setting for including the time-discretization term on the
   * right-hand side.
   * \param zero_base Whether to start with a zero source base.
   * \param fission_scale Optional multiplier for fission production.
   */
  void AssembleAndSweep(SourceFlags scope,
                        bool require_host_moments = false,
                        std::optional<bool> rhs_time_term = std::nullopt,
                        bool zero_base = false,
                        std::optional<double> fission_scale = std::nullopt) override;

  /**
   * True for the methods whose PostSolveCallback sweeps with the converged phi to recover the
   * angular flux, which also recomputes phi_new.
   */
  bool RebuildsFluxAfterSolve() const override;

  void PostSolveCallback() override;
  void RebuildAngularFluxFromConvergedPhi(bool include_rhs_time_term,
                                          bool zero_incoming_delayed_psi = false);

  /**
   * Sweeps once with the converged flux moments of a time step and overwrites the stored angular
   * flux psi^n of the groupset with psi^{n+1}. The flux moments become those of the sweep. Its
   * sources go to scratch, so the source moments are left unchanged. The sweeps of the step read
   * psi^n, so this must be the last sweep of the step.
   */
  void AdvanceAngularFlux();

  /**
   * Makes PostSolveCallback skip the final sweep of a Krylov solve, and RebuildsFluxAfterSolve()
   * return false so that the solver copies its solution to phi_new. A time step sets it while it
   * solves because AdvanceAngularFlux() does that sweep once, after the groupsets have converged.
   */
  void DeferFinalSweep(bool defer) { defer_final_sweep_ = defer; }
  SweepStats GetAccumulatedSweepStats() const { return sweep_stats_; }
  void ResetAccumulatedSweepStats() { sweep_stats_ = {}; }

  std::shared_ptr<SweepChunk> sweep_chunk;
  SweepScheduler sweep_scheduler;
  SweepStats sweep_stats_;

private:
  /// Settings for assembling the source of a sweep. See AssembleAndSweep.
  struct SourceAssembly
  {
    /// Whether to make the resulting source moments current on the host.
    bool require_host_moments;
    /// Whether to start with a zero source base.
    bool zero_base;
    /// Optional multiplier for fission production.
    std::optional<double> fission_scale;
  };

  /// Source terms and settings of one sweep.
  struct SweepRequest
  {
    /// Source terms of the sweep.
    SourceFlags scope;
    /// Source assembly before the sweep, or empty to use the current source moments.
    std::optional<SourceAssembly> assembly;
    /// Whether to include the right-hand-side time term, or empty to keep the chunk's setting.
    std::optional<bool> rhs_time_term;
  };

  /**
   * Prepare a sweep and run it. Collective.
   * \param request Source terms and settings of the sweep.
   */
  void RunSweep(const SweepRequest& request);

  /**
   * Assemble the source and zero the sweep destinations, which is the rank-local part of RunSweep.
   *
   * \param request Source terms and settings of the sweep.
   * \return Time spent preparing the device, zero without GPUs.
   */
  std::chrono::high_resolution_clock::duration PrepareSweep(const SweepRequest& request);

  /**
   * Zero rank-local sweep destinations before the communicating sweep.
   * \param scope Source terms of the sweep.
   */
  void PrepareScheduler(SourceFlags scope);

  /**
   * Run the sweep that PrepareSweep prepared, which is the communicating part of RunSweep.
   * \param upload_time Device preparation time to add to the sweep statistics.
   */
  void RunPreparedSweep(std::chrono::high_resolution_clock::duration upload_time);

  bool defer_final_sweep_ = false;
};

} // namespace opensn
