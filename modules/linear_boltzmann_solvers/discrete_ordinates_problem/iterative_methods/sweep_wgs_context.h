// SPDX-FileCopyrightText: 2024 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#pragma once

#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep/scheduler/sweep_scheduler.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/discrete_ordinates_problem.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/iterative_methods/wgs_context.h"
#include "modules/linear_boltzmann_solvers/lbs_problem/groupset/lbs_groupset.h"

namespace opensn
{

struct SweepWGSContext : public WGSContext
{
  struct SweepStats
  {
    double total_sweep_time = 0.0;
    size_t num_sweeps = 0;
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
  /**
   * Sets the sources of a sweep that rebuilds the angular flux from the converged flux moments and
   * returns their scope. Rank-local.
   */
  SourceFlags SetRebuildSources(bool zero_incoming_delayed_psi);

  /// The rank-local part of ApplyInverseTransportOperator: zeroes the outflow tallies and the sweep
  /// destinations.
  void PrepareSweep(SourceFlags scope);

  /// The communicating part of ApplyInverseTransportOperator: the sweep that PrepareSweep prepared.
  void RunPreparedSweep();

  bool defer_final_sweep_ = false;
};

} // namespace opensn
