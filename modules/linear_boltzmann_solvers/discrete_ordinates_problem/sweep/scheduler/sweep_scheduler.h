// SPDX-FileCopyrightText: 2024 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#pragma once

#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep/angle_aggregation/angle_aggregation.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep_chunks/sweep_chunk.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep/scheduler/spmd_threadpool.h"
#include <set>
#include <unordered_map>

namespace opensn
{

class SweepChunk;

enum class SchedulingAlgorithm
{
  FIRST_IN_FIRST_OUT = 1, ///< FIFO
  DEPTH_OF_GRAPH = 2,     ///< DOG
  ALL_AT_ONCE = 3,        ///< AAO
  ASYNC_FIFO = 4,         ///< ASYNC_FIFO
  ALL_AT_ONCE_FUSED = 5,  ///< AAO with several angle sets fused into each kernel launch.
  ASYNC_FIFO_LAGGED = 6   ///< Device CBC with a remote lagged exchange.
};

struct RuleValues
{
  std::shared_ptr<AngleSet> angle_set;
  int depth_of_graph;
  int sign_of_omegax;
  int sign_of_omegay;
  int sign_of_omegaz;
  int azimuthal_order;
  size_t set_index;

  explicit RuleValues(std::shared_ptr<AngleSet>& ref_as)
    : angle_set(ref_as),
      depth_of_graph(0),
      sign_of_omegax(1),
      sign_of_omegay(1),
      sign_of_omegaz(1),
      azimuthal_order(0),
      set_index(0)
  {
  }
};

class SweepScheduler
{
public:
  /**
   * Scheduler for one groupset's sweeps.
   *
   * \param scheduler_type Scheduling algorithm.
   * \param angle_agg Angle aggregation of the groupset.
   * \param sweep_chunk Sweep chunk that sweeps each angle set.
   * \param deterministic_sweeps Whether each sweep ends by rebuilding the scalar flux moments and
   *        outflows from the stored angular flux in a fixed order (the `deterministic_sweeps`
   *        option), so that they do not depend on the order in which angle sets ran.
   */
  SweepScheduler(SchedulingAlgorithm scheduler_type,
                 AngleAggregation& angle_agg,
                 SweepChunk& sweep_chunk,
                 bool deterministic_sweeps);

  /// Run a prepared sweep.
  void Sweep();

  void PrepareForSweep(bool use_boundary_source, bool zero_incoming_delayed_psi);

private:
  /// Applies a first-in-first-out sweep scheduling.
  void ScheduleAlgoFIFO(SweepChunk& sweep_chunk);

  /// Applies a first-in-first-out sweep scheduling on device.
  void ScheduleAlgoAsyncFIFO(SweepChunk& sweep_chunk);

  void ScheduleAlgoAsyncFIFOLagged(SweepChunk& sweep_chunk);

  /// Sizes the worker pool to the device CBC sweep chunk lanes and selects the lagged variant.
  void InitializeAlgoAsyncFIFO();

  template <bool lagged>
  void ScheduleAlgoAsyncFIFOImpl(SweepChunk& sweep_chunk);

  /// Initializes the depth-of-graph algorithm.
  void InitializeAlgoDOG();

  /// Executes the depth-of-graph algorithm.
  void ScheduleAlgoDOG(SweepChunk& sweep_chunk);

  /// Performs the all-at-once scheduling algorithm.
  void ScheduleAlgoAAO(SweepChunk& sweep_chunk);

  /// Perform the all-at-once scheduling algorithm with angle sets fused into kernel launches.
  void ScheduleAlgoAAOFused(SweepChunk& sweep_chunk);

private:
  SchedulingAlgorithm scheduler_type_;
  AngleAggregation& angle_agg_;
  SweepChunk& sweep_chunk_;
  /// Whether each sweep ends by rebuilding its destinations from the stored angular flux.
  const bool deterministic_sweeps_;
  /// Whether Sweep() completed once. The first sweep logs a device memory check.
  bool first_sweep_done_ = false;

  std::vector<RuleValues> rule_values_;

  /// Angle set dependencies (preceding sets) used by DOG scheduling.
  std::unordered_map<AngleSet*, std::set<AngleSet*>> preceding_angle_sets_;

  SPMD_ThreadPool pool_;
  std::vector<std::size_t> execution_order_;
};

} // namespace opensn
