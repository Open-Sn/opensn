// SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#pragma once

#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep_chunks/sweep_chunk.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep_chunks/gpu_kernel/aahd_batch_slot.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep_chunks/gpu_kernel/aahd_row_launch.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep_chunks/gpu_kernel/row_tile_width.h"
#include "modules/linear_boltzmann_solvers/lbs_problem/groupset/lbs_groupset.h"
#include "framework/math/spatial_discretization/spatial_discretization.h"
#include "caribou/main.hpp"
#include <cstdint>
#include <array>
#include <atomic>
#include <cmath>
#include <map>
#include <vector>

namespace crb = caribou;

namespace opensn
{

class DiscreteOrdinatesProblem;
class AAHD_AngleSet;

/// Device AAH sweep chunk for a groupset.
class AAHDSweepChunk : public SweepChunk
{
public:
  /**
   * Device AAH chunk for a groupset of a problem.
   *
   * \param problem Problem that owns the groupset. It must outlive the chunk.
   * \param groupset Groupset to sweep.
   * \param time_dependent Whether to select the kernels for a step of the theta scheme.
   */
  AAHDSweepChunk(DiscreteOrdinatesProblem& problem,
                 LBSGroupset& groupset,
                 bool time_dependent = false);

  DiscreteOrdinatesProblem& GetProblem() { return problem_; }
  Mesh& GetGrid() { return *grid_; }
  const LBSGroupset& GetGroupset() const { return groupset_; }

  void Sweep(AngleSet& angle_set) override;

  /**
   * Leave the angular flux unchanged. A sweep launches every level of every angle set, and the
   * kernel saves every node of each (cell, direction, group) it solves when it saves the angular
   * flux, so the sweep overwrites every stored value. Steady-state kernels do not read the stored
   * values. The sweep marks the host copy stale when it finishes.
   */
  void ZeroDestinationPsi() override {}

  /// Mark the host copy of the groupset's angular flux stale after the device sweep writes it.
  void MarkDestinationPsiChanged() override;

  /**
   * \name Fused all-at-once batch runs
   * Used only by SweepScheduler::ScheduleAlgoAAOFused. A batch run sweeps every level of every
   * member angle set as one uninterrupted sequence of fused kernel launches on a lane's stream.
   * Several lanes run at once. Angle sets that become ready later, for example when upstream
   * angular fluxes arrive from another rank, start on a free lane. They do not wait for the runs
   * already in flight.
   * \{
   */
  /// Return the number of lanes, which is DiscreteOrdinatesProblem::GetFusedAAOLanes.
  std::size_t NumFusedLanes() const { return lanes_.size(); }

  /**
   * Return the stream of a lane.
   * The members of a run on that lane use it for their FLUDS copies.
   *
   * \param lane Lane index.
   * \return Stream of the lane.
   */
  crb::Stream& GetLaneStream(std::size_t lane) { return lanes_[lane].stream; }

  /**
   * Enqueue a batch run on an idle lane and return without waiting.
   * The run sweeps every level of every angle set in the batch, followed by their completion
   * copies (AAHD_AngleSet::SubmitCompletionCopies). Every member must have been prepared for this
   * lane with AAHD_AngleSet::PrepareForBatch.
   *
   * \param lane Index of an idle lane.
   * \param batch Angle sets of the run.
   */
  virtual void SubmitBatchRun(std::size_t lane, const std::vector<AAHD_AngleSet*>& batch);

  /**
   * Check whether a lane is idle.
   *
   * \param lane Lane index.
   * \return True when all work submitted to the lane has completed.
   */
  bool IsLaneIdle(std::size_t lane) { return lanes_[lane].stream.is_completed(); }
  /** \} */

protected:
  /**
   * Sweep an angle set on its stream, level by level.
   *
   * \tparam time_dependent Whether the sweep solves a step of the theta scheme.
   */
  template <bool time_dependent>
  void SweepAngleSet(AngleSet& angle_set);

  /**
   * Enqueue a fused batch run (see SubmitBatchRun).
   *
   * \tparam time_dependent Whether the sweep solves a step of the theta scheme.
   */
  template <bool time_dependent>
  void SubmitFusedBatchRun(std::size_t lane, const std::vector<AAHD_AngleSet*>& batch);

  DiscreteOrdinatesProblem& problem_;

private:
  /**
   * Stream and batch-slot buffers of one concurrent fused run.
   * The buffers grow on demand and are reused once the lane is idle.
   */
  struct FusedLane
  {
    /// Stream of the lane's runs.
    crb::Stream stream;
    /// Pinned host copy of the run's batch slots.
    crb::HostVector<gpu_kernel::AAHD_BatchSlot> host_slots;
    /// Device copy of the run's batch slots.
    crb::DeviceMemory<gpu_kernel::AAHD_BatchSlot> device_slots;
    /// Device source evaluation that the lane's stream waited for last.
    std::uint64_t source_wait = 0;
  };
  /// Lanes for concurrent fused runs.
  std::vector<FusedLane> lanes_;
  /**
   * Device source evaluation that the stream of each angle set waited for last, by angle set ID.
   * Concurrent sweeps update distinct entries without changing the map structure.
   */
  std::map<std::size_t, std::uint64_t> source_waits_;
  /// Warp or wavefront size used to round the fixed-kernel launch stride.
  unsigned int warp_size_ = 0;

  /**
   * Fused-kernel launch parameters.
   * They are derived once from the device's warp (wavefront) size and compute-unit count, so the
   * heuristics scale with the hardware.
   */
  struct FusedLaunchParameters
  {
    /// Threads per block for the linear (cell, angle-group) mapping: two warps.
    unsigned int linear_block_size = 0;
    /// Fewest angle-groups per cell for the small-level 2D mapping: a quarter of a warp.
    unsigned int min_small_level_stride = 0;
    /// Fewest threads in a level for the linear mapping: four warps per compute unit.
    std::size_t linear_mapping_min_threads = 0;
  };
  /// Launch parameters of the fused kernel on this device.
  FusedLaunchParameters fused_launch_;

  /**
   * \name Row kernels
   * The row kernels share the geometry of a cell and direction across the groups of a tile. The
   * selection rules are those of device CBC (gpu_kernel::SelectRowKernel).
   * \{
   */
  /**
   * Get whether a launch that fits the row grid uses the row kernel: true if the groupset has a
   * row kernel. The choice does not depend on the launch width, so it does not depend on the order
   * of the ready angle sets. The first row launch writes the kernel to the log.
   *
   * \return True if the launch uses the row kernel.
   */
  bool UseRows();
  /**
   * Get whether the row grid of a launch fits the launch and 32-bit tile index limits. A launch
   * that does not fit uses the fixed-DOF kernel.
   *
   * \param cells Cells of the launch (of the largest slot in a fused launch).
   * \param angles Directions of each cell (of the largest angle set in a fused launch).
   * \return True if the launch can use the row kernel.
   */
  bool RowLaunchFits(std::uint64_t cells, std::uint64_t angles) const;
  /**
   * Launch functions of the row kernel.
   * They are null if the groupset uses no row kernel.
   */
  gpu_kernel::AAHD_RowLaunches row_launches_;
  /**
   * Row tile widths for each launch to choose from, widest first.
   * Empty if the groupset uses no row kernel.
   */
  std::vector<gpu_kernel::RowTileWidth> row_tile_widths_;
  /// Largest row grid, in blocks, of one launch (of one slot in a fused launch).
  std::uint64_t row_grid_limit_ = 0;
  /// Description of the row kernel for the log.
  const char* row_kernel_name_ = nullptr;
  /// Flag set when the log reports the first row launch.
  std::atomic_flag logged_row_selection_{};
  /** \} */
};

} // namespace opensn
