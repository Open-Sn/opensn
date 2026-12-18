// SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#pragma once

#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep/angle_set/angle_set.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep/communicators/cbcd_async_comm.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep/communicators/lock_free_spsc_queue.h"
#include "caribou/main.hpp"
#include <cstdint>
#include <memory>
#include <span>
#include <vector>

namespace crb = caribou;

namespace opensn
{

class AngleAggregation;
class CBCD_FLUDS;
class CBC_SPDS;
class CBCDSweepChunk;
class LBSGroupset;

/**
 * Device CBC angle set.
 *
 * Only the owning worker advances its sweep state. The borrowed sweep ordering, boundary map,
 * and sweep communicator must outlive the angle set.
 */
class CBCD_AngleSet : public AngleSet
{
public:
  /**
   * Construct during collective groupset setup before workers start.
   *
   * The base angle set shares ownership of the FLUDS and copies the direction indices.
   *
   * \param id Angle-set index in the groupset.
   * \param groupset Groupset that owns the angle set.
   * \param spds Sweep ordering borrowed for the lifetime of the angle set.
   * \param fluds Flux data shared with the angle set.
   * \param angle_indices Direction indices in the groupset quadrature.
   * \param boundaries Boundary map borrowed for the lifetime of the angle set.
   * \param sweep_communicator Communicator borrowed for the lifetime of the angle set.
   */
  CBCD_AngleSet(std::size_t id,
                const LBSGroupset& groupset,
                const SPDS& spds,
                std::shared_ptr<FLUDS>& fluds,
                const std::vector<std::size_t>& angle_indices,
                std::map<std::uint64_t, std::shared_ptr<SweepBoundary>>& boundaries,
                const SweepCommunicator& sweep_communicator);

  /**
   * Make a cell that reads reflected flux wait for the leader angle set to sweep that cell.
   *
   * Call after AngleAggregation::SetupAngleSetDependencies with all workers idle.
   *
   * \param angle_sets Angle sets of the groupset.
   * \param angle_agg Aggregation that owns the reflected angle-set dependencies.
   */
  static void BuildReflectingDependencies(const std::vector<CBCD_AngleSet*>& angle_sets,
                                          const AngleAggregation& angle_agg);

  /**
   * Set the borrowed sweep-chunk communicator before advancing the angle set.
   *
   * \param async_comm Communicator that must outlive the angle set's use of it.
   */
  void SetCommunicator(CBCD_AsynchronousCommunicator& async_comm) { async_comm_ = &async_comm; }

  const SweepCommunicator& GetSweepCommunicator() const { return sweep_communicator_; }

  void InitializeDelayedUpstreamData() override {}

  int GetMaxBufferMessages() const override { return 0; }

  void SetMaxBufferMessages(int /*max_buffer_messages*/) override {}

  /**
   * Advance once per visit on the owning sweep worker.
   *
   * \param sweep_chunk Sweep chunk that submits ready work.
   * \param worker_id Index of the owning worker.
   * \return True if the step performed work.
   */
  bool TryAdvanceOneStep(CBCDSweepChunk& sweep_chunk, std::size_t worker_id);
  /**
   * Advance with remote lagged face offsets using direct or host-staged MPI transfers.
   *
   * \param sweep_chunk Sweep chunk that submits ready work.
   * \param worker_id Index of the owning worker.
   * \return True if the step performed work.
   */
  bool TryAdvanceLaggedStep(CBCDSweepChunk& sweep_chunk, std::size_t worker_id);

  /// \throw std::logic_error Device CBC requires advancement through the ASYNC_FIFO scheduler.
  AngleSetStatus AngleSetAdvance(SweepChunk& sweep_chunk, AngleSetStatus permission) override;

  AngleSetStatus FlushSendBuffers() override { return AngleSetStatus::MESSAGES_SENT; }

  /**
   * Reset per-sweep state and reflecting queues before each sweep.
   * All sweep workers must be idle.
   */
  void ResetSweepBuffers() override;

  bool ReceiveDelayedData() override { return true; }

  /**
   * Upload the final direction order of all angle sets after boundary setup.
   *
   * \param angle_sets Angle sets of the groupset in index order.
   */
  static void BuildDeviceAngleIndices(const std::vector<CBCD_AngleSet*>& angle_sets);

  void SyncDeviceAngleIndices() override;

  /**
   * Get the device list of direction indices for this angle set.
   * \return Pointer into the shared device direction storage, or null before allocation.
   */
  std::uint32_t* GetDeviceAngleIndices()
  {
    return device_angle_indices_ ? device_angle_indices_->get() + angle_offset_ : nullptr;
  }

  bool IsSweepComplete() const { return executed_; }

  /// Check that every cell's initial count plus its sorted reflecting leader entries fits a byte.
  static bool CellDependenciesFit(std::span<const unsigned int> initial,
                                  std::span<const std::uint32_t> sorted_leaders);

private:
  /**
   * Advance the angle set through one scheduling step.
   * \param sweep_chunk Sweep chunk that submits work and polls completion.
   * \param worker_id Index of the worker assigned to this angle set.
   * \return True if the angle set makes progress, including when it finishes.
   */
  template <bool lagged>
  bool TryAdvanceOneStepImpl(CBCDSweepChunk& sweep_chunk, std::size_t worker_id);

  /// Select the shared task rows and allocate private sweep buffers.
  void BuildCellTaskGraph();
  template <bool lagged>
  bool AdvanceLocalLevel(CBCDSweepChunk& sweep_chunk, std::size_t worker_id);
  /// Initialize the dependency counters and ready state for a sweep.
  void InitializeSweepState();
  /**
   * Resolve one incoming dependency for each specified cell.
   * \param cell_local_ids Rank-local IDs of cells whose predecessor data is available.
   */
  void ResolveCellDependencies(std::span<const std::uint32_t> cell_local_ids);
  /**
   * Release local successors after batch submission.
   * Same-stream ordering protects face-slot reuse across cells. For reuse within a cell, each
   * angle/group thread reads all of its incoming values before writing any of its outgoing values.
   */
  void ReleaseBatchSuccessors();
  /**
   * Prepare ready cells for submission by the assigned worker.
   * \param sweep_chunk Sweep chunk that accepts the batch.
   * \param worker_id Index of the worker assigned to this angle set.
   */
  template <bool lagged>
  void PrepareReadyCells(CBCDSweepChunk& sweep_chunk, std::size_t worker_id);
  /// Notify reflecting followers only after the batch completes and its angular flux is visible.
  void NotifyFollowers(std::span<const std::uint32_t> completed_cells);

  const CBC_SPDS& cbc_spds_;
  /// Communicator for the sweep dependencies.
  const SweepCommunicator& sweep_communicator_;
  /// Face flux storage used by this angle set.
  CBCD_FLUDS& cbcd_fluds_;
  /// Ordinary peer exchange for the current sweep, if active.
  CBCD_AsynchronousCommunicator* async_comm_ = nullptr;
  /// This set owns its range of the groupset's direction indices.
  std::shared_ptr<crb::DeviceMemory<std::uint32_t>> device_angle_indices_;
  /// Offset of this angle set's direction indices in the shared device buffer.
  std::size_t angle_offset_ = 0;
  /// Offsets of shared successor rows or local levels.
  std::span<const std::uint32_t> row_offsets_;
  /// Local cell IDs of the selected task rows.
  std::span<const std::uint32_t> row_cells_;
  /// Unresolved predecessor count for each cell.
  std::vector<std::uint8_t> remaining_cell_dependencies_;
  /// Storage for cells ready to enter a batch.
  std::vector<std::uint32_t> ready_cells_;
  /// Number of valid entries in the ready-cell storage.
  std::uint32_t num_ready_cells_ = 0;
  /// Count of ready cells already copied into the next submission.
  std::uint32_t num_prepared_cells_ = 0;
  /// Index of the next local level to submit.
  std::uint32_t next_level_ = 0;
  /// Number of ordinary MPI and reflecting dependencies that can still add ready cells.
  std::size_t remaining_external_dependencies_ = 0;
  /// Cells submitted in the active batch.
  std::vector<std::uint32_t> batch_cells_;
  /// Nonzero from submission preparation through observed batch completion.
  std::uint32_t num_batch_cells_ = 0;
  /// Number of cells completed in the current sweep.
  std::size_t num_completed_cells_ = 0;
  /// Completed reflecting cells queued by this worker for each follower, in follower ID order.
  std::vector<std::unique_ptr<LockFreeSPSCQueue<std::uint32_t>>> follower_queues_;
  /// Offsets and queue indices for the reflecting followers of each local cell.
  std::vector<std::uint32_t> cell_follower_offsets_;
  /// Local follower cells indexed by the dependency offsets.
  std::vector<std::uint32_t> cell_follower_indices_;
  /// Borrowed queues owned by the leader angle sets, rebuilt by BuildReflectingDependencies.
  std::vector<LockFreeSPSCQueue<std::uint32_t>*> leader_queues_;
  /// Local IDs of the cells that wait for a leader's sweep of the same cell, once per leader.
  std::vector<std::uint32_t> leader_dependent_cells_;
  /// Whether the sweep initialized its dependency counters.
  bool sweep_initialized_ = false;
  /// Whether the scheduler released the active batch's local successors.
  bool batch_successors_released_ = false;
  /// Whether the angle set schedules cells by local sweep levels.
  bool uses_local_levels_ = false;
  /// Whether the next local level is ready for submission.
  bool next_level_prepared_ = false;
};

} // namespace opensn
