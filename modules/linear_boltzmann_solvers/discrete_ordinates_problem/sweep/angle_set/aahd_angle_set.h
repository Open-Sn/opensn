// SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#pragma once

#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep/angle_set/angle_set.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep/communicators/aahd_async_comm.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep_chunks/gpu_kernel/aahd_batch_slot.h"
#include "caribou/main.hpp"
#include <memory>
#include <mutex>
#include <set>

namespace crb = caribou;

namespace opensn
{

class AAHDSweepChunk;

/// AAHD angle set.
class AAHD_AngleSet : public AngleSet
{
public:
  /**
   * Device AAH angle set with its communicator and device direction indices.
   *
   * \param id Angle-set index in the groupset.
   * \param groupset Groupset that owns the angle set.
   * \param spds Sweep ordering borrowed for the lifetime of the angle set.
   * \param fluds Flux data shared with the angle set.
   * \param angle_indices Direction indices in the groupset quadrature.
   * \param boundaries Boundary map borrowed for the lifetime of the angle set.
   * \param maximum_message_size Maximum MPI message size in bytes.
   * \param sweep_communicator Communicator borrowed for the lifetime of the angle set.
   * \param use_fused_aao True if a fused scheduler supplies the stream. Otherwise, the angle set
   * creates its own stream.
   */
  AAHD_AngleSet(size_t id,
                const LBSGroupset& groupset,
                const SPDS& spds,
                std::shared_ptr<FLUDS>& fluds,
                std::vector<size_t>& angle_indices,
                std::map<uint64_t, std::shared_ptr<SweepBoundary>>& boundaries,
                int maximum_message_size,
                const SweepCommunicator& sweep_communicator,
                bool use_fused_aao);

  crb::Stream& GetStream() { return stream_; }

  std::uint32_t* GetDeviceAngleIndices() { return device_angle_indices_.get(); }

  void InitializeDelayedUpstreamData() override;

  int GetMaxBufferMessages() const override { return async_comm_.GetMaxNumMessages(); }

  void SetMaxBufferMessages(int count) override { async_comm_.SetMaxNumMessages(count); }

  void PrepostReceives();

  bool IsReady();

  /**
   * Test readiness while predecessor angle sets can finish on pool workers.
   * Synchronize dependency-counter reads with AngleSetAdvance's decrements.
   *
   * \return True if the upstream flux has arrived and all predecessor angle sets have finished.
   */
  bool IsReadyForThreadedSweep();

  void WaitForDownstreamAndDelayed();

  AngleSetStatus AngleSetAdvance(SweepChunk& sweep_chunk, AngleSetStatus permission) override;

  AngleSetStatus FlushSendBuffers() override { return AngleSetStatus::MESSAGES_SENT; }

  void ResetSweepBuffers() override { executed_ = false; }

  bool ReceiveDelayedData() override { return true; }

  void SyncDeviceAngleIndices() override;

  void AddBoundaryOffset(std::uint64_t offset) { host_boundary_offsets_.push_back(offset); }

  void CopyBoundaryOffsetToDevice();

  std::uint64_t* GetDeviceBoudnaryOffset() { return device_boundary_offsets_.get(); }

  /**
   * \name Fused all-at-once batch interface
   * Used only by SweepScheduler::ScheduleAlgoAAOFused. A batch run sweeps every level of every
   * member angle set in one uninterrupted sequence of launches on one stream. No per-level
   * progress is kept between calls. See AAHDSweepChunk::SubmitBatchRun.
   * \{
   */
  /**
   * Direct this angle set's FLUDS host-device copies to a stream.
   *
   * \param stream Stream for the copies.
   */
  void SetFLUDSStream(crb::Stream& stream);

  /**
   * Prepare this angle set's device buffers for a batch run.
   * This mirrors the first part of AngleSetAdvance. Call it once per sweep, before the run is
   * submitted.
   *
   * \param sweep_chunk Sweep chunk that runs the batch.
   * \param stream Stream of the lane whose batch run this angle set joins.
   */
  void PrepareForBatch(SweepChunk& sweep_chunk, crb::Stream& stream);

  /// Return the number of levels in this angle set's levelized local subgrid.
  std::size_t NumLevels() const;

  /**
   * Write this angle set's batch slot for each level of a batch run.
   * Levels at or beyond NumLevels() get an empty slot because every batch member runs through the
   * same level range.
   *
   * \param num_levels Number of levels in the batch run.
   * \param slot_stride Distance between this angle set's slots of consecutive levels.
   * \param slots Slot array. The slot for level `level` is written to `slots[level * slot_stride]`.
   */
  void FillBatchSlots(std::size_t num_levels,
                      std::size_t slot_stride,
                      gpu_kernel::AAHD_BatchSlot* slots) const;

  /**
   * Enqueue this angle set's post-sweep device-to-host copies without synchronizing.
   * The copies go on the angle set's FLUDS stream, which is its run's lane. The caller waits for
   * that stream before FinishCompletion.
   */
  void SubmitCompletionCopies();

  /**
   * Finish this angle set after its SubmitCompletionCopies copies have completed.
   * This decrements the followers' dependency counters, sends the downstream angular fluxes, and
   * copies the saved angular flux to its destination. It mirrors the second part of
   * AngleSetAdvance.
   *
   * \param sweep_chunk Sweep chunk that ran the batch.
   */
  void FinishCompletion(SweepChunk& sweep_chunk);
  /** \} */

  static std::mutex m;

protected:
  /**
   * Stream for unfused sweeps.
   * Fused sweeps use the scheduler's lane streams.
   */
  crb::Stream stream_ = crb::Stream::get_null_stream();

  /// Asynchronous communicator.
  AAHD_ASynchronousCommunicator async_comm_;

  /// Angle indices on GPU.
  crb::DeviceMemory<std::uint32_t> device_angle_indices_;

  /// Vector of offsets into the boundary bank.
  std::vector<std::uint64_t> host_boundary_offsets_;

  /// Boundary offset on GPU.
  crb::DeviceMemory<std::uint64_t> device_boundary_offsets_;
};

} // namespace opensn
