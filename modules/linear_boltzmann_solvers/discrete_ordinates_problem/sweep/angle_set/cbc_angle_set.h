// SPDX-FileCopyrightText: 2024 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#pragma once

#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep/angle_set/angle_set.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep/communicators/cbc_async_comm.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep/spds/cbc.h"
#include <cstdint>
#include <vector>

namespace opensn
{

/// Host CBC angle set.
class CBC_AngleSet : public AngleSet
{
public:
  /**
   * Angle set for cell-by-cell sweeps and asynchronous face communication.
   * Finish construction before the sweep. Apply SPDS cycle cuts before FLUDS setup. A later
   * change of the cuts requires a new FLUDS and a new angle set.
   *
   * \param id Unique angle set ID within the groupset.
   * \param groupset Groupset with the energy groups for the sweep.
   * \param spds CBC sweep ordering. The SPDS and its mesh must outlive the angle set.
   * \param fluds Finalized host CBC FLUDS that the angle set retains.
   * \param angle_indices Quadrature direction indices that the angle set copies.
   * \param boundaries Sweep boundaries, which must outlive the angle set.
   * \param max_mpi_message_size Ordinary message size limit in bytes. The minimum is the size
   * of a fragment header and one double.
   * \param delayed_message_size Agreed byte limit for delayed chunks.
   * \param sweep_communicator Sweep communication context, which must outlive the angle set.
   * \param send_window Rank-local send limit for the groupset's angle sets, or null.
   */
  CBC_AngleSet(std::size_t id,
               const LBSGroupset& groupset,
               const SPDS& spds,
               std::shared_ptr<FLUDS>& fluds,
               const std::vector<std::size_t>& angle_indices,
               std::map<std::uint64_t, std::shared_ptr<SweepBoundary>>& boundaries,
               int max_mpi_message_size,
               int delayed_message_size,
               const SweepCommunicator& sweep_communicator,
               std::shared_ptr<SweepSendWindow> send_window = nullptr);

  /// Return the CBC asynchronous communicator.
  AsynchronousCommunicator* GetCommunicator() override;

  /// Leave delayed storage and receive state as the constructors set them.
  void InitializeDelayedUpstreamData() override {}

  /// Return the maximum number of buffered messages.
  int GetMaxBufferMessages() const override { return max_buffer_messages_; }

  /**
   * Set the maximum number of buffered messages.
   *
   * \param new_max Maximum number of buffered messages.
   */
  void SetMaxBufferMessages(int new_max) override { max_buffer_messages_ = new_max; }

  /**
   * Sweep ready cells and advance ordinary face communication.
   * Call from a single scheduler thread. A cell waits for its boundary dependencies.
   *
   * \param sweep_chunk Cell solve for ready tasks.
   * \param permission Whether ready cells can execute.
   * \return Readiness or completion status. FINISHED requires all cells and ordinary sends to
   * finish. EXECUTED_CELLS means that at least one cell ran and the set is still active.
   * Delayed sends can continue after FINISHED.
   */
  AngleSetStatus AngleSetAdvance(SweepChunk& sweep_chunk, AngleSetStatus permission) override;

  /**
   * Advance ordinary and delayed sends after all cells finish.
   *
   * \return MESSAGES_SENT if both streams finish. Otherwise, MESSAGES_PENDING.
   */
  AngleSetStatus FlushSendBuffers() override
  {
    const bool all_messages_sent = async_comm_.FlushSendBuffers();
    return all_messages_sent ? AngleSetStatus::MESSAGES_SENT : AngleSetStatus::MESSAGES_PENDING;
  }

  /// Reset task and communication state before another sweep.
  void ResetSweepBuffers() override;

  /**
   * Advance receives for delayed faces.
   *
   * \return True when each delayed source delivers its full range.
   */
  bool ReceiveDelayedData() override { return async_comm_.ReceiveDelayedData(); }

protected:
  /// CBC sweep-plane data structure.
  const CBC_SPDS& cbc_spds_;
  /**
   * Borrowed SPDS task graph.
   * A rebuild can replace its arrays.
   */
  const CBC_SPDS::HostTaskGraph* task_graph_ = nullptr;
  /// Unsatisfied dependency count by task.
  std::vector<unsigned int> remaining_dependency_counts_;
  /// Ready task stack.
  std::vector<std::uint32_t> ready_tasks_;
  /// Reusable buffer for newly unlocked received tasks.
  std::vector<std::uint32_t> received_task_buffer_;
  /// Number of completed tasks in the current sweep.
  std::size_t num_completed_tasks_ = 0;
  /// Maximum number of buffered messages.
  int max_buffer_messages_ = 0;
  /// Flag for initial dependency counts and ready tasks in this sweep.
  bool task_state_initialized_ = false;
  /// CBC asynchronous communicator.
  CBC_AsynchronousCommunicator async_comm_;
};

} // namespace opensn
