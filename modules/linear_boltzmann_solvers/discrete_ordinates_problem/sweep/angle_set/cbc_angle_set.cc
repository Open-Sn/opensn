// SPDX-FileCopyrightText: 2024 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep/angle_set/cbc_angle_set.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep/spds/cbc.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep_chunks/sweep_chunk.h"
#include <utility>

namespace opensn
{

CBC_AngleSet::CBC_AngleSet(std::size_t id,
                           const LBSGroupset& groupset,
                           const SPDS& spds,
                           std::shared_ptr<FLUDS>& fluds,
                           const std::vector<std::size_t>& angle_indices,
                           std::map<std::uint64_t, std::shared_ptr<SweepBoundary>>& boundaries,
                           int max_mpi_message_size,
                           int delayed_message_size,
                           const SweepCommunicator& sweep_communicator,
                           std::shared_ptr<SweepSendWindow> send_window)
  : AngleSet(id, groupset, spds, fluds, angle_indices, boundaries),
    cbc_spds_(dynamic_cast<const CBC_SPDS&>(spds_)),
    task_graph_(&cbc_spds_.PrepareHostTaskGraph()),
    async_comm_(groupset.id,
                id,
                *fluds,
                max_mpi_message_size,
                delayed_message_size,
                sweep_communicator,
                std::move(send_window))
{
}

AsynchronousCommunicator*
CBC_AngleSet::GetCommunicator()
{
  return &async_comm_;
}

AngleSetStatus
CBC_AngleSet::AngleSetAdvance(SweepChunk& sweep_chunk, AngleSetStatus permission)
{
  if (executed_)
    return AngleSetStatus::FINISHED;

  if (not task_state_initialized_)
  {
    task_state_initialized_ = true;
    remaining_dependency_counts_ = cbc_spds_.GetInitialTaskDependencyCounts();
    ready_tasks_ = cbc_spds_.GetInitialReadyTasks();
  }

  async_comm_.ReceiveData(received_task_buffer_);

  for (const auto task_number : received_task_buffer_)
    if (--remaining_dependency_counts_[task_number] == 0)
      ready_tasks_.push_back(task_number);

  if (async_comm_.HasPendingCommunication())
    async_comm_.SendData();

  if (not IsDependencyResolved())
    return AngleSetStatus::RECEIVING;

  if (permission != AngleSetStatus::EXECUTE)
    return AngleSetStatus::READY_TO_EXECUTE;

  const bool has_ready_cells = not ready_tasks_.empty();
  if (has_ready_cells)
    sweep_chunk.SetAngleSet(*this);

  // Read the array addresses once per call because a task rebuild can replace the arrays.
  const auto* cells = task_graph_->cells.data();
  const auto* offsets = task_graph_->successor_offsets.data();
  const auto successors = task_graph_->successors.cbegin();
  while (not ready_tasks_.empty())
  {
    const auto task_idx = ready_tasks_.back();
    ready_tasks_.pop_back();
    sweep_chunk.SetCell(cells[task_idx]);
    sweep_chunk.Sweep(*this);

    const auto begin = successors + offsets[task_idx];
    const auto end = successors + offsets[task_idx + 1];
    for (auto successor = begin; successor != end; ++successor)
    {
      const auto& local_task_num = *successor;
      if (--remaining_dependency_counts_[local_task_num] == 0)
        ready_tasks_.push_back(local_task_num);
    }

    ++num_completed_tasks_;

    if (async_comm_.HasClosedNormalSendBuffer())
      async_comm_.SendData();
  }

  const bool all_tasks_completed = (num_completed_tasks_ == task_graph_->cells.size());
  const bool all_messages_sent =
    not async_comm_.HasPendingCommunication() or async_comm_.SendData();

  if (all_tasks_completed and all_messages_sent)
  {
    async_comm_.ReleaseCompletedSendBuffers();
    for (auto* angle_set : following_angle_sets_)
      angle_set->DecrementCounter();
    executed_ = true;
    return AngleSetStatus::FINISHED;
  }

  return has_ready_cells ? AngleSetStatus::EXECUTED_CELLS : AngleSetStatus::NOT_FINISHED;
}

void
CBC_AngleSet::ResetSweepBuffers()
{
  task_state_initialized_ = false;
  remaining_dependency_counts_.clear();
  ready_tasks_.clear();
  received_task_buffer_.clear();
  num_completed_tasks_ = 0;
  async_comm_.Reset();
  fluds_->ClearLocalAndReceivePsi();
  executed_ = false;
}

} // namespace opensn
