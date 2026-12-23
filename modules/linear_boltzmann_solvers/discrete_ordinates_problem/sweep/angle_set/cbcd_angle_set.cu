// SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep/angle_set/cbcd_angle_set.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep/angle_set/cbcd_ready_cell.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep/angle_aggregation/angle_aggregation.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep/fluds/cbcd_fluds.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep/spds/cbc.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep_chunks/cbcd_sweep_chunk.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep/boundary/sweep_boundary.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep/scheduler/spmd_threadpool.h"
#include "framework/utils/error.h"
#include "caliper/cali.h"
#include <algorithm>
#include <cassert>
#include <limits>
#include <map>
#include <numeric>
#include <set>
#include <string>
#include <utility>

namespace opensn
{

CBCD_AngleSet::CBCD_AngleSet(std::size_t id,
                             const LBSGroupset& groupset,
                             const SPDS& spds,
                             std::shared_ptr<FLUDS>& fluds,
                             const std::vector<std::size_t>& angle_indices,
                             std::map<std::uint64_t, std::shared_ptr<SweepBoundary>>& boundaries,
                             const SweepCommunicator& sweep_communicator)
  : AngleSet(id, groupset, spds, fluds, angle_indices, boundaries),
    cbc_spds_(dynamic_cast<const CBC_SPDS&>(spds)),
    sweep_communicator_(sweep_communicator),
    cbcd_fluds_(dynamic_cast<CBCD_FLUDS&>(*fluds_))
{
}

void
CBCD_AngleSet::BuildDeviceAngleIndices(const std::vector<CBCD_AngleSet*>& angle_sets)
{
  std::vector<std::uint32_t> indices;
  std::size_t count = 0;
  for (const auto* angle_set : angle_sets)
    count += angle_set->angles_.size();
  indices.reserve(count);
  for (const auto* angle_set : angle_sets)
    indices.insert(indices.end(), angle_set->angles_.begin(), angle_set->angles_.end());

  auto device = std::make_shared<crb::DeviceMemory<std::uint32_t>>(indices.size());
  crb::copy(*device, indices, indices.size());
  std::size_t offset = 0;
  for (auto* angle_set : angle_sets)
  {
    angle_set->device_angle_indices_ = device;
    angle_set->angle_offset_ = offset;
    offset += angle_set->angles_.size();
  }
}

void
CBCD_AngleSet::SyncDeviceAngleIndices()
{
  if (device_angle_indices_)
    crb::copy(*device_angle_indices_, angles_, angles_.size(), 0, angle_offset_);
}

void
CBCD_AngleSet::BuildReflectingDependencies(const std::vector<CBCD_AngleSet*>& angle_sets,
                                           const AngleAggregation& angle_agg)
{
  for (auto* angle_set : angle_sets)
  {
    angle_set->follower_queues_.clear();
    angle_set->cell_follower_offsets_.clear();
    angle_set->cell_follower_indices_.clear();
    angle_set->leader_queues_.clear();
    angle_set->leader_dependent_cells_.clear();
  }

  const auto ByID = [](const AngleSet* lhs, const AngleSet* rhs)
  { return lhs->GetID() < rhs->GetID(); };
  for (auto* leader : angle_sets)
  {
    if (leader->following_angle_sets_.empty())
      continue;

    std::map<std::uint64_t, std::set<AngleSet*>> followers_by_boundary;
    std::set<AngleSet*> reflecting_followers;
    for (const auto& [boundary_id, boundary] : leader->boundaries_)
    {
      if (not boundary->IsReflecting())
        continue;
      std::set<AngleSet*> followers;
      boundary->GetFollowingAngleSets(leader->GetGroupsetID(), followers, angle_agg, *leader);
      if (followers.empty())
        continue;
      reflecting_followers.insert(followers.begin(), followers.end());
      followers_by_boundary.emplace(boundary_id, std::move(followers));
    }
    OpenSnLogicalErrorIf(
      reflecting_followers != std::set<AngleSet*>(leader->following_angle_sets_.begin(),
                                                  leader->following_angle_sets_.end()) or
        reflecting_followers.contains(leader),
      "Device CBC: the followers of angle set " + std::to_string(leader->GetID()) +
        " are not those of its reflecting boundaries.");

    std::vector<CBCD_AngleSet*> followers;
    followers.reserve(reflecting_followers.size());
    for (auto* follower : reflecting_followers)
      followers.push_back(&dynamic_cast<CBCD_AngleSet&>(*follower));
    std::sort(followers.begin(), followers.end(), ByID);
    const auto& common_data = leader->cbcd_fluds_.GetCommonData();
    std::map<std::uint32_t, std::vector<std::uint32_t>> cell_followers;
    OpenSnLogicalErrorIf(followers.size() > std::numeric_limits<std::uint32_t>::max(),
                         "Device CBC: angle set " + std::to_string(leader->GetID()) + " has " +
                           std::to_string(followers.size()) +
                           " followers, more than the queue index range.");
    for (const auto& face : common_data.GetOutgoingBoundaryFaces())
      if (const auto it = followers_by_boundary.find(face.boundary_id);
          it != followers_by_boundary.end())
        for (auto* follower : it->second)
        {
          const auto index = std::lower_bound(followers.begin(), followers.end(), follower, ByID) -
                             followers.begin();
          cell_followers[face.cell_local_id].push_back(static_cast<std::uint32_t>(index));
        }
    if (cell_followers.empty())
      continue;

    auto& offsets = leader->cell_follower_offsets_;
    auto& indices = leader->cell_follower_indices_;
    offsets.resize(std::size_t{common_data.GetNumLocalCells()} + 1, 0);
    std::vector<std::size_t> num_follower_cells(followers.size(), 0);
    for (auto& [cell_local_id, row] : cell_followers)
    {
      std::sort(row.begin(), row.end());
      row.erase(std::unique(row.begin(), row.end()), row.end());
      OpenSnLogicalErrorIf(row.size() > std::numeric_limits<std::uint32_t>::max() - indices.size(),
                           "Device CBC: the cell followers of angle set " +
                             std::to_string(leader->GetID()) + " exceed the offset range.");
      offsets[std::size_t{cell_local_id} + 1] = static_cast<std::uint32_t>(row.size());
      indices.insert(indices.end(), row.begin(), row.end());
      for (const auto index : row)
      {
        ++num_follower_cells[index];
        followers[index]->leader_dependent_cells_.push_back(cell_local_id);
      }
    }
    std::partial_sum(offsets.begin(), offsets.end(), offsets.begin());
    for (std::size_t i = 0; i < followers.size(); ++i)
    {
      leader->follower_queues_.push_back(
        std::make_unique<LockFreeSPSCQueue<std::uint32_t>>(num_follower_cells[i]));
      if (num_follower_cells[i] != 0)
        followers[i]->leader_queues_.push_back(leader->follower_queues_.back().get());
    }
  }
  for (auto* angle_set : angle_sets)
    angle_set->BuildCellTaskGraph();
}

bool
CBCD_AngleSet::CellDependenciesFit(std::span<const unsigned int> initial,
                                   std::span<const std::uint32_t> sorted_leaders)
{
  constexpr auto limit = std::numeric_limits<std::uint8_t>::max();
  if (std::ranges::any_of(initial, [](auto count) { return count > limit; }))
    return false;
  unsigned int count = 0;
  for (std::size_t i = 0; i < sorted_leaders.size(); ++i)
  {
    const auto leader = sorted_leaders[i];
    if (i == 0 or leader != sorted_leaders[i - 1])
    {
      if (leader >= initial.size())
        return false;
      count = initial[leader];
    }
    if (++count > limit)
      return false;
  }
  return true;
}

void
CBCD_AngleSet::BuildCellTaskGraph()
{
  const auto& initial = cbc_spds_.GetInitialTaskDependencyCounts();
  std::ranges::sort(leader_dependent_cells_);
  OpenSnLogicalErrorIf(not CellDependenciesFit(initial, leader_dependent_cells_),
                       "Device CBC: a cell in angle set " + std::to_string(GetID()) +
                         " has more than 255 dependencies including reflecting leaders.");
  // Without incoming messages or reflecting leaders, only local cells release cells, so the batches
  // are the levels of the local task graph. Setup computes them once, and the sweep then needs no
  // dependency counts.
  const bool local_levels = leader_dependent_cells_.empty() and
                            cbcd_fluds_.GetCommonData().GetNumIncomingNonlocalFaces() == 0;
  if (not row_offsets_.empty() and uses_local_levels_ == local_levels)
    return;
  const auto& rows = cbc_spds_.PrepareDeviceTaskRows(local_levels);
  row_offsets_ = rows.offsets;
  row_cells_ = rows.cells;
  uses_local_levels_ = local_levels;
  if (uses_local_levels_)
  {
    std::vector<std::uint32_t>().swap(ready_cells_);
    std::vector<std::uint32_t>().swap(batch_cells_);
    std::vector<std::uint8_t>().swap(remaining_cell_dependencies_);
    return;
  }

  // Leave one spare entry for a successor that does not become ready.
  const auto capacity = initial.size() + 1;
  ready_cells_.resize(capacity);
  batch_cells_.resize(capacity);
}

void
CBCD_AngleSet::ResetSweepBuffers()
{
  for (auto& queue : follower_queues_)
    queue->Reset();
  sweep_initialized_ = false;
  next_level_ = 0;
  next_level_prepared_ = false;
  executed_ = false;
}

void
CBCD_AngleSet::InitializeSweepState()
{
  const auto& initial = cbc_spds_.GetInitialTaskDependencyCounts();
  remaining_cell_dependencies_.assign(initial.begin(), initial.end());
  for (const auto cell_local_id : leader_dependent_cells_)
    ++remaining_cell_dependencies_[cell_local_id];
  num_ready_cells_ = 0;
  num_prepared_cells_ = 0;
  remaining_external_dependencies_ =
    cbcd_fluds_.GetCommonData().GetNumIncomingNonlocalFaces() + leader_dependent_cells_.size();
  for (const auto cell : cbc_spds_.GetDeviceInitialReadyTasks())
    if (remaining_cell_dependencies_[CBCDReadyCellID(cell)] == 0)
      ready_cells_[num_ready_cells_++] = cell;
  num_batch_cells_ = 0;
  batch_successors_released_ = false;
  num_completed_cells_ = 0;
}

void
CBCD_AngleSet::ResolveCellDependencies(std::span<const std::uint32_t> cell_local_ids)
{
  assert(remaining_external_dependencies_ >= cell_local_ids.size());
  remaining_external_dependencies_ -= cell_local_ids.size();
  for (const auto cell : cell_local_ids)
    if (--remaining_cell_dependencies_[CBCDReadyCellID(cell)] == 0)
      ready_cells_[num_ready_cells_++] = cell;
}

void
CBCD_AngleSet::ReleaseBatchSuccessors()
{
  // Releasing a cell reads three dependent addresses: its row offset, then its successor IDs, then
  // the dependency count of each successor. Each is prefetched one stage before the load that needs
  // it, so the row offset is three stages ahead, the successor IDs two and the dependency counts
  // one. A stage is the number of ready IDs in one cache line.
  constexpr std::size_t stage = HardwareInterferenceSize / sizeof(std::uint32_t);
  const auto num_cells = num_batch_cells_;
  auto num_ready = num_ready_cells_;
  for (std::size_t i = 0; i < num_cells; ++i)
  {
    if (i + 3 * stage < num_cells)
      __builtin_prefetch(&row_offsets_[CBCDReadyCellID(batch_cells_[i + 3 * stage])]);
    if (i + 2 * stage < num_cells)
      __builtin_prefetch(row_cells_.data() +
                         row_offsets_[CBCDReadyCellID(batch_cells_[i + 2 * stage])]);
    if (i + stage < num_cells)
    {
      const auto ahead = CBCDReadyCellID(batch_cells_[i + stage]);
      for (auto succ_i = row_offsets_[ahead]; succ_i < row_offsets_[ahead + 1]; ++succ_i)
        __builtin_prefetch(&remaining_cell_dependencies_[CBCDReadyCellID(row_cells_[succ_i])], 1);
    }
    const auto cell_local_id = CBCDReadyCellID(batch_cells_[i]);
    const auto succ_begin = row_offsets_[cell_local_id];
    const auto succ_end = row_offsets_[cell_local_id + 1];
    for (auto succ_i = succ_begin; succ_i < succ_end; ++succ_i)
    {
      const auto successor = row_cells_[succ_i];
      ready_cells_[num_ready] = successor;
      num_ready += (--remaining_cell_dependencies_[CBCDReadyCellID(successor)] == 0);
    }
  }
  num_ready_cells_ = num_ready;
}

template <bool lagged>
void
CBCD_AngleSet::PrepareReadyCells(CBCDSweepChunk& sweep_chunk, std::size_t worker_id)
{
  const auto count = num_ready_cells_ - num_prepared_cells_;
  if (count == 0)
    return;

  const auto* first = ready_cells_.data() + num_prepared_cells_;
  if constexpr (lagged)
    sweep_chunk.AddLaggedBatchSlot(worker_id, GetID(), first, count);
  else
    sweep_chunk.AddBatchSlot(worker_id, GetID(), first, count);
  num_prepared_cells_ += count;
}

void
CBCD_AngleSet::NotifyFollowers(std::span<const std::uint32_t> completed_cells)
{
  if (not cell_follower_offsets_.empty())
    for (const auto cell : completed_cells)
    {
      const auto cell_local_id = CBCDReadyCellID(cell);
      const auto begin = cell_follower_offsets_[cell_local_id];
      const auto end = cell_follower_offsets_[std::size_t{cell_local_id} + 1];
      for (auto i = begin; i < end; ++i)
        follower_queues_[cell_follower_indices_[i]]->Push(cell);
    }
}

bool
CBCD_AngleSet::TryAdvanceOneStep(CBCDSweepChunk& sweep_chunk, const std::size_t worker_id)
{
  return TryAdvanceOneStepImpl<false>(sweep_chunk, worker_id);
}

bool
CBCD_AngleSet::TryAdvanceLaggedStep(CBCDSweepChunk& sweep_chunk, const std::size_t worker_id)
{
  return TryAdvanceOneStepImpl<true>(sweep_chunk, worker_id);
}

template <bool lagged>
bool
CBCD_AngleSet::AdvanceLocalLevel(CBCDSweepChunk& sweep_chunk, std::size_t worker_id)
{
  const auto Level = [this](std::size_t i)
  { return row_cells_.subspan(row_offsets_[i], row_offsets_[i + 1] - row_offsets_[i]); };
  if (sweep_chunk.IsLaneLaunchCompleted(worker_id) and next_level_ != 0)
    NotifyFollowers(Level(next_level_ - 1));

  const bool in_flight = sweep_chunk.IsLaneInFlight(worker_id);
  if (next_level_ == row_offsets_.size() - 1)
  {
    if (in_flight)
      return false;
    executed_ = true;
    return true;
  }

  if (not next_level_prepared_)
  {
    const auto cells = Level(next_level_);
    const auto count = static_cast<std::uint32_t>(cells.size());
    if constexpr (lagged)
      sweep_chunk.AddLaggedBatchSlot(worker_id, GetID(), cells.data(), count);
    else
      sweep_chunk.AddBatchSlot(worker_id, GetID(), cells.data(), count);
    next_level_prepared_ = true;
  }
  else if (in_flight)
    return false;

  if (not in_flight)
  {
    ++next_level_;
    next_level_prepared_ = false;
  }
  return true;
}

template <bool lagged>
[[gnu::always_inline]] inline bool
CBCD_AngleSet::TryAdvanceOneStepImpl(CBCDSweepChunk& sweep_chunk, const std::size_t worker_id)
{
  assert(not executed_);
  if (uses_local_levels_)
    return AdvanceLocalLevel<lagged>(sweep_chunk, worker_id);
  bool work_done = false;
  if (not sweep_initialized_)
  {
    CALI_CXX_MARK_SCOPE("CBCD_AngleSet::InitializeSweepState");
    InitializeSweepState();
    sweep_initialized_ = true;
    work_done = true;
  }

  if (num_batch_cells_ != 0 and not batch_successors_released_)
  {
    ReleaseBatchSuccessors();
    batch_successors_released_ = true;
    work_done = true;
  }

  if (num_batch_cells_ != 0 and sweep_chunk.IsLaneLaunchCompleted(worker_id))
  {
    NotifyFollowers({batch_cells_.data(), num_batch_cells_});
    num_completed_cells_ += num_batch_cells_;
    num_batch_cells_ = 0;
    work_done = true;
  }

  if (const auto cells = async_comm_->TakeIncomingDependencies(GetID()); not cells.empty())
  {
    ResolveCellDependencies(cells);
    work_done = true;
  }

  for (auto* queue : leader_queues_)
    if (const auto cells = queue->Take(); not cells.empty())
    {
      ResolveCellDependencies(cells);
      work_done = true;
    }

  // Prepare the next batch during the current launch only if no message or reflecting leader can
  // still add cells to it. Otherwise wait for the launch to end, so that cells released in the
  // meantime join the batch.
  const bool in_flight = sweep_chunk.IsLaneInFlight(worker_id);
  if (in_flight and work_done and remaining_external_dependencies_ == 0)
    PrepareReadyCells<lagged>(sweep_chunk, worker_id);

  if (num_batch_cells_ == 0 and num_ready_cells_ != 0 and not in_flight)
  {
    PrepareReadyCells<lagged>(sweep_chunk, worker_id);
    std::swap(ready_cells_, batch_cells_);
    num_batch_cells_ = num_ready_cells_;
    num_ready_cells_ = 0;
    num_prepared_cells_ = 0;
    batch_successors_released_ = false;
    work_done = true;
  }

  if (num_completed_cells_ == remaining_cell_dependencies_.size())
  {
    executed_ = true;
    return true;
  }
  return work_done;
}

AngleSetStatus
CBCD_AngleSet::AngleSetAdvance(SweepChunk& /*sweep_chunk*/, AngleSetStatus /*permission*/)
{
  OpenSnLogicalError("Device CBC angle sets are advanced only by the ASYNC_FIFO scheduler.");
}

} // namespace opensn
