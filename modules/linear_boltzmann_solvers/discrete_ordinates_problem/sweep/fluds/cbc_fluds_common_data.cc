// SPDX-FileCopyrightText: 2024 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep/fluds/cbc_fluds_common_data.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep/spds/cbc.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep/fluds/cbc_slot_planner.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep/spds/spds.h"
#include "framework/mesh/mesh/cell.h"
#include "framework/mesh/mesh/mesh.h"
#include "framework/runtime.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep/sweep_setup_error.h"
#include <boost/unordered/unordered_flat_map.hpp>
#include <algorithm>
#include <array>
#include <boost/unordered/unordered_flat_set.hpp>
#include <map>
#include <memory>
#include <span>
#include <string>
#include <tuple>
#include <utility>

namespace opensn
{

namespace
{

static_assert(sizeof(std::size_t) <= sizeof(std::uint64_t),
              "CBC face slot exchange assumes std::size_t fits in std::uint64_t.");

// One word per field: downwind cell ID, face index, slot or node offset, delayed flag.
constexpr std::size_t FACE_SLOT_RECORD_SIZE = 4;
// FinalizeBeta completes both request lists before the next SPDS reuses the tag.
constexpr mpi::Tag FACE_SLOT_TAG{102};

struct RemoteFaceSlot
{
  std::size_t slot = CBC_FLUDSCommonData::INVALID_FACE_SLOT;
  bool delayed = false;
  std::size_t delayed_offset = 0;
};

std::uint16_t
CheckedOrdinaryFaceNodeCount(std::size_t nodes)
{
  if (nodes > std::numeric_limits<std::uint16_t>::max())
    throw std::length_error("CBC ordinary face node count exceeds its 16-bit range.");
  return static_cast<std::uint16_t>(nodes);
}

template <class ReceiveBuffers, class SendBuffers, class FinishReceives>
void
ExchangeFaceSlotMessages(ReceiveBuffers& incoming,
                         const SendBuffers& outgoing,
                         std::vector<mpi::Request>& receives,
                         std::vector<mpi::Request>& sends,
                         const FinishReceives& finish_receives,
                         const char* phase)
{
  detail::RunSweepCollectiveSequence(
    [&]
    {
      std::size_t request = 0;
      for (auto& [location, words] : incoming)
        receives[request++] =
          mpi_comm.irecv(location, FACE_SLOT_TAG, words.data(), static_cast<int>(words.size()));
      request = 0;
      for (const auto& [location, words] : outgoing)
        sends[request++] =
          mpi_comm.isend(location, FACE_SLOT_TAG, words.data(), static_cast<int>(words.size()));
      finish_receives();
      mpi::wait_all(sends);
    },
    phase);
}

} // namespace

std::unique_ptr<CBC_FLUDSCommonData>
CBC_FLUDSCommonData::MakeAlpha(const SPDS& spds,
                               const std::vector<CellFaceNodalMapping>& grid_nodal_mappings,
                               const CBC_FLUDSCommonData* reversed)
{
  return std::unique_ptr<CBC_FLUDSCommonData>(
    new CBC_FLUDSCommonData(spds, grid_nodal_mappings, reversed));
}

CBC_FLUDSCommonData::CBC_FLUDSCommonData(
  const SPDS& spds,
  const std::vector<CellFaceNodalMapping>& grid_nodal_mappings,
  const CBC_FLUDSCommonData* reversed)
  : FLUDSCommonData(spds, grid_nodal_mappings),
    num_incoming_faces_(0),
    num_outgoing_faces_(0),
    face_offsets_(dynamic_cast<const CBC_SPDS&>(spds).GetCellFaceOffsets())
{
  const auto& grid = *spds.GetGrid();
  const auto& cbc_spds = dynamic_cast<const CBC_SPDS&>(spds);
  const auto& face_orientations = spds.GetCellFaceOrientations();
  const auto& face_neighbors = cbc_spds.GetFaceNeighborInfo();

  const auto num_local_faces = face_offsets_.back();
  std::size_t num_incoming_faces = 0;
  std::size_t num_ordinary_local_faces = 0;
  for (const auto& cell_ptr : grid.GetLocalCells())
  {
    const auto& cell = *cell_ptr;
    num_ordinary_local_faces += cbc_spds.GetLocalSuccessors(cell.local_id).size();
    const auto cell_orientations = face_orientations[cell.local_id];
    const auto& cell_neighbors = face_neighbors[cell.local_id];

    for (std::size_t f = 0; f < cell.faces.size(); ++f)
    {
      const auto& neighbor = cell_neighbors[f];
      if (not neighbor.has_neighbor or neighbor.neighbor_local)
        continue;

      const auto orientation = cell_orientations[f];
      if (orientation == FaceOrientation::INCOMING)
        ++num_incoming_faces;
      else if (orientation == FaceOrientation::OUTGOING)
      {
        ++num_outgoing_faces_;
        ++outgoing_face_counts_by_location_[neighbor.neighbor_partition_id];
      }
    }
  }

  lagged_layout_ = detail::BuildCBCLaggedLayout(cbc_spds, *this);
  if (lagged_layout_.incoming.size() > num_incoming_faces or
      lagged_layout_.outgoing.size() > num_outgoing_faces_)
    throw std::logic_error("CBC delayed faces must be a subset of the nonlocal faces.");

  const auto ordinary_incoming = num_incoming_faces - lagged_layout_.incoming.size();
  if (ordinary_incoming != 0)
    incoming_face_slots_.assign(num_local_faces, INVALID_COMPACT_FACE_INDEX);
  incoming_face_cells_.reserve(ordinary_incoming);
  if (num_outgoing_faces_ != lagged_layout_.outgoing.size())
  {
    outgoing_face_slots_.assign(num_local_faces, INVALID_COMPACT_FACE_INDEX);
    outgoing_peer_indices_.assign(num_local_faces, INVALID_COMPACT_FACE_INDEX);
  }
  if (not lagged_layout_.local.empty() or not lagged_layout_.incoming.empty() or
      not lagged_layout_.outgoing.empty())
  {
    delayed_face_flags_.assign(num_local_faces, 0);
    delayed_incoming_indices_.resize(num_local_faces);
  }
  if (not lagged_layout_.outgoing.empty())
    delayed_outgoing_indices_.resize(num_local_faces);
  for (std::size_t i = 0; i < lagged_layout_.local.size(); ++i)
  {
    const auto& face = lagged_layout_.local[i];
    const auto incoming = face_offsets_[face.cell] + face.face;
    delayed_face_flags_[incoming] = LOCAL_INCOMING;
    delayed_incoming_indices_[incoming] = static_cast<std::uint32_t>(i);
    const auto& producer = grid.GetGlobalCell(face.producer);
    delayed_face_flags_[face_offsets_[producer.local_id] + face.producer_face] = LOCAL_OUTGOING;
  }
  for (std::size_t i = 0; i < lagged_layout_.incoming.size(); ++i)
  {
    const auto& face = lagged_layout_.incoming[i];
    const auto index = face_offsets_[face.cell] + face.face;
    delayed_face_flags_[index] = NONLOCAL_INCOMING;
    delayed_incoming_indices_[index] = static_cast<std::uint32_t>(i);
  }
  delayed_send_swaps_.resize(lagged_layout_.destinations.size());
  for (std::size_t i = 0; i < lagged_layout_.outgoing.size(); ++i)
  {
    const auto& face = lagged_layout_.outgoing[i];
    const auto index = face_offsets_[face.cell] + face.face;
    delayed_face_flags_[index] = NONLOCAL_OUTGOING;
    delayed_outgoing_indices_[index] = static_cast<std::uint32_t>(i);
    const auto& mapping = GetFaceNodalMapping(face.cell, face.face).face_node_mapping_;
    std::vector<bool> visited(face.nodes, false);
    auto& swaps = delayed_send_swaps_[face.peer_index];
    for (std::size_t node = 0; node < face.nodes; ++node)
    {
      if (visited[node])
        continue;
      visited[node] = true;
      for (auto next = static_cast<std::size_t>(mapping[node]); next != node; next = mapping[next])
      {
        if (visited[next])
          throw std::logic_error("CBC delayed node mapping is not a permutation.");
        visited[next] = true;
        swaps.emplace_back(face.node_offset + node, face.node_offset + next);
      }
    }
  }

  // Keep the face traversal order so the floating-point operations stay in the same order.
  if (not delayed_face_flags_.empty())
    for (const auto& cell_ptr : grid.GetLocalCells())
    {
      const auto cell_local_id = static_cast<std::uint32_t>(cell_ptr->local_id);
      for (unsigned int f = 0; f < cell_ptr->faces.size(); ++f)
        if (IsDelayedLocalIncomingFace(cell_local_id, f))
          delayed_incoming_faces_.push_back(
            {GetDelayedLocalFace(cell_local_id, f).node_offset, cell_local_id, f, -1});
        else if (IsDelayedNonlocalIncomingFace(cell_local_id, f))
        {
          const auto& info = GetDelayedNonlocalFaceByLocalFace(cell_local_id, f);
          if (info.peer_index > static_cast<std::size_t>(std::numeric_limits<std::int32_t>::max()))
            throw std::logic_error("CBC delayed source rank index exceeds the 32-bit range.");
          delayed_incoming_faces_.push_back(
            {info.node_offset, cell_local_id, f, static_cast<std::int32_t>(info.peer_index)});
        }
    }

  for (const auto& cell_ptr : grid.GetLocalCells())
  {
    const auto& cell = *cell_ptr;
    const auto face_offset = face_offsets_[cell.local_id];
    const auto cell_orientations = face_orientations[cell.local_id];
    const auto& cell_neighbors = face_neighbors[cell.local_id];
    for (std::size_t f = 0; f < cell.faces.size(); ++f)
    {
      const auto& neighbor = cell_neighbors[f];
      const auto orientation = cell_orientations[f];
      const auto face_index = face_offset + f;
      if (not neighbor.has_neighbor or neighbor.neighbor_local)
        continue;

      if (orientation == FaceOrientation::INCOMING)
      {
        const auto neighbor_location = neighbor.neighbor_partition_id;
        auto& records = incoming_slot_records_by_upstream_location_[neighbor_location];
        if (IsDelayedNonlocalIncomingFace(cell.local_id, static_cast<unsigned int>(f)))
        {
          const auto& info =
            GetDelayedNonlocalFaceByLocalFace(cell.local_id, static_cast<unsigned int>(f));
          records.insert(records.end(), {cell.global_id, f, info.node_offset, 1});
          continue;
        }

        const auto slot = num_incoming_faces_;
        incoming_face_slots_[face_index] = static_cast<std::uint32_t>(slot);
        incoming_face_cells_.push_back(cell.local_id);
        records.push_back(cell.global_id);
        records.push_back(static_cast<std::uint64_t>(f));
        records.push_back(static_cast<std::uint64_t>(slot));
        records.push_back(0);
        ++num_incoming_faces_;
      }
    }
  }

  BuildOrdinaryFaceSlotPlan(cbc_spds, num_ordinary_local_faces, reversed);
}

bool
CBC_FLUDSCommonData::CopyReversedLocalFaceSlots(
  std::span<std::uint32_t> offsets,
  std::span<const FaceOrientation> orientations,
  std::span<const std::uint32_t> reversed_offsets,
  std::span<const FaceOrientation> reversed_orientations)
{
  constexpr auto none = std::numeric_limits<std::uint32_t>::max();
  if (reversed_offsets.size() != offsets.size() or orientations.size() != offsets.size() or
      reversed_orientations.size() != offsets.size())
    return false;
  // Reversal requires equal ordinary face sets as well as opposite orientations.
  std::size_t count = 0, reversed_count = 0;
  for (std::size_t index = 0; index < offsets.size(); ++index)
  {
    const bool ordinary = offsets[index] != none;
    const bool reversed_ordinary = reversed_offsets[index] != none;
    count += ordinary;
    reversed_count += reversed_ordinary;
    const auto direction = orientations[index];
    const auto reversed_direction = reversed_orientations[index];
    const bool opposite =
      (direction == FaceOrientation::INCOMING and
       reversed_direction == FaceOrientation::OUTGOING) or
      (direction == FaceOrientation::OUTGOING and reversed_direction == FaceOrientation::INCOMING);
    if (ordinary and (not reversed_ordinary or not opposite))
      return false;
  }
  if (count != reversed_count)
    return false;
  for (std::size_t index = 0; index < offsets.size(); ++index)
    if (offsets[index] != none)
      offsets[index] = reversed_offsets[index];
  return true;
}

void
CBC_FLUDSCommonData::BuildOrdinaryFaceSlotPlan(const CBC_SPDS& spds,
                                               std::size_t num_ordinary_local_faces,
                                               const CBC_FLUDSCommonData* reversed)
{
  const auto& grid = *spds.GetGrid();
  const auto& order = spds.GetLocalSubgrid();
  const auto& orientations = spds.GetCellFaceOrientations();
  const auto& face_neighbors = spds.GetFaceNeighborInfo();
  std::vector<std::uint32_t> task_by_cell(order.size());
  for (std::uint32_t task = 0; task < order.size(); ++task)
    task_by_cell[order[task]] = task;

  std::vector<detail::CBCOrdinaryFace> faces;
  faces.reserve(num_incoming_faces_ + num_ordinary_local_faces);
  faces.resize(num_incoming_faces_);

  const auto num_faces = face_offsets_.back();
  if (num_faces != 0)
    face_slot_node_offsets_ = std::make_unique_for_overwrite<std::uint32_t[]>(num_faces);
  const std::span offsets(face_slot_node_offsets_.get(), num_faces);
  std::ranges::fill(offsets, INVALID_COMPACT_FACE_INDEX);
  for (const auto cell_id : order)
  {
    const auto& cell = grid.GetLocalCell(cell_id);
    const auto cell_orientations = orientations[cell_id];
    for (unsigned int f = 0; f < cell.faces.size(); ++f)
    {
      const auto index = face_offsets_[cell_id] + f;
      if (not incoming_face_slots_.empty() and
          incoming_face_slots_[index] != INVALID_COMPACT_FACE_INDEX)
      {
        const auto id = incoming_face_slots_[index];
        faces[id] = {
          detail::CBC_NO_FACE,
          task_by_cell[cell_id],
          CheckedOrdinaryFaceNodeCount(GetFaceNodalMapping(cell_id, f).face_node_mapping_.size())};
        offsets[index] = id;
        continue;
      }

      const auto& neighbor = face_neighbors[cell_id][f];
      if (cell_orientations[f] != FaceOrientation::OUTGOING or not neighbor.neighbor_local or
          IsDelayedLocalOutgoingFace(cell_id, f))
        continue;

      const auto reader = neighbor.neighbor_local_id;
      const auto adjacent_face = GetFaceNodalMapping(cell_id, f).associated_face_;
      if (adjacent_face < 0 or
          std::cmp_greater_equal(adjacent_face, face_offsets_[reader + 1] - face_offsets_[reader]))
        throw std::logic_error("CBC ordinary local face has an invalid adjacent face index.");
      const auto id = static_cast<std::uint32_t>(faces.size());
      faces.push_back(
        {task_by_cell[cell_id],
         task_by_cell[reader],
         CheckedOrdinaryFaceNodeCount(GetFaceNodalMapping(cell_id, f).face_node_mapping_.size())});
      offsets[index] = id;
      offsets[face_offsets_[reader] + static_cast<std::uint32_t>(adjacent_face)] = id;
    }
  }

  // Received faces start chains, so a reversed plan applies to local faces only.
  if (reversed != nullptr and reversed->GetSPDS().GetGrid() == spds.GetGrid() and
      num_incoming_faces_ == 0 and reversed->num_incoming_faces_ == 0 and
      CopyReversedLocalFaceSlots(
        offsets,
        orientations.GetAll(),
        std::span(reversed->face_slot_node_offsets_.get(),
                  reversed->face_slot_node_offsets_ ? reversed->face_offsets_.back() : 0),
        reversed->GetSPDS().GetCellFaceOrientations().GetAll()))
  {
    SetTotalOrdinaryFaceSlotNodes(spds, reversed->total_ordinary_face_slot_nodes_);
    return;
  }

  const auto plan =
    detail::BuildCBCIncomingLocalFaceSlotPlan(static_cast<std::uint32_t>(order.size()), faces);
  SetTotalOrdinaryFaceSlotNodes(spds, plan.slot_node_offsets.back());

  const auto slot_offset = [&](std::size_t id)
  { return static_cast<std::uint32_t>(plan.slot_node_offsets[plan.slots[id]]); };
  for (auto& offset : offsets)
    if (offset != INVALID_COMPACT_FACE_INDEX)
      offset = slot_offset(offset);
}

void
CBC_FLUDSCommonData::SetTotalOrdinaryFaceSlotNodes(const CBC_SPDS& spds, std::uint64_t total)
{
  constexpr auto limit = std::numeric_limits<std::uint32_t>::max();
  if (total > limit)
    throw std::length_error("CBC ordering " + std::to_string(spds.GetId()) + " requires " +
                            std::to_string(total) + " ordinary bank nodes. The 32-bit limit is " +
                            std::to_string(limit) + ".");
  total_ordinary_face_slot_nodes_ = static_cast<std::uint32_t>(total);
}

void
CBC_FLUDSCommonData::FinalizeBeta()
{
  std::map<int, std::vector<std::uint64_t>> downstream_slot_records;
  std::map<int, std::array<std::uint64_t, 2>> downstream_counts, upstream_counts;
  std::map<int, std::uint64_t> downstream_slot_limits;
  std::vector<mpi::Request> receives, sends;
  detail::RunSweepSetupCollectively(
    [&]
    {
      if (finalized_)
        throw std::logic_error("CBC FLUDS common data is already final.");
      for (const auto& [location, face_count] : outgoing_face_counts_by_location_)
      {
        if (face_count >
            static_cast<std::size_t>(std::numeric_limits<int>::max()) / FACE_SLOT_RECORD_SIZE)
          throw std::logic_error("CBC face-slot metadata exceeds the MPI count limit.");
        downstream_counts.try_emplace(location);
      }
      for (const auto& [location, records] : incoming_slot_records_by_upstream_location_)
      {
        if (records.size() > static_cast<std::size_t>(std::numeric_limits<int>::max()))
          throw std::logic_error("CBC face-slot metadata exceeds the MPI count limit.");
        upstream_counts[location] = {records.size(), num_incoming_faces_};
      }
      receives.resize(downstream_counts.size());
      sends.resize(upstream_counts.size());
    },
    "CBC");
  ExchangeFaceSlotMessages(
    downstream_counts,
    upstream_counts,
    receives,
    sends,
    [&] { mpi::wait_all(receives); },
    "CBC face-slot count exchange");
  detail::RunSweepSetupCollectively(
    [&]
    {
      for (const auto& [location, counts] : downstream_counts)
      {
        const auto expected =
          outgoing_face_counts_by_location_.at(location) * FACE_SLOT_RECORD_SIZE;
        if (counts[0] != expected)
          throw std::logic_error("CBC face-slot metadata has an invalid count from rank " +
                                 std::to_string(location) + ".");
        downstream_slot_records[location].resize(expected);
        downstream_slot_limits.emplace(location, counts[1]);
      }
    },
    "CBC");

  int invalid_source = -1;
  ExchangeFaceSlotMessages(
    downstream_slot_records,
    incoming_slot_records_by_upstream_location_,
    receives,
    sends,
    [&]
    {
      std::size_t request = 0;
      for (const auto& [location, records] : downstream_slot_records)
      {
        mpi::Status status;
        mpi::wait(receives[request++], status);
        if (status.count<std::uint64_t>() != static_cast<int>(records.size()))
          invalid_source = location;
      }
    },
    "CBC face-slot exchange");
  detail::RunSweepSetupCollectively(
    [&]
    {
      if (invalid_source >= 0)
        throw std::logic_error("CBC face-slot receive has an invalid count from rank " +
                               std::to_string(invalid_source) + ".");
      InitializeBetaElements(downstream_slot_records, downstream_slot_limits);
    },
    "CBC");
}

void
CBC_FLUDSCommonData::InitializeBetaElements(
  const std::map<int, std::vector<std::uint64_t>>& downstream_slot_records,
  const std::map<int, std::uint64_t>& downstream_slot_limits)
{
  if (finalized_)
    throw std::logic_error("CBC FLUDS common data has already been finalized");
  const auto& grid = *spds_.GetGrid();
  const auto& face_orientations = spds_.GetCellFaceOrientations();
  const auto& face_neighbors = dynamic_cast<const CBC_SPDS&>(spds_).GetFaceNeighborInfo();
  boost::unordered_flat_map<int, std::size_t> outgoing_peer_index_by_location;
  const auto& location_successors = spds_.GetLocationSuccessors();
  outgoing_peer_index_by_location.reserve(location_successors.size());
  for (std::size_t i = 0; i < location_successors.size(); ++i)
    outgoing_peer_index_by_location.emplace(location_successors[i], i);

  boost::unordered_flat_map<CellFaceKey, RemoteFaceSlot, std::hash<CellFaceKey>>
    downstream_slot_by_face;
  downstream_slot_by_face.reserve(num_outgoing_faces_);
  for (const auto& cell_ptr : grid.GetLocalCells())
  {
    const auto& cell = *cell_ptr;
    const auto cell_orientations = face_orientations[cell.local_id];
    const auto& cell_neighbors = face_neighbors[cell.local_id];
    for (std::size_t f = 0; f < cell.faces.size(); ++f)
    {
      const auto& face = cell.faces[f];
      if (cell_orientations[f] != FaceOrientation::OUTGOING or not cell_neighbors[f].has_neighbor or
          cell_neighbors[f].neighbor_local)
        continue;
      const auto& mapping = GetFaceNodalMapping(cell.local_id, static_cast<unsigned int>(f));
      const CellFaceKey key{face.neighbor_id, static_cast<unsigned int>(mapping.associated_face_)};
      const auto [entry, inserted] = downstream_slot_by_face.try_emplace(key);
      if (not inserted)
        throw std::logic_error("CBC outgoing faces have a repeated receiving endpoint.");
      if (IsDelayedNonlocalOutgoingFace(cell.local_id, static_cast<unsigned int>(f)))
      {
        entry->second.delayed = true;
        entry->second.delayed_offset =
          GetDelayedNonlocalOutgoingFace(cell.local_id, static_cast<unsigned int>(f)).node_offset;
      }
    }
  }
  if (downstream_slot_records.size() != outgoing_face_counts_by_location_.size())
    throw std::logic_error("CBC face-slot metadata has missing or unexpected locations");
  for (const auto& [location, records] : downstream_slot_records)
  {
    const auto expected = outgoing_face_counts_by_location_.find(location);
    if (expected == outgoing_face_counts_by_location_.end() or
        records.size() % FACE_SLOT_RECORD_SIZE != 0 or
        records.size() / FACE_SLOT_RECORD_SIZE != expected->second)
      throw std::logic_error("CBC face-slot metadata has an invalid record count");
    const auto limit = downstream_slot_limits.find(location);
    if (limit == downstream_slot_limits.end() or limit->second > INVALID_COMPACT_FACE_INDEX)
      throw std::logic_error("CBC face-slot metadata has an invalid receiver slot limit.");
    boost::unordered_flat_set<std::uint64_t> ordinary_slots;
    for (std::size_t i = 0; i < records.size(); i += FACE_SLOT_RECORD_SIZE)
    {
      if (std::cmp_greater(records[i + 1], std::numeric_limits<unsigned int>::max()) or
          records[i + 3] > 1 or (records[i + 3] == 0 and records[i + 2] >= limit->second))
        throw std::logic_error("CBC face-slot record has an invalid face, slot or delayed flag");
      const CellFaceKey key{records[i], static_cast<unsigned int>(records[i + 1])};
      const auto entry = downstream_slot_by_face.find(key);
      if (entry == downstream_slot_by_face.end())
        throw std::logic_error("CBC received a face-slot record for an unexpected cell or face.");
      const auto& receiving_cell = grid.GetGlobalCell(key.cell_global_id);
      if (receiving_cell.partition_id != location or key.face_id >= receiving_cell.faces.size())
        throw std::logic_error("CBC face-slot record has an invalid source or face index");
      if ((records[i + 3] != 0) != entry->second.delayed or
          (entry->second.delayed and records[i + 2] != entry->second.delayed_offset))
        throw std::logic_error("CBC peers have different lagged face layouts.");
      if (entry->second.slot != INVALID_FACE_SLOT)
        throw std::logic_error("CBC face-slot record has a duplicate receiving endpoint");
      if (not entry->second.delayed and not ordinary_slots.insert(records[i + 2]).second)
        throw std::logic_error("CBC face-slot metadata repeats an ordinary receive slot.");
      entry->second.slot = static_cast<std::size_t>(records[i + 2]);
    }
  }
  for (const auto& [key, slot] : downstream_slot_by_face)
    if (slot.slot == INVALID_FACE_SLOT)
      throw std::logic_error("CBC face-slot metadata is missing a receiving endpoint");

  for (const auto& cell_ptr : grid.GetLocalCells())
  {
    const auto& cell = *cell_ptr;
    const auto face_offset = face_offsets_[cell.local_id];
    const auto cell_orientations = face_orientations[cell.local_id];
    const auto& cell_neighbors = face_neighbors[cell.local_id];
    for (std::size_t f = 0; f < cell.faces.size(); ++f)
    {
      const auto& face = cell.faces[f];
      const auto& neighbor = cell_neighbors[f];
      if (cell_orientations[f] != FaceOrientation::OUTGOING or not neighbor.has_neighbor or
          neighbor.neighbor_local)
        continue;

      const auto& face_nodal_mapping =
        GetFaceNodalMapping(cell.local_id, static_cast<unsigned int>(f));
      const CellFaceKey key{face.neighbor_id,
                            static_cast<unsigned int>(face_nodal_mapping.associated_face_)};
      const auto& remote_slot = downstream_slot_by_face.at(key);

      const auto face_index = face_offset + f;
      const auto neighbor_location = neighbor.neighbor_partition_id;
      if (remote_slot.delayed)
        continue;
      const auto peer_index = outgoing_peer_index_by_location.at(neighbor_location);
      outgoing_face_slots_[face_index] = static_cast<std::uint32_t>(remote_slot.slot);
      outgoing_peer_indices_[face_index] = static_cast<std::uint32_t>(peer_index);
    }
  }
  incoming_slot_records_by_upstream_location_.clear();
  outgoing_face_counts_by_location_.clear();
  finalized_ = true;
}

const CBC_FLUDSCommonData::LaggedFace&
CBC_FLUDSCommonData::GetDelayedNonlocalOutgoingFace(std::uint32_t cell, unsigned int face) const
{
  return lagged_layout_.outgoing[delayed_outgoing_indices_[face_offsets_[cell] + face]];
}

std::uint32_t
CBC_FLUDSCommonData::IncomingFaceCell(std::size_t incoming_face_slot) const
{
  CheckFinalized();
  return incoming_face_cells_[incoming_face_slot];
}

std::uint64_t
CBC_FLUDSCommonData::GetDelayedLayoutIdentifier(const std::size_t angles,
                                                const std::size_t groups) const
{
  return detail::HashCBCLaggedLayout(
    dynamic_cast<const CBC_SPDS&>(GetSPDS()), lagged_layout_, angles, groups);
}

} // namespace opensn
