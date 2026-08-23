// SPDX-FileCopyrightText: 2024 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep/fluds/cbc_fluds_common_data.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep/fluds/cbc_layout_hash.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep/spds/cbc.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep/fluds/cbc_slot_planner.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep/spds/spds.h"
#include "framework/mesh/mesh/cell.h"
#include "framework/mesh/mesh/mesh.h"
#include "framework/runtime.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep/sweep_setup_error.h"
#include <boost/unordered/unordered_flat_map.hpp>
#include <algorithm>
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

// Four uint64_t fields for the downwind cell ID, face index, slot or node offset, and delayed flag.
constexpr std::size_t FACE_SLOT_RECORD_SIZE = 4;
// MPI guarantees this setup tag. FinalizeBeta finishes both request lists before the next SPDS
// uses the tag. Sweep messages use a separate communicator.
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

} // namespace

std::unique_ptr<CBC_FLUDSCommonData>
CBC_FLUDSCommonData::MakeAlpha(const SPDS& spds,
                               const std::vector<CellFaceNodalMapping>& grid_nodal_mappings)
{
  return std::unique_ptr<CBC_FLUDSCommonData>(new CBC_FLUDSCommonData(spds, grid_nodal_mappings));
}

CBC_FLUDSCommonData::CBC_FLUDSCommonData(
  const SPDS& spds, const std::vector<CellFaceNodalMapping>& grid_nodal_mappings)
  : FLUDSCommonData(spds, grid_nodal_mappings),
    num_incoming_faces_(0),
    num_outgoing_faces_(0),
    face_offsets_(dynamic_cast<const CBC_SPDS&>(spds).GetCellFaceOffsets())
{
  const auto& grid = *spds.GetGrid();
  const auto& cbc_spds = dynamic_cast<const CBC_SPDS&>(spds);
  const auto& face_orientations = spds.GetCellFaceOrientations();

  const auto num_local_faces = face_offsets_.back();
  std::size_t num_incoming_faces = 0;
  std::size_t num_ordinary_local_faces = 0;
  for (const auto& cell_ptr : grid.GetLocalCells())
  {
    const auto& cell = *cell_ptr;
    num_ordinary_local_faces += cbc_spds.GetLocalSuccessors(cell.local_id).size();
    const auto cell_orientations = face_orientations[cell.local_id];

    for (std::size_t f = 0; f < cell.faces.size(); ++f)
    {
      const auto& face = cell.faces[f];
      if ((not face.has_neighbor) or (face.IsNeighborLocal(&grid)))
        continue;

      const auto orientation = cell_orientations[f];
      if (orientation == FaceOrientation::INCOMING)
        ++num_incoming_faces;
      else if (orientation == FaceOrientation::OUTGOING)
      {
        ++num_outgoing_faces_;
        ++outgoing_face_counts_by_location_[face.GetNeighborPartitionID(&grid)];
      }
    }
  }

  if (num_incoming_faces != 0)
    incoming_face_slots_.assign(num_local_faces, INVALID_COMPACT_FACE_INDEX);
  incoming_face_cells_.reserve(num_incoming_faces);
  if (num_outgoing_faces_ != 0)
  {
    outgoing_face_slots_.assign(num_local_faces, INVALID_COMPACT_FACE_INDEX);
    outgoing_peer_indices_.assign(num_local_faces, INVALID_COMPACT_FACE_INDEX);
  }
  lagged_layout_ = BuildLaggedLayout(cbc_spds);
  if (not lagged_layout_.local.empty() or not lagged_layout_.incoming.empty() or
      not lagged_layout_.outgoing.empty())
  {
    delayed_face_flags_.assign(num_local_faces, 0);
    delayed_incoming_indices_.resize(num_local_faces);
  }
  if (not lagged_layout_.outgoing.empty())
    delayed_outgoing_indices_.resize(num_local_faces);
  for (const auto& face : lagged_layout_.local)
  {
    const auto incoming = face_offsets_[face.cell] + face.face;
    delayed_face_flags_[incoming] = LOCAL_INCOMING;
    delayed_incoming_indices_[incoming] = static_cast<std::uint32_t>(delayed_local_faces_.size());
    delayed_local_faces_.push_back({face.node_offset, face.nodes});
    const auto& producer = grid.GetGlobalCell(face.producer);
    delayed_face_flags_[face_offsets_[producer.local_id] + face.producer_face] = LOCAL_OUTGOING;
  }
  for (const auto& face : lagged_layout_.incoming)
  {
    const auto index = face_offsets_[face.cell] + face.face;
    delayed_face_flags_[index] = NONLOCAL_INCOMING;
    delayed_incoming_indices_[index] =
      static_cast<std::uint32_t>(delayed_nonlocal_face_info_by_slot_.size());
    delayed_nonlocal_face_info_by_slot_.push_back({face.peer_index, face.node_offset, face.nodes});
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

  for (const auto& cell_ptr : grid.GetLocalCells())
  {
    const auto& cell = *cell_ptr;
    const auto face_offset = face_offsets_[cell.local_id];
    const auto cell_orientations = face_orientations[cell.local_id];
    for (std::size_t f = 0; f < cell.faces.size(); ++f)
    {
      const auto& face = cell.faces[f];
      const auto orientation = cell_orientations[f];
      const auto face_index = face_offset + f;
      if (not face.has_neighbor or face.IsNeighborLocal(&grid))
        continue;

      if (orientation == FaceOrientation::INCOMING)
      {
        const auto neighbor_location = face.GetNeighborPartitionID(&grid);
        auto& records = incoming_slot_records_by_upstream_location_[neighbor_location];
        if (IsDelayedNonlocalIncomingFace(cell.local_id, static_cast<unsigned int>(f)))
        {
          const auto& info =
            GetDelayedNonlocalFaceByLocalFace(cell.local_id, static_cast<unsigned int>(f));
          records.insert(records.end(), {cell.global_id, f, info.slot_address, 1});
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

  BuildOrdinaryFaceSlotPlan(cbc_spds, num_ordinary_local_faces);
}

void
CBC_FLUDSCommonData::BuildOrdinaryFaceSlotPlan(const CBC_SPDS& spds,
                                               std::size_t num_ordinary_local_faces)
{
  const auto& grid = *spds.GetGrid();
  const auto& order = spds.GetLocalSubgrid();
  const auto& orientations = spds.GetCellFaceOrientations();
  std::vector<std::uint32_t> task_by_cell(order.size());
  for (std::uint32_t task = 0; task < order.size(); ++task)
    task_by_cell[order[task]] = task;

  std::vector<detail::CBCOrdinaryFace> faces;
  faces.reserve(num_incoming_faces_ + num_ordinary_local_faces);
  faces.resize(num_incoming_faces_);

  // Number local outgoing faces in sweep order.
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
      const auto& face = cell.faces[f];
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

      if (cell_orientations[f] != FaceOrientation::OUTGOING or not face.has_neighbor or
          not face.IsNeighborLocal(&grid) or IsDelayedLocalOutgoingFace(cell_id, f))
        continue;

      const auto reader = face.GetNeighborLocalID(&grid);
      const auto adjacent_face = GetFaceNodalMapping(cell_id, f).associated_face_;
      if (adjacent_face < 0 or
          std::cmp_greater_equal(adjacent_face, face_offsets_[reader + 1] - face_offsets_[reader]))
        throw std::logic_error("CBC ordinary local face has an invalid adjacent face index.");
      const auto id = static_cast<std::uint32_t>(faces.size());
      faces.push_back({task_by_cell[cell_id],
                       task_by_cell[reader],
                       CheckedOrdinaryFaceNodeCount(face.vertex_ids.size())});
      offsets[index] = id;
      offsets[face_offsets_[reader] + static_cast<std::uint32_t>(adjacent_face)] = id;
    }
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
        downstream_slot_records[location].resize(face_count * FACE_SLOT_RECORD_SIZE);
      }
      for (const auto& [location, records] : incoming_slot_records_by_upstream_location_)
        if (records.size() > static_cast<std::size_t>(std::numeric_limits<int>::max()))
          throw std::logic_error("CBC face-slot metadata exceeds the MPI count limit.");
      receives.resize(downstream_slot_records.size());
      sends.resize(incoming_slot_records_by_upstream_location_.size());
    },
    "CBC");
  int invalid_source = -1;
  detail::RunSweepCollectiveSequence(
    [&]
    {
      std::size_t request = 0;
      for (auto& [location, records] : downstream_slot_records)
        receives[request++] =
          mpi_comm.irecv(location, FACE_SLOT_TAG, records.data(), static_cast<int>(records.size()));
      request = 0;
      for (auto& [location, records] : incoming_slot_records_by_upstream_location_)
        sends[request++] =
          mpi_comm.isend(location, FACE_SLOT_TAG, records.data(), static_cast<int>(records.size()));
      request = 0;
      for (const auto& [location, records] : downstream_slot_records)
      {
        mpi::Status status;
        mpi::wait(receives[request++], status);
        if (status.count<std::uint64_t>() != static_cast<int>(records.size()))
          invalid_source = location;
      }
      mpi::wait_all(sends);
    },
    "CBC face-slot exchange");
  detail::RunSweepSetupCollectively(
    [&]
    {
      if (invalid_source >= 0)
        throw std::logic_error("CBC face-slot receive has an invalid count from rank " +
                               std::to_string(invalid_source) + ".");
      InitializeBetaElements(downstream_slot_records);
    },
    "CBC");
}

void
CBC_FLUDSCommonData::InitializeBetaElements(
  const std::map<int, std::vector<std::uint64_t>>& downstream_slot_records)
{
  if (finalized_)
    throw std::logic_error("CBC FLUDS common data has already been finalized");
  const auto& grid = *spds_.GetGrid();
  const auto& face_orientations = spds_.GetCellFaceOrientations();
  boost::unordered_flat_map<int, std::size_t> outgoing_peer_index_by_location;
  const auto& location_successors = spds_.GetLocationSuccessors();
  outgoing_peer_index_by_location.reserve(location_successors.size());
  for (std::size_t i = 0; i < location_successors.size(); ++i)
    outgoing_peer_index_by_location.emplace(location_successors[i], i);

  boost::unordered_flat_map<CellFaceKey, RemoteFaceSlot, std::hash<CellFaceKey>>
    downstream_slot_by_face;
  downstream_slot_by_face.reserve(num_outgoing_faces_);
  // Use the invalid slot value to detect duplicate endpoints.
  for (const auto& cell_ptr : grid.GetLocalCells())
  {
    const auto& cell = *cell_ptr;
    const auto cell_orientations = face_orientations[cell.local_id];
    for (std::size_t f = 0; f < cell.faces.size(); ++f)
    {
      const auto& face = cell.faces[f];
      if (not face.has_neighbor or face.IsNeighborLocal(&grid) or
          cell_orientations[f] != FaceOrientation::OUTGOING)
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
    for (std::size_t i = 0; i < records.size(); i += FACE_SLOT_RECORD_SIZE)
    {
      if (std::cmp_greater(records[i + 1], std::numeric_limits<unsigned int>::max()) or
          records[i + 3] > 1 or
          (records[i + 3] == 0 and records[i + 2] >= INVALID_COMPACT_FACE_INDEX))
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
    for (std::size_t f = 0; f < cell.faces.size(); ++f)
    {
      const auto& face = cell.faces[f];
      if ((not face.has_neighbor) or (face.IsNeighborLocal(&grid)))
        continue;

      if (cell_orientations[f] != FaceOrientation::OUTGOING)
        continue;

      const auto& face_nodal_mapping =
        GetFaceNodalMapping(cell.local_id, static_cast<unsigned int>(f));
      const CellFaceKey key{face.neighbor_id,
                            static_cast<unsigned int>(face_nodal_mapping.associated_face_)};
      const auto& remote_slot = downstream_slot_by_face.at(key);

      const auto face_index = face_offset + f;
      const auto neighbor_location = face.GetNeighborPartitionID(&grid);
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

bool
CBC_FLUDSCommonData::IsDelayedLocalIncomingFace(std::uint32_t cell_local_id,
                                                unsigned int face_id) const
{
  return not delayed_face_flags_.empty() and
         (delayed_face_flags_[face_offsets_[cell_local_id] + face_id] & LOCAL_INCOMING);
}

bool
CBC_FLUDSCommonData::IsDelayedLocalOutgoingFace(std::uint32_t cell_local_id,
                                                unsigned int face_id) const
{
  return not delayed_face_flags_.empty() and
         (delayed_face_flags_[face_offsets_[cell_local_id] + face_id] & LOCAL_OUTGOING);
}

bool
CBC_FLUDSCommonData::IsDelayedNonlocalIncomingFace(std::uint32_t cell_local_id,
                                                   unsigned int face_id) const
{
  return not delayed_face_flags_.empty() and
         (delayed_face_flags_[face_offsets_[cell_local_id] + face_id] & NONLOCAL_INCOMING);
}

bool
CBC_FLUDSCommonData::IsDelayedNonlocalOutgoingFace(std::uint32_t cell_local_id,
                                                   unsigned int face_id) const
{
  return not delayed_face_flags_.empty() and
         (delayed_face_flags_[face_offsets_[cell_local_id] + face_id] & NONLOCAL_OUTGOING);
}

const CBC_FLUDSCommonData::DelayedLocalFaceInfo&
CBC_FLUDSCommonData::GetDelayedLocalFace(std::uint32_t cell_local_id, unsigned int face_id) const
{
  return delayed_local_faces_[delayed_incoming_indices_[face_offsets_[cell_local_id] + face_id]];
}

const CBC_FLUDSCommonData::DelayedNonlocalFaceInfo&
CBC_FLUDSCommonData::GetDelayedNonlocalFaceByLocalFace(std::uint32_t cell_local_id,
                                                       unsigned int face_id) const
{
  return GetDelayedNonlocalFaceBySlot(
    delayed_incoming_indices_[face_offsets_[cell_local_id] + face_id]);
}

const CBC_FLUDSCommonData::DelayedNonlocalFaceInfo&
CBC_FLUDSCommonData::GetDelayedNonlocalFaceBySlot(std::size_t delayed_face_slot) const
{
  return delayed_nonlocal_face_info_by_slot_[delayed_face_slot];
}

const CBC_FLUDSCommonData::LaggedFace&
CBC_FLUDSCommonData::GetDelayedNonlocalOutgoingFace(std::uint32_t cell, unsigned int face) const
{
  return lagged_layout_.outgoing[delayed_outgoing_indices_[face_offsets_[cell] + face]];
}

std::size_t
CBC_FLUDSCommonData::IncomingFaceSlot(std::uint32_t cell_local_id, unsigned int face_id) const
{
  CheckFinalized();
  if (incoming_face_slots_.empty())
    return INVALID_FACE_SLOT;
  const auto index = incoming_face_slots_[face_offsets_[cell_local_id] + face_id];
  return index == INVALID_COMPACT_FACE_INDEX ? INVALID_FACE_SLOT : index;
}

std::size_t
CBC_FLUDSCommonData::OutgoingFaceSlot(std::uint32_t cell_local_id, unsigned int face_id) const
{
  CheckFinalized();
  if (outgoing_face_slots_.empty())
    return INVALID_FACE_SLOT;
  const auto index = outgoing_face_slots_[face_offsets_[cell_local_id] + face_id];
  return index == INVALID_COMPACT_FACE_INDEX ? INVALID_FACE_SLOT : index;
}

std::size_t
CBC_FLUDSCommonData::OutgoingPeerIndex(std::uint32_t cell_local_id, unsigned int face_id) const
{
  CheckFinalized();
  if (outgoing_peer_indices_.empty())
    return INVALID_PEER_INDEX;
  const auto index = outgoing_peer_indices_[face_offsets_[cell_local_id] + face_id];
  return index == INVALID_COMPACT_FACE_INDEX ? INVALID_PEER_INDEX : index;
}

std::uint32_t
CBC_FLUDSCommonData::IncomingFaceCell(std::size_t incoming_face_slot) const
{
  CheckFinalized();
  return incoming_face_cells_[incoming_face_slot];
}

namespace
{

void
AddNodes(std::size_t& count, const std::size_t nodes)
{
  if (nodes > std::numeric_limits<std::size_t>::max() - count)
    throw std::length_error("CBC lagged layout exceeds the node count limit.");
  count += nodes;
}

void
SetPeerOffsets(std::vector<CBC_FLUDSCommonData::LaggedFace>& faces,
               std::vector<CBC_FLUDSCommonData::LaggedPeer>& peers)
{
  std::ranges::sort(faces,
                    {},
                    [](const auto& face)
                    { return std::tie(face.peer, face.consumer, face.consumer_face); });
  for (auto& face : faces)
  {
    if (peers.empty() or peers.back().rank != face.peer)
      peers.push_back({face.peer, 0});
    face.peer_index = peers.size() - 1;
    face.node_offset = peers.back().nodes;
    AddNodes(peers.back().nodes, face.nodes);
  }
}

} // namespace

CBC_FLUDSCommonData::LaggedLayout
CBC_FLUDSCommonData::BuildLaggedLayout(const CBC_SPDS& spds) const
{
  LaggedLayout layout;
  if (spds.GetLocalSweepFAS().empty() and spds.GetRemoteCycleFaces().empty())
    return layout;
  const auto& grid = *spds.GetGrid();
  const auto& orientations = spds.GetCellFaceOrientations();
  for (const auto& cell : grid.GetLocalCells())
  {
    for (unsigned int f = 0; f < cell->faces.size(); ++f)
    {
      const auto& face = cell->faces[f];
      const auto orientation = orientations[cell->local_id][f];
      if (not face.has_neighbor or orientation == FaceOrientation::PARALLEL)
        continue;
      const bool outgoing = orientation == FaceOrientation::OUTGOING;
      const auto& neighbor = grid.GetGlobalCell(face.neighbor_id);
      const bool local = face.IsNeighborLocal(&grid);
      if (local)
      {
        if (outgoing or not spds.IsDelayedLocalDependency(neighbor.local_id, cell->local_id))
          continue;
      }
      else if (not spds.IsDelayedRemoteFace(cell->local_id, f))
        continue;

      const auto& mapping = GetFaceNodalMapping(cell->local_id, f);
      if (mapping.associated_face_ < 0 or
          std::cmp_greater_equal(mapping.associated_face_, neighbor.faces.size()))
        throw std::logic_error("CBC lagged face has an invalid neighbor face.");
      const auto other_face = static_cast<unsigned int>(mapping.associated_face_);
      const auto& other_vertices = neighbor.faces[other_face].vertex_ids;
      const auto nodes = face.vertex_ids.size();
      if (nodes == 0 or nodes != other_vertices.size() or
          nodes != mapping.face_node_mapping_.size())
        throw std::logic_error("CBC lagged face node counts differ.");
      for (std::size_t n = 0; n < nodes; ++n)
      {
        const auto mapped = mapping.face_node_mapping_[n];
        if (mapped < 0 or std::cmp_greater_equal(mapped, nodes) or
            other_vertices[mapped] != face.vertex_ids[n])
          throw std::logic_error("CBC lagged face vertex IDs differ.");
      }
      auto& bank = local ? layout.local : outgoing ? layout.outgoing : layout.incoming;
      bank.push_back({outgoing ? cell->global_id : neighbor.global_id,
                      outgoing ? neighbor.global_id : cell->global_id,
                      outgoing ? f : other_face,
                      outgoing ? other_face : f,
                      static_cast<std::uint32_t>(cell->local_id),
                      f,
                      neighbor.partition_id,
                      nodes});
    }
  }
  std::ranges::sort(
    layout.local, {}, [](const auto& face) { return std::tie(face.consumer, face.consumer_face); });
  for (auto& face : layout.local)
  {
    face.node_offset = layout.local_nodes;
    AddNodes(layout.local_nodes, face.nodes);
  }
  SetPeerOffsets(layout.incoming, layout.sources);
  SetPeerOffsets(layout.outgoing, layout.destinations);
  return layout;
}

std::uint64_t
CBC_FLUDSCommonData::GetDelayedLayoutIdentifier(const std::size_t angles,
                                                const std::size_t groups) const
{
  detail::CBCLayoutHash hash;
  hash.Add(1); // CBC layout version.
  hash.Add(angles);
  hash.Add(groups);
  const auto& grid = *GetSPDS().GetGrid();
  std::size_t logical_offset = 0;
  const auto add_faces = [&](const std::vector<LaggedFace>& faces, bool local)
  {
    hash.Add(faces.size());
    for (const auto& face : faces)
    {
      hash.Add(face.producer);
      hash.Add(face.producer_face);
      hash.Add(face.consumer);
      hash.Add(face.consumer_face);
      hash.Add(face.nodes);
      const auto& cell = grid.GetGlobalCell(local ? face.producer : face.consumer);
      const auto& vertices = cell.faces[local ? face.producer_face : face.consumer_face].vertex_ids;
      for (const auto vertex : vertices)
      {
        hash.Add(vertex);
        hash.Add(logical_offset);
        logical_offset += angles * groups;
      }
    }
  };
  add_faces(lagged_layout_.local, true);
  add_faces(lagged_layout_.incoming, false);
  return hash.Get();
}

} // namespace opensn
