// SPDX-FileCopyrightText: 2025 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep/fluds/cbcd_fluds_common_data.h"
#include "framework/utils/error.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep/fluds/cbcd_face_rows.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep/fluds/cbcd_face_slot_plan.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep/spds/cbc.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep/fluds/cbc_slot_planner.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep/spds/spds.h"
#include "modules/linear_boltzmann_solvers/lbs_problem/lbs_problem.h"
#include "framework/math/spatial_discretization/spatial_discretization.h"
#include "framework/mesh/mesh/mesh.h"
#include <algorithm>
#include <cstddef>
#include <limits>
#include <stdexcept>
#include <string>
#include <tuple>
#include <unordered_map>
#include <utility>

namespace opensn
{

CBCD_FaceNodeLayout::CBCD_FaceNodeLayout(const CBC_SPDS& spds,
                                         const std::vector<CellFaceNodalMapping>& mappings,
                                         const SpatialDiscretization& sdm)
  : grid(spds.GetGrid().get())
{
  using namespace cbcd_rows;
  static_assert(LBSProblem::max_dofs_gpu <= positions_per_word);
  const auto& offsets = spds.GetCellFaceOffsets();
  const auto cells = grid->GetLocalCellCount();
  OpenSnLogicalErrorIf(mappings.size() != cells,
                       "Device CBC: the face mappings do not cover the local cells.");
  if (cells == 0)
    return;

  const auto width = offsets[1];
  if (std::ranges::all_of(grid->GetLocalCells(),
                          [width](const auto& cell) { return cell->faces.size() == width; }))
    faces_per_cell = width;
  const auto prefix = faces_per_cell == 0 ? cells : 0;
  if (prefix > std::numeric_limits<std::size_t>::max() - offsets.back())
    throw std::length_error("Device CBC: the permutation table exceeds its size limit.");
  std::vector<Word> words(prefix + offsets.back());
  for (const auto& cell : grid->GetLocalCells())
  {
    const auto c = cell->local_id;
    OpenSnLogicalErrorIf(mappings[c].size() != cell->faces.size(),
                         "Device CBC: invalid face mapping count on cell " +
                           std::to_string(cell->global_id) + ".");
    if (prefix != 0)
      words[c] = offsets[c];
    const auto& mapping = sdm.GetCellMapping(*cell);
    for (std::size_t f = 0; f < cell->faces.size(); ++f)
    {
      const auto nodes = mapping.GetNumFaceNodes(f);
      const auto& positions = mappings[c][f].face_node_mapping_;
      const bool neighbor = cell->faces[f].has_neighbor;
      words[prefix + offsets[c] + f] =
        PackFacePermutation(nodes, neighbor, positions, cell->global_id, f);
    }
  }
  table = crb::DeviceMemory<Word>(words.size());
  crb::copy(table, words, words.size());
}

std::size_t
CBCD_FLUDSCommonData::BuildLocalFaceSlots(const CBC_SPDS& spds,
                                          std::vector<std::uint32_t>& slot_offsets,
                                          const LocalFaceSlots* reversed) const
{
  const auto& grid = *spds.GetGrid();
  const auto& order = spds.GetLocalSubgrid();
  const auto& face_offsets = spds.GetCellFaceOffsets();
  const auto& orientations = spds.GetCellFaceOrientations();
  std::vector<std::uint32_t> task_by_cell(order.size());
  for (std::uint32_t task = 0; task < order.size(); ++task)
    task_by_cell[order[task]] = task;

  std::vector<detail::CBCOrdinaryFace> faces;
  slot_offsets.assign(face_offsets.back(), INVALID_LOCAL_SLOT);
  for (const auto cell_id : order)
  {
    const auto& cell = grid.GetLocalCell(cell_id);
    for (unsigned int f = 0; f < cell.faces.size(); ++f)
    {
      const auto& face = cell.faces[f];
      if (orientations[cell_id][f] != FaceOrientation::OUTGOING or not face.has_neighbor or
          not face.IsNeighborLocal(&grid))
        continue;
      const auto reader = face.GetNeighborLocalID(&grid);
      if (spds.IsDelayedLocalDependency(cell_id, reader))
        continue;

      const auto& mapping = GetFaceNodalMapping(cell_id, f);
      const auto adjacent = mapping.associated_face_;
      OpenSnLogicalErrorIf(adjacent < 0 or static_cast<std::uint32_t>(adjacent) >=
                                             face_offsets[reader + 1] - face_offsets[reader],
                           "Device CBC: face " + std::to_string(f) + " of local cell " +
                             std::to_string(cell_id) + " has the invalid neighbor face " +
                             std::to_string(adjacent) + ".");
      const auto nodes = face.vertex_ids.size();
      OpenSnLogicalErrorIf(nodes == 0 or nodes > std::numeric_limits<std::uint16_t>::max() or
                             nodes != mapping.face_node_mapping_.size(),
                           "Device CBC: face " + std::to_string(f) + " of local cell " +
                             std::to_string(cell_id) + " has the invalid node count " +
                             std::to_string(nodes) + ".");
      const auto id = static_cast<std::uint32_t>(faces.size());
      faces.push_back(
        {task_by_cell[cell_id], task_by_cell[reader], static_cast<std::uint16_t>(nodes)});
      slot_offsets[face_offsets[cell_id] + f] = id;
      slot_offsets[face_offsets[reader] + static_cast<std::uint32_t>(adjacent)] = id;
    }
  }

  if (reversed != nullptr and reversed->spds != nullptr and
      CBC_FLUDSCommonData::CopyReversedLocalFaceSlots(
        slot_offsets,
        orientations.GetAll(),
        reversed->offsets,
        reversed->spds->GetCellFaceOrientations().GetAll()))
    return reversed->nodes;

  const auto plan =
    detail::BuildCBCIncomingLocalFaceSlotPlan(static_cast<std::uint32_t>(order.size()), faces);
  const auto nodes = plan.slot_node_offsets.back();
  if (nodes > INVALID_LOCAL_SLOT)
    throw std::length_error("Device CBC: local face slot nodes exceed their 32-bit offset range.");
  for (auto& offset : slot_offsets)
    if (offset != INVALID_LOCAL_SLOT)
      offset = static_cast<std::uint32_t>(plan.slot_node_offsets[plan.slots[offset]]);
  return nodes;
}

CBCD_FLUDSCommonData::CBCD_FLUDSCommonData(
  const SPDS& spds,
  const std::vector<CellFaceNodalMapping>& grid_nodal_mappings,
  const SpatialDiscretization& sdm,
  const SPDSFaceNeighborInfoVec& neighbors,
  LocalFaceSlots* local_slots,
  std::shared_ptr<const CBCD_FaceNodeLayout> mesh_layout)
  : FLUDSCommonData(spds, grid_nodal_mappings),
    mesh_layout_(std::move(mesh_layout)),
    layout_(std::make_shared<Layout>(
      *this, dynamic_cast<const CBC_SPDS&>(spds), sdm, neighbors, local_slots))
{
}

struct CBCD_FLUDSCommonData::Layout::ClassifiedFaces
{
  // Both peers order shared faces by the downwind cell's global ID and face index.
  struct PeerFace
  {
    std::tuple<std::uint32_t, std::uint64_t, unsigned int> key;
    std::uint32_t face_index;
  };
  std::vector<detail::CBCDReceiveFace> receives;
  std::vector<PeerFace> incoming;
  std::vector<PeerFace> outgoing;
};

CBCD_FLUDSCommonData::Layout::Layout(const CBCD_FLUDSCommonData& common,
                                     const CBC_SPDS& cbc_spds,
                                     const SpatialDiscretization& sdm,
                                     const SPDSFaceNeighborInfoVec& neighbors,
                                     LocalFaceSlots* local_slots)
{
  const Mesh& grid = *cbc_spds.GetGrid();
  OpenSnLogicalErrorIf(common.mesh_layout_->grid != &grid,
                       "Device CBC: the face permutations belong to a different grid.");
  lagged_layout_ = detail::BuildCBCLaggedLayout(cbc_spds, common);

  std::vector<cbcd_rows::Word> face_rows(cbc_spds.GetCellFaceOffsets().back());
  auto faces = ClassifyFaces(cbc_spds, sdm, neighbors, common.grid_nodal_mappings_, face_rows);
  const auto& receives = faces.receives;
  const auto& face_orientations = cbc_spds.GetCellFaceOrientations();
  using cbcd_rows::FaceKind;
  const auto PlaceOrdinaryLocalFaces = [&]
  {
    if (receives.empty())
    {
      // Received faces start chains, so only plans without them reverse exactly.
      const bool store = local_slots != nullptr and local_slots->spds == nullptr;
      std::vector<std::uint32_t> slots;
      lagged_local_begin_ = common.BuildLocalFaceSlots(cbc_spds, slots, local_slots);
      const auto orientations = face_orientations.GetAll();
      for (std::size_t i = 0; i < slots.size(); ++i)
        if (slots[i] != INVALID_LOCAL_SLOT)
          face_rows[i] = cbcd_rows::Face(
            FaceKind::LOCAL, slots[i], orientations[i] == FaceOrientation::OUTGOING);
      if (store)
        *local_slots = {&cbc_spds, std::move(slots), lagged_local_begin_};
      return;
    }

    const auto& order = cbc_spds.GetLocalSubgrid();
    const auto inputs = detail::CollectCBCDFaceSlotInputs(
      cbc_spds, receives, cell_to_incoming_nonlocal_face_offsets_);
    const auto num_tasks = static_cast<std::uint32_t>(order.size());
    const auto plan = detail::BuildCBCDFaceSlotPlan(num_tasks, inputs);
    num_received_chains_ = plan.received_chains.size();
    lagged_local_begin_ = plan.private_nodes;
    for (std::size_t chain = 0; chain < num_received_chains_; ++chain)
    {
      const auto& head = plan.received_chains[chain];
      face_rows[inputs[head.head].reader_incidence] =
        cbcd_rows::IncomingHead(static_cast<std::uint32_t>(chain), head.incoming_ordinal);
    }
    for (std::size_t i = receives.size(); i < inputs.size(); ++i)
    {
      const auto& input = inputs[i];
      const auto& slot = plan.faces[i];
      auto& output = face_rows[input.writer_incidence];
      auto& reader = face_rows[input.reader_incidence];
      if (slot.received_chain == detail::CBC_NO_FACE)
      {
        output = cbcd_rows::Face(FaceKind::LOCAL, slot.private_node_offset, true);
        reader = cbcd_rows::Face(FaceKind::LOCAL, slot.private_node_offset, false);
      }
      else
      {
        output =
          slot.writer_uses_launch_offset
            ? cbcd_rows::SameCellWriter(plan.received_chains[slot.received_chain].incoming_ordinal)
            : cbcd_rows::Face(FaceKind::RECEIVED_CHAIN, slot.received_chain, true);
        reader = cbcd_rows::Face(FaceKind::RECEIVED_CHAIN, slot.received_chain, false);
      }
    }
  };
  PlaceOrdinaryLocalFaces();

  PlaceLaggedLocalFaces(cbc_spds, face_rows);
  OrderPeerFaces(faces);
  CopyFaceRowsToDevice(face_rows);
}

void
CBCD_FLUDSCommonData::Layout::BuildLaggedReceiveOffsets()
{
  if (not lagged_layout_.sources.empty())
    lagged_receive_peer_offsets_.push_back(0);
  for (const auto& source : lagged_layout_.sources)
  {
    const auto begin = lagged_receive_peer_offsets_.back();
    if (source.nodes > std::numeric_limits<std::size_t>::max() - begin)
      throw std::length_error("Device CBC: the lagged node count exceeds its limit.");
    lagged_receive_peer_offsets_.push_back(begin + source.nodes);
  }
}

CBCD_FLUDSCommonData::Layout::ClassifiedFaces
CBCD_FLUDSCommonData::Layout::ClassifyFaces(
  const CBC_SPDS& cbc_spds,
  const SpatialDiscretization& sdm,
  const SPDSFaceNeighborInfoVec& neighbors,
  const std::vector<CellFaceNodalMapping>& grid_nodal_mappings,
  std::span<std::uint64_t> face_rows)
{
  using cbcd_rows::Word;
  const Mesh& grid = *cbc_spds.GetGrid();
  const auto num_local_cells = grid.GetLocalCellCount();
  const auto& face_orientations = cbc_spds.GetCellFaceOrientations();
  const auto& cell_face_offsets = cbc_spds.GetCellFaceOffsets();
  const auto RemoteFaces = [&](const auto& faces)
  {
    std::unordered_map<std::uint32_t, std::size_t> indices;
    for (std::size_t i = 0; i < faces.size(); ++i)
      indices.emplace(cell_face_offsets[faces[i].cell] + faces[i].face, i);
    return indices;
  };
  const auto incoming_lagged = RemoteFaces(lagged_layout_.incoming);
  const auto outgoing_lagged = RemoteFaces(lagged_layout_.outgoing);
  BuildLaggedReceiveOffsets();
  constexpr auto max_words = std::numeric_limits<std::ptrdiff_t>::max() / sizeof(Word);
  const auto AddWords = [](std::size_t& total, std::size_t count)
  {
    if (count > max_words - total)
      throw std::length_error("Device CBC: the face table exceeds its size limit.");
    total += count;
  };
  cell_to_incoming_nonlocal_face_offsets_.assign(num_local_cells + 1, 0);
  cell_to_outgoing_nonlocal_face_offsets_.assign(num_local_cells + 1, 0);

  const auto PeerIndex =
    [](std::unordered_map<int, std::uint32_t>& indices, std::vector<int>& partitions, int partition)
  {
    const auto [it, inserted] =
      indices.try_emplace(partition, static_cast<std::uint32_t>(partitions.size()));
    if (inserted)
      partitions.push_back(partition);
    return it->second;
  };
  std::unordered_map<int, std::uint32_t> source_indices;
  std::unordered_map<int, std::uint32_t> destination_indices;

  ClassifiedFaces classified;
  struct LaggedCellFace
  {
    Word* address;
    bool outgoing;
  };
  std::vector<LaggedCellFace> lagged_cell_faces;

  for (const auto& cell_ptr : grid.GetLocalCells())
  {
    const auto& cell = *cell_ptr;
    const auto cell_local_id = static_cast<std::uint32_t>(cell.local_id);
    const auto& cell_face_orientations = face_orientations[cell_local_id];
    auto* row = face_rows.data() + cell_face_offsets[cell_local_id];
    std::uint32_t num_cell_incoming_faces = 0;
    std::uint32_t num_cell_outgoing_faces = 0;
    for (unsigned int f = 0; f < cell.faces.size(); ++f)
    {
      const auto& face = cell.faces[f];
      const auto orientation = cell_face_orientations[f];
      if (orientation != FaceOrientation::INCOMING and orientation != FaceOrientation::OUTGOING)
      {
        row[f] = cbcd_rows::parallel;
        continue;
      }
      const bool outgoing = orientation == FaceOrientation::OUTGOING;
      const auto& neighbor = neighbors[cell_local_id][f];
      if (neighbor.neighbor_local)
        continue;
      const auto num_face_nodes = sdm.GetCellMapping(cell).GetNumFaceNodes(f);
      if (not face.has_neighbor)
      {
        auto& faces = outgoing ? outgoing_boundary_faces_ : incoming_boundary_faces_;
        const auto offset = outgoing ? num_outgoing_boundary_words_ : faces.size();
        row[f] = cbcd_rows::Face(cbcd_rows::FaceKind::BOUNDARY, offset, outgoing);
        if (outgoing)
          AddWords(num_outgoing_boundary_words_, cbcd_rows::BoundaryOutputWords(num_face_nodes));
        faces.push_back(
          {face.neighbor_id, cell_local_id, f, static_cast<std::uint16_t>(num_face_nodes)});
      }
      else
      {
        const int partition = neighbor.neighbor_partition_id;
        const auto& lagged = outgoing ? outgoing_lagged : incoming_lagged;
        if (not lagged.empty())
          if (const auto found = lagged.find(cell_face_offsets[cell_local_id] + f);
              found != lagged.end())
          {
            const auto index = found->second;
            const auto& cut = (outgoing ? lagged_layout_.outgoing : lagged_layout_.incoming)[index];
            OpenSnLogicalErrorIf(
              num_face_nodes != cut.nodes,
              "Device CBC: face " + std::to_string(f) + " of local cell " +
                std::to_string(cell_local_id) + " has " + std::to_string(num_face_nodes) +
                " nodes, but its lagged face has " + std::to_string(cut.nodes) + ".");
            auto& indices = outgoing ? lagged_outgoing_indices_ : lagged_incoming_indices_;
            auto& cells = outgoing ? lagged_outgoing_cells_ : lagged_incoming_cells_;
            indices.push_back(index);
            cells.push_back(cell_local_id);
            lagged_cell_faces.push_back({row + f, outgoing});
            continue;
          }
        if (outgoing)
        {
          const auto destination =
            PeerIndex(destination_indices, destination_partitions_, partition);
          classified.outgoing.push_back(
            {{destination,
              face.neighbor_id,
              static_cast<unsigned int>(grid_nodal_mappings[cell_local_id][f].associated_face_)},
             static_cast<std::uint32_t>(outgoing_nonlocal_faces_.size())});
          outgoing_nonlocal_faces_.push_back(
            {destination, 0, static_cast<std::uint16_t>(num_face_nodes)});
          row[f] =
            cbcd_rows::Face(cbcd_rows::FaceKind::RECEIVED_OR_SENT, num_cell_outgoing_faces, true);
          ++num_cell_outgoing_faces;
        }
        else
        {
          const auto source = PeerIndex(source_indices, incoming_source_partitions_, partition);
          const auto face_index =
            cell_to_incoming_nonlocal_face_offsets_[cell_local_id] + num_cell_incoming_faces;
          classified.receives.push_back(
            {cell_face_offsets[cell_local_id] + f,
             {face_index, cell_local_id, static_cast<std::uint16_t>(num_face_nodes)}});
          classified.incoming.push_back({{source, cell.global_id, f}, face_index});
          num_incoming_nonlocal_nodes_ += num_face_nodes;
          row[f] =
            cbcd_rows::Face(cbcd_rows::FaceKind::RECEIVED_OR_SENT, num_cell_incoming_faces, false);
          ++num_cell_incoming_faces;
        }
      }
    }
    // The launch lists ordinary faces first and lagged faces last in each direction.
    std::uint64_t next_incoming = num_cell_incoming_faces;
    std::uint64_t next_outgoing = num_cell_outgoing_faces;
    for (const auto& lagged : lagged_cell_faces)
    {
      const auto ordinal = lagged.outgoing ? next_outgoing++ : next_incoming++;
      *lagged.address =
        cbcd_rows::Face(cbcd_rows::FaceKind::RECEIVED_OR_SENT, ordinal, lagged.outgoing);
    }
    lagged_cell_faces.clear();
    cell_to_incoming_nonlocal_face_offsets_[cell_local_id + 1] =
      cell_to_incoming_nonlocal_face_offsets_[cell_local_id] + num_cell_incoming_faces;
    cell_to_outgoing_nonlocal_face_offsets_[cell_local_id + 1] =
      cell_to_outgoing_nonlocal_face_offsets_[cell_local_id] + num_cell_outgoing_faces;
  }

  return classified;
}

void
CBCD_FLUDSCommonData::Layout::PlaceLaggedLocalFaces(const CBC_SPDS& cbc_spds,
                                                    std::span<std::uint64_t> face_rows)
{
  using cbcd_rows::FaceKind;
  const auto& grid = *cbc_spds.GetGrid();
  const auto& cell_face_offsets = cbc_spds.GetCellFaceOffsets();
  const auto local_nodes = lagged_layout_.local_nodes;
  if (local_nodes > (std::numeric_limits<std::size_t>::max() - lagged_local_begin_) / 2)
    throw std::length_error("Device CBC: the local node count exceeds its limit.");
  local_bank_nodes_ = lagged_local_begin_ + 2 * local_nodes;

  for (const auto& face : lagged_layout_.local)
  {
    const auto producer = grid.GetGlobalCell(face.producer).local_id;
    face_rows[cell_face_offsets[face.cell] + face.face] =
      cbcd_rows::Face(FaceKind::LOCAL, lagged_local_begin_ + face.node_offset, false);
    face_rows[cell_face_offsets[producer] + face.producer_face] = cbcd_rows::Face(
      FaceKind::LOCAL, (lagged_local_begin_ + lagged_layout_.local_nodes) + face.node_offset, true);
  }
}

void
CBCD_FLUDSCommonData::Layout::OrderPeerFaces(ClassifiedFaces& faces)
{
  std::ranges::sort(faces.incoming, {}, &ClassifiedFaces::PeerFace::key);
  source_to_incoming_face_offsets_.assign(incoming_source_partitions_.size() + 1, 0);
  incoming_nonlocal_faces_.reserve(faces.incoming.size());
  for (const auto& incoming : faces.incoming)
  {
    ++source_to_incoming_face_offsets_[std::get<0>(incoming.key) + 1];
    incoming_nonlocal_faces_.push_back(faces.receives[incoming.face_index].launch);
  }
  for (std::size_t i = 0; i < incoming_source_partitions_.size(); ++i)
    source_to_incoming_face_offsets_[i + 1] += source_to_incoming_face_offsets_[i];

  std::ranges::sort(faces.outgoing, {}, &ClassifiedFaces::PeerFace::key);
  std::vector<std::uint32_t> num_destination_faces(destination_partitions_.size(), 0);
  for (const auto& outgoing : faces.outgoing)
    outgoing_nonlocal_faces_[outgoing.face_index].destination_face_index =
      num_destination_faces[std::get<0>(outgoing.key)]++;
}

void
CBCD_FLUDSCommonData::Layout::CopyFaceRowsToDevice(const std::vector<std::uint64_t>& face_rows)
{
  if (not face_rows.empty())
  {
    device_face_rows_ = crb::DeviceMemory<std::uint64_t>(face_rows.size());
    crb::copy(device_face_rows_, face_rows, face_rows.size());
  }
}

std::pair<std::size_t, std::size_t>
CBCD_FLUDSCommonData::GetLaggedRemoteFaceRange(FaceDirection direction, std::uint32_t cell) const
{
  const auto& cells = direction == FaceDirection::OUTGOING ? layout_->lagged_outgoing_cells_
                                                           : layout_->lagged_incoming_cells_;
  const auto range = std::ranges::equal_range(cells, cell);
  return {range.begin() - cells.begin(), range.end() - cells.begin()};
}

} // namespace opensn
