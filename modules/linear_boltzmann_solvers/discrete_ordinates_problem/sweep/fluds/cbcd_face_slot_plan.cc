// SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep/fluds/cbcd_face_slot_plan.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep/spds/cbc.h"
#include "framework/mesh/mesh/mesh.h"
#include <algorithm>
#include <iterator>
#include <map>
#include <numeric>
#include <set>
#include <stdexcept>
#include <string>
#include <utility>

namespace opensn::detail
{
namespace
{

static_assert(sizeof(double) == sizeof(std::uint64_t));

bool
IsReceive(const CBCDFaceSlotInput& input)
{
  return input.face.producer == CBC_NO_FACE;
}

void
CheckIncomingOffsets(std::span<const std::uint32_t> offsets)
{
  if (offsets.empty() or offsets.front() != 0 or not std::ranges::is_sorted(offsets))
    throw std::logic_error("Device CBC ordinary receive prefixes are invalid.");
}

std::string
FaceLocation(const Cell& cell, std::size_t f)
{
  return " on cell " + std::to_string(cell.global_id) + ", face " + std::to_string(f);
}

std::uint16_t
FaceNodes(const Cell& cell, std::size_t f)
{
  const auto nodes = cell.faces[f].vertex_ids.size();
  if (nodes == 0 or not std::in_range<std::uint16_t>(nodes))
    throw std::length_error("Device CBC face node count is outside its 16-bit range" +
                            FaceLocation(cell, f) + ".");
  return static_cast<std::uint16_t>(nodes);
}

void
CheckFacePermutation(const Cell& cell,
                     std::size_t f,
                     const CellFace& to,
                     const FaceNodalMapping& map)
{
  const auto& from = cell.faces[f];
  const auto nodes = from.vertex_ids.size();
  if (nodes != to.vertex_ids.size() or nodes != map.face_node_mapping_.size())
    throw std::logic_error("Device CBC adjacent face node counts differ" + FaceLocation(cell, f) +
                           ".");
  for (std::size_t n = 0; n < nodes; ++n)
  {
    const auto index = map.face_node_mapping_[n];
    if (index < 0 or std::cmp_greater_equal(index, nodes) or
        from.vertex_ids[n] != to.vertex_ids[index])
      throw std::logic_error("Device CBC face permutation has an invalid entry" +
                             FaceLocation(cell, f) + ", node " + std::to_string(n) + ".");
  }
}

std::uint32_t
CheckInputs(std::uint32_t num_tasks,
            std::span<const CBCDFaceSlotInput> inputs,
            std::uint32_t local_nodes,
            bool check_private_offsets = true)
{
  if (inputs.size() > CBC_NO_FACE)
    throw std::length_error("Device CBC ordinary face count exceeds its 32-bit range.");

  std::uint32_t num_receives = 0;
  std::uint32_t previous_producer = 0;
  std::uint32_t incoming_cell = CBC_NO_FACE;
  std::uint32_t next_ordinal = 0;
  for (std::size_t id = 0; id < inputs.size(); ++id)
  {
    const auto& input = inputs[id];
    const auto& face = input.face;
    if (face.reader >= num_tasks or input.reader_cell >= num_tasks or face.nodes == 0 or
        input.reader_incidence == CBC_NO_FACE)
      throw std::logic_error("Device CBC face has an invalid reader or width.");

    if (IsReceive(input))
    {
      if (input.reader_cell != incoming_cell)
      {
        if (incoming_cell != CBC_NO_FACE and input.reader_cell < incoming_cell)
          throw std::logic_error("Device CBC receives are outside launch cell order.");
        incoming_cell = input.reader_cell;
        next_ordinal = 0;
      }
      if (num_receives != id or input.writer_incidence != CBC_NO_FACE or
          input.local_node_offset != CBC_NO_FACE or input.incoming_ordinal != next_ordinal)
        throw std::logic_error("Device CBC receive ordinal does not match the launch census.");
      if (not std::in_range<std::uint16_t>(input.incoming_ordinal))
        throw std::length_error("Device CBC ordinary receive ordinal exceeds its 16-bit range.");
      ++num_receives;
      ++next_ordinal;
    }
    else
    {
      if (face.producer < previous_producer or face.producer >= face.reader or
          input.writer_incidence == CBC_NO_FACE or
          input.writer_incidence == input.reader_incidence or
          input.incoming_ordinal != CBC_NO_FACE or
          (check_private_offsets and (input.local_node_offset >= local_nodes or
                                      face.nodes > local_nodes - input.local_node_offset)))
        throw std::logic_error("Device CBC ordinary local face has invalid placement data.");
      previous_producer = face.producer;
    }
  }
  return num_receives;
}

void
NumberReceivedHeads(CBCDFaceSlotPlan& plan,
                    std::span<const CBCDFaceSlotInput> inputs,
                    const std::vector<bool>& used)
{
  for (std::uint32_t id = 0; id < used.size(); ++id)
  {
    auto& placement = plan.faces[id];
    placement.head = id;
    if (used[id])
    {
      placement.received_chain = static_cast<std::uint32_t>(plan.received_chains.size());
      plan.received_chains.push_back(
        {id, inputs[id].reader_cell, static_cast<std::uint16_t>(inputs[id].incoming_ordinal)});
    }
  }
}

CBCDFaceSlotPlan
PlaceUniformPlan(std::span<const CBCDFaceSlotInput> inputs,
                 std::span<const std::uint32_t> predecessors,
                 std::uint32_t num_receives,
                 std::uint16_t width)
{
  std::vector<bool> used(num_receives, false);
  for (const auto previous : predecessors)
    if (previous < num_receives)
      used[previous] = true;

  CBCDFaceSlotPlan result;
  result.faces.resize(inputs.size());
  NumberReceivedHeads(result, inputs, used);
  for (std::uint32_t id = num_receives; id < inputs.size(); ++id)
  {
    const auto& input = inputs[id];
    const auto previous = predecessors[id];
    auto& placement = result.faces[id];
    placement.predecessor = previous;
    if (previous == CBC_NO_FACE)
    {
      placement.head = id;
      placement.private_node_offset = result.private_nodes;
      result.private_nodes += width;
      continue;
    }
    placement.head = result.faces[previous].head;
    placement.received_chain = result.faces[placement.head].received_chain;
    placement.private_node_offset = result.faces[previous].private_node_offset;
    placement.writer_uses_launch_offset = placement.received_chain != CBC_NO_FACE and
                                          input.face.producer == inputs[placement.head].face.reader;
  }
  return result;
}

struct PrivateSlot
{
  std::uint32_t first = CBC_NO_FACE;
  std::uint32_t last = CBC_NO_FACE;
  std::uint16_t width = 0;
  std::uint32_t received_head = CBC_NO_FACE;
  std::uint32_t packed_offset = CBC_NO_FACE;
};

// Give complete old private slots to fitting receives. A receive fits a slot if it is at least
// as wide as the slot and its reader task reaches the first writer of the slot. A used receive
// saves the slot width in private nodes and costs one chain address. The cover saves the most
// private nodes, and with that the most private slots, that the fixed slots allow.
void
CoverSlotsWithReceives(std::span<const CBCDFaceSlotInput> inputs,
                       std::uint32_t num_tasks,
                       std::uint32_t num_receives,
                       std::map<std::uint32_t, PrivateSlot>& slots,
                       CBCDFaceSlotPlan& result,
                       std::vector<bool>& used)
{
  std::vector<CBCOrdinaryFace> faces;
  faces.reserve(inputs.size());
  for (const auto& input : inputs)
    faces.push_back(input.face);
  std::vector<CBCPrivateSlot> fixed;
  fixed.reserve(slots.size());
  for (const auto& [offset, slot] : slots)
    fixed.push_back({inputs[slot.first].face.producer, slot.width});
  const auto cover = CoverCBCSlotsWithReceives(num_tasks, faces, num_receives, fixed);
  std::size_t index = 0;
  for (auto& [offset, slot] : slots)
    if (const auto head = cover[index++]; head != CBC_NO_FACE)
    {
      slot.received_head = head;
      result.faces[slot.first].predecessor = head;
      used[head] = true;
    }
}

CBCDFaceSlotPlan
BuildMixedPlan(std::span<const CBCDFaceSlotInput> inputs,
               std::uint32_t num_tasks,
               std::uint32_t num_receives,
               std::uint32_t local_nodes)
{
  CBCDFaceSlotPlan result;
  result.faces.resize(inputs.size());

  std::map<std::uint32_t, PrivateSlot> slots;
  for (std::uint32_t id = num_receives; id < inputs.size(); ++id)
  {
    const auto& input = inputs[id];
    auto [slot, inserted] = slots.try_emplace(input.local_node_offset);
    auto& storage = slot->second;
    if (inserted)
      storage.first = id;
    const auto previous = std::exchange(storage.last, id);
    if (previous != CBC_NO_FACE and inputs[previous].face.reader > input.face.producer)
      throw std::logic_error("Device CBC private slot has out-of-order face endpoints.");
    result.faces[id].predecessor = previous;
    storage.width = std::max(storage.width, input.face.nodes);
  }

  std::uint64_t old_end = 0;
  for (const auto& [offset, slot] : slots)
  {
    if (offset != old_end)
      throw std::logic_error("Device CBC private slots do not form a contiguous bank.");
    old_end += slot.width;
  }
  if (old_end != local_nodes)
    throw std::logic_error("Device CBC private slot nodes do not match the current capacity.");

  std::vector<bool> used(num_receives, false);
  if (num_receives != 0 and not slots.empty())
    CoverSlotsWithReceives(inputs, num_tasks, num_receives, slots, result, used);

  NumberReceivedHeads(result, inputs, used);

  for (auto& [offset, slot] : slots)
    if (slot.received_head == CBC_NO_FACE)
    {
      slot.packed_offset = result.private_nodes;
      result.private_nodes += slot.width;
    }

  for (std::uint32_t id = num_receives; id < inputs.size(); ++id)
  {
    const auto& input = inputs[id];
    const auto& slot = slots.at(input.local_node_offset);
    auto& placement = result.faces[id];
    if (slot.received_head == CBC_NO_FACE)
    {
      placement.head = slot.first;
      placement.private_node_offset = slot.packed_offset;
    }
    else
    {
      const auto head = slot.received_head;
      placement.head = head;
      placement.received_chain = result.faces[head].received_chain;
      placement.writer_uses_launch_offset = input.face.producer == inputs[head].face.reader;
    }
  }
  return result;
}

} // namespace

void
ValidateCBCDFaceSlotTopology(const Mesh& grid,
                             std::span<const CellFaceNodalMapping> mappings,
                             const SPDSFaceNeighborInfoVec& neighbors)
{
  const auto num_cells = grid.GetLocalCellCount();
  if (mappings.size() != num_cells or neighbors.size() != num_cells)
    throw std::logic_error(
      "Device CBC face topology has an invalid row at local cell " +
      std::to_string(std::min({mappings.size(), neighbors.size(), num_cells})) + ", face 0.");
  for (const auto& cell : grid.GetLocalCells())
  {
    const auto c = cell->local_id;
    if (mappings[c].size() != cell->faces.size() or neighbors[c].size() != cell->faces.size())
    {
      const auto f = std::min({mappings[c].size(), neighbors[c].size(), cell->faces.size()});
      throw std::logic_error("Device CBC face topology has an invalid row length" +
                             FaceLocation(*cell, f) + ".");
    }
    for (std::size_t f = 0; f < cell->faces.size(); ++f)
    {
      const auto& info = neighbors[c][f];
      if (not info.neighbor_local)
        continue;
      const auto& face = cell->faces[f];
      const auto& map = mappings[c][f];
      const auto r = info.neighbor_local_id;
      if (r >= num_cells)
        throw std::logic_error("Device CBC local face has an invalid neighbor" +
                               FaceLocation(*cell, f) + ".");
      const auto& reader = grid.GetLocalCell(r);
      const auto g = info.neighbor_adj_face;
      if (not face.has_neighbor or face.neighbor_id != reader.global_id or
          not std::cmp_equal(map.associated_face_, g) or g >= reader.faces.size() or
          g >= mappings[r].size() or not reader.faces[g].has_neighbor or
          reader.faces[g].neighbor_id != cell->global_id or
          not std::cmp_equal(mappings[r][g].associated_face_, f))
        throw std::logic_error("Device CBC local face pair is not reciprocal" +
                               FaceLocation(*cell, f) + ".");
      FaceNodes(*cell, f);
      CheckFacePermutation(*cell, f, reader.faces[g], map);
    }
  }
}

std::vector<CBCDFaceSlotInput>
CollectCBCDFaceSlotInputs(const CBC_SPDS& spds,
                          std::span<const CellFaceNodalMapping> mappings,
                          std::span<const CBCDReceiveFace> receives,
                          std::span<const std::uint32_t> incoming_offsets,
                          const SPDSFaceNeighborInfoVec* checked_neighbors)
{
  const auto& order = spds.GetLocalSubgrid();
  const auto& offsets = spds.GetCellFaceOffsets();
  const auto& orientations = spds.GetCellFaceOrientations();
  const auto& grid = *spds.GetGrid();
  CheckIncomingOffsets(incoming_offsets);
  if (order.size() != grid.GetLocalCellCount() or mappings.size() != order.size() or
      incoming_offsets.size() - 1 != order.size() or incoming_offsets.back() != receives.size())
    throw std::logic_error("Device CBC face census dimensions differ.");

  if (order.size() > CBC_NO_FACE)
    throw std::length_error("Device CBC task count exceeds its 32-bit range.");

  std::vector<std::uint32_t> task_by_cell(order.size(), CBC_NO_FACE);
  for (std::uint32_t task = 0; task < order.size(); ++task)
  {
    auto& rank = task_by_cell.at(order[task]);
    if (rank != CBC_NO_FACE)
      throw std::logic_error("Device CBC task order repeats a cell.");
    rank = task;
  }

  std::vector<CBCDFaceSlotInput> inputs(receives.size());
  for (const auto c : order)
  {
    const auto& cell = grid.GetLocalCell(c);
    auto receive = incoming_offsets[c];
    for (unsigned int f = 0; f < cell.faces.size(); ++f)
    {
      const auto& face = cell.faces[f];
      const auto orientation = orientations[c][f];
      if (not face.has_neighbor or orientation == FaceOrientation::PARALLEL)
        continue;

      const auto* info = checked_neighbors ? &(*checked_neighbors)[c][f] : nullptr;
      if (not(info ? info->neighbor_local : face.IsNeighborLocal(&grid)))
      {
        if (orientation != FaceOrientation::INCOMING or spds.IsDelayedRemoteFace(c, f))
          continue;
        if (receive >= incoming_offsets[c + 1])
          throw std::logic_error("Device CBC receive is missing from the launch census.");
        const auto& record = receives[receive];
        const auto incidence = offsets[c] + f;
        const auto nodes = FaceNodes(cell, f);
        if (record.incidence != incidence or record.launch.cell_local_id != c or
            record.launch.face_index != receive or record.launch.num_face_nodes != nodes)
          throw std::logic_error("Device CBC receive does not match the launch census.");
        inputs[record.launch.face_index] = {{CBC_NO_FACE, task_by_cell[c], nodes},
                                            CBC_NO_FACE,
                                            incidence,
                                            c,
                                            record.launch.face_index - incoming_offsets[c]};
        ++receive;
        continue;
      }

      if (orientation != FaceOrientation::OUTGOING)
        continue;
      const auto reader_id =
        info ? info->neighbor_local_id : grid.GetGlobalCell(face.neighbor_id).local_id;
      if (reader_id >= order.size())
        throw std::logic_error("Device CBC local face has an invalid reader cell" +
                               FaceLocation(cell, f) + ".");
      const auto r = static_cast<std::uint32_t>(reader_id);
      if (spds.IsDelayedLocalDependency(c, r))
        continue;

      unsigned int g = 0;
      if (info)
        g = info->neighbor_adj_face;
      else
      {
        const auto& reader = grid.GetLocalCell(r);
        const auto& writer_map = mappings[c].at(f);
        if (writer_map.associated_face_ < 0 or
            std::cmp_greater_equal(writer_map.associated_face_, reader.faces.size()))
          throw std::logic_error("Device CBC local face has an invalid reader incidence" +
                                 FaceLocation(cell, f) + ".");
        g = static_cast<unsigned int>(writer_map.associated_face_);
        const auto& reader_face = reader.faces[g];
        const auto& reader_map = mappings[r].at(g);
        if (not reader_face.has_neighbor or reader_face.neighbor_id != cell.global_id or
            not std::cmp_equal(reader_map.associated_face_, f))
          throw std::logic_error("Device CBC local face incidences disagree" +
                                 FaceLocation(cell, f) + ".");
        CheckFacePermutation(cell, f, reader_face, writer_map);
        CheckFacePermutation(reader, g, face, reader_map);
      }
      if (orientations[r][g] != FaceOrientation::INCOMING)
        throw std::logic_error("Device CBC local face orientations disagree" +
                               FaceLocation(cell, f) + ".");
      if (inputs.size() == CBC_NO_FACE)
        throw std::length_error("Device CBC ordinary face count exceeds its 32-bit range.");
      inputs.push_back({{task_by_cell[c], task_by_cell[r], FaceNodes(cell, f)},
                        offsets[c] + f,
                        offsets[r] + g,
                        r,
                        CBC_NO_FACE});
    }
    if (receive != incoming_offsets[c + 1])
      throw std::logic_error("Device CBC launch census contains a nonordinary receive.");
  }
  return inputs;
}

std::uint32_t
BuildCBCDFacePrivateSlots(std::uint32_t num_tasks, std::span<CBCDFaceSlotInput> inputs)
{
  std::vector<CBCOrdinaryFace> faces;
  for (const auto& input : inputs)
    if (not IsReceive(input))
      faces.push_back(input.face);
  const auto plan = BuildCBCIncomingLocalFaceSlotPlan(num_tasks, faces);
  const auto nodes = plan.slot_node_offsets.back();
  if (nodes > CBC_NO_FACE)
    throw std::length_error("Device CBC: local face slot nodes exceed their 32-bit offset range.");
  std::size_t id = 0;
  for (auto& input : inputs)
    if (not IsReceive(input))
      input.local_node_offset = plan.slot_node_offsets[plan.slots[id++]];
  return static_cast<std::uint32_t>(nodes);
}

CBCDFaceSlotPlan
BuildCBCDFaceSlotPlan(std::uint32_t num_tasks,
                      std::span<const CBCDFaceSlotInput> inputs,
                      std::uint32_t local_nodes)
{
  const auto num_receives = CheckInputs(num_tasks, inputs, local_nodes, local_nodes != 0);
  if (inputs.empty())
  {
    if (local_nodes != 0)
      throw std::logic_error("Device CBC private storage requires local faces.");
    return {};
  }
  if (not CBCDHasUniformFaceWidth(inputs))
  {
    if (local_nodes == 0 and num_receives < inputs.size())
      throw std::logic_error("Device CBC mixed faces require private slot offsets.");
    return BuildMixedPlan(inputs, num_tasks, num_receives, local_nodes);
  }
  std::vector<CBCOrdinaryFace> faces;
  faces.reserve(inputs.size());
  for (const auto& input : inputs)
    faces.push_back(input.face);
  const auto predecessors =
    BuildCBCUniformIncomingLocalFacePredecessors(num_tasks, faces, num_receives);
  return PlaceUniformPlan(inputs, predecessors, num_receives, faces.front().nodes);
}

bool
CBCDHasUniformFaceWidth(std::span<const CBCDFaceSlotInput> inputs)
{
  return std::ranges::all_of(
    inputs, [&](const auto& input) { return input.face.nodes == inputs.front().face.nodes; });
}

std::optional<CBCDFaceSlotPlan>
TryBuildUniformCBCDFaceSlotPlan(std::uint32_t num_tasks, std::span<const CBCDFaceSlotInput> inputs)
{
  if (inputs.empty() or
      not std::ranges::all_of(
        inputs, [&](const auto& input) { return input.face.nodes == inputs.front().face.nodes; }))
    return std::nullopt;

  const auto num_receives = CheckInputs(num_tasks, inputs, 0, false);
  if (num_receives == 0)
    return std::nullopt;
  std::vector<CBCOrdinaryFace> faces;
  faces.reserve(inputs.size());
  for (const auto& input : inputs)
    faces.push_back(input.face);
  const auto predecessors =
    BuildCBCUniformIncomingLocalFacePredecessors(num_tasks, faces, num_receives);
  return PlaceUniformPlan(inputs, predecessors, num_receives, faces.front().nodes);
}

} // namespace opensn::detail
