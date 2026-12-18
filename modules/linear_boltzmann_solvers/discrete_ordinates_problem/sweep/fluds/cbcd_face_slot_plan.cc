// SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep/fluds/cbcd_face_slot_plan.h"
#include "framework/utils/error.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep/spds/cbc.h"
#include "framework/mesh/mesh/mesh.h"
#include <algorithm>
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
  OpenSnLogicalErrorIf(offsets.empty() or offsets.front() != 0 or
                         not std::ranges::is_sorted(offsets),
                       "Device CBC ordinary receive prefixes are invalid.");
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
  OpenSnLogicalErrorIf(nodes != to.vertex_ids.size() or nodes != map.face_node_mapping_.size(),
                       "Device CBC adjacent face node counts differ" + FaceLocation(cell, f) + ".");
  for (std::size_t n = 0; n < nodes; ++n)
  {
    const auto index = map.face_node_mapping_[n];
    OpenSnLogicalErrorIf(index < 0 or std::cmp_greater_equal(index, nodes) or
                           from.vertex_ids[n] != to.vertex_ids[index],
                         "Device CBC face permutation has an invalid entry" +
                           FaceLocation(cell, f) + ", node " + std::to_string(n) + ".");
  }
}

std::uint32_t
CheckInputs(std::uint32_t num_tasks, std::span<const CBCDFaceSlotInput> inputs)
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
    OpenSnLogicalErrorIf(face.reader >= num_tasks or input.reader_cell >= num_tasks or
                           face.nodes == 0 or input.reader_incidence == CBC_NO_FACE,
                         "Device CBC face has an invalid reader or width.");

    if (IsReceive(input))
    {
      if (input.reader_cell != incoming_cell)
      {
        OpenSnLogicalErrorIf(incoming_cell != CBC_NO_FACE and input.reader_cell < incoming_cell,
                             "Device CBC receives are outside launch cell order.");
        incoming_cell = input.reader_cell;
        next_ordinal = 0;
      }
      OpenSnLogicalErrorIf(num_receives != id or input.writer_incidence != CBC_NO_FACE or
                             input.incoming_ordinal != next_ordinal,
                           "Device CBC receive ordinal does not match the launch census.");
      if (not std::in_range<std::uint16_t>(input.incoming_ordinal))
        throw std::length_error("Device CBC ordinary receive ordinal exceeds its 16-bit range.");
      ++num_receives;
      ++next_ordinal;
    }
    else
    {
      OpenSnLogicalErrorIf(face.producer < previous_producer or face.producer >= face.reader or
                             input.writer_incidence == CBC_NO_FACE or
                             input.writer_incidence == input.reader_incidence or
                             input.incoming_ordinal != CBC_NO_FACE,
                           "Device CBC ordinary local face has invalid placement data.");
      previous_producer = face.producer;
    }
  }
  return num_receives;
}

} // namespace

void
ValidateCBCDFaceSlotTopology(const Mesh& grid,
                             std::span<const CellFaceNodalMapping> mappings,
                             const SPDSFaceNeighborInfoVec& neighbors)
{
  const auto num_cells = grid.GetLocalCellCount();
  OpenSnLogicalErrorIf(mappings.size() != num_cells or neighbors.size() != num_cells,
                       "Device CBC face topology has an invalid row at local cell " +
                         std::to_string(std::min({mappings.size(), neighbors.size(), num_cells})) +
                         ", face 0.");
  for (const auto& cell : grid.GetLocalCells())
  {
    const auto c = cell->local_id;
    if (mappings[c].size() != cell->faces.size() or neighbors[c].size() != cell->faces.size())
    {
      const auto f = std::min({mappings[c].size(), neighbors[c].size(), cell->faces.size()});
      OpenSnLogicalError("Device CBC face topology has an invalid row length" +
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
      OpenSnLogicalErrorIf(r >= num_cells,
                           "Device CBC local face has an invalid neighbor" +
                             FaceLocation(*cell, f) + ".");
      const auto& reader = grid.GetLocalCell(r);
      const auto g = info.neighbor_adj_face;
      OpenSnLogicalErrorIf(
        not face.has_neighbor or face.neighbor_id != reader.global_id or
          not std::cmp_equal(map.associated_face_, g) or g >= reader.faces.size() or
          g >= mappings[r].size() or not reader.faces[g].has_neighbor or
          reader.faces[g].neighbor_id != cell->global_id or
          not std::cmp_equal(mappings[r][g].associated_face_, f),
        "Device CBC local face pair is not reciprocal" + FaceLocation(*cell, f) + ".");
      FaceNodes(*cell, f);
      CheckFacePermutation(*cell, f, reader.faces[g], map);
    }
  }
}

std::vector<CBCDFaceSlotInput>
CollectCBCDFaceSlotInputs(const CBC_SPDS& spds,
                          std::span<const CBCDReceiveFace> receives,
                          std::span<const std::uint32_t> incoming_offsets)
{
  const auto& order = spds.GetLocalSubgrid();
  const auto& offsets = spds.GetCellFaceOffsets();
  const auto& orientations = spds.GetCellFaceOrientations();
  const auto& grid = *spds.GetGrid();
  const auto& neighbors = spds.GetFaceNeighborInfo();
  CheckIncomingOffsets(incoming_offsets);
  OpenSnLogicalErrorIf(order.size() != grid.GetLocalCellCount() or
                         incoming_offsets.size() - 1 != order.size() or
                         incoming_offsets.back() != receives.size(),
                       "Device CBC face census dimensions differ.");

  if (order.size() > CBC_NO_FACE)
    throw std::length_error("Device CBC task count exceeds its 32-bit range.");

  std::vector<std::uint32_t> task_by_cell(order.size(), CBC_NO_FACE);
  for (std::uint32_t task = 0; task < order.size(); ++task)
  {
    auto& rank = task_by_cell.at(order[task]);
    OpenSnLogicalErrorIf(rank != CBC_NO_FACE, "Device CBC task order repeats a cell.");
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

      const auto& info = neighbors[c][f];
      if (not info.neighbor_local)
      {
        if (orientation != FaceOrientation::INCOMING or spds.IsDelayedRemoteFace(c, f))
          continue;
        OpenSnLogicalErrorIf(receive >= incoming_offsets[c + 1],
                             "Device CBC receive is missing from the launch census.");
        const auto& record = receives[receive];
        const auto incidence = offsets[c] + f;
        const auto nodes = FaceNodes(cell, f);
        OpenSnLogicalErrorIf(record.incidence != incidence or record.launch.cell_local_id != c or
                               record.launch.face_index != receive or
                               record.launch.num_face_nodes != nodes,
                             "Device CBC receive does not match the launch census.");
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
      const auto reader_id = info.neighbor_local_id;
      OpenSnLogicalErrorIf(reader_id >= order.size(),
                           "Device CBC local face has an invalid reader cell" +
                             FaceLocation(cell, f) + ".");
      const auto r = static_cast<std::uint32_t>(reader_id);
      if (spds.IsDelayedLocalDependency(c, r))
        continue;

      const auto g = info.neighbor_adj_face;
      OpenSnLogicalErrorIf(orientations[r][g] != FaceOrientation::INCOMING,
                           "Device CBC local face orientations disagree" + FaceLocation(cell, f) +
                             ".");
      if (inputs.size() == CBC_NO_FACE)
        throw std::length_error("Device CBC ordinary face count exceeds its 32-bit range.");
      inputs.push_back({{task_by_cell[c], task_by_cell[r], FaceNodes(cell, f)},
                        offsets[c] + f,
                        offsets[r] + g,
                        r,
                        CBC_NO_FACE});
    }
    OpenSnLogicalErrorIf(receive != incoming_offsets[c + 1],
                         "Device CBC launch census contains a nonordinary receive.");
  }
  return inputs;
}

CBCDFaceSlotPlan
BuildCBCDFaceSlotPlan(std::uint32_t num_tasks, std::span<const CBCDFaceSlotInput> inputs)
{
  const auto num_receives = CheckInputs(num_tasks, inputs);
  std::vector<CBCOrdinaryFace> faces;
  faces.reserve(inputs.size());
  for (const auto& input : inputs)
    faces.push_back(input.face);
  const bool one_plan =
    num_receives == 0 or
    std::ranges::all_of(faces, [&](const auto& face) { return face.nodes == faces.front().nodes; });
  const auto predecessors = one_plan ? BuildCBCFaceSlotPredecessors(num_tasks, faces)
                                     : BuildCBCFaceSlotPredecessorsByWidth(num_tasks, faces);

  std::vector<std::uint32_t> heads(faces.size());
  std::vector<std::uint16_t> widths(faces.size(), 0);
  std::vector<bool> used(num_receives, false);
  for (std::uint32_t id = 0; id < faces.size(); ++id)
  {
    const auto previous = predecessors[id];
    heads[id] = previous == CBC_NO_FACE ? id : heads[previous];
    widths[heads[id]] = std::max(widths[heads[id]], faces[id].nodes);
    if (previous < num_receives)
      used[previous] = true;
  }

  CBCDFaceSlotPlan plan;
  plan.faces.resize(inputs.size());
  for (std::uint32_t id = 0; id < inputs.size(); ++id)
  {
    const auto& input = inputs[id];
    const auto head = heads[id];
    auto& slot = plan.faces[id];
    if (id < num_receives)
    {
      if (not used[id])
        continue;
      slot.received_chain = static_cast<std::uint32_t>(plan.received_chains.size());
      plan.received_chains.push_back({id, static_cast<std::uint16_t>(input.incoming_ordinal)});
    }
    else if (head < num_receives)
    {
      slot.received_chain = plan.faces[head].received_chain;
      slot.writer_uses_launch_offset = input.face.producer == faces[head].reader;
    }
    else if (head == id)
    {
      if (widths[id] > CBC_NO_FACE - plan.private_nodes)
        throw std::length_error("CBC local face slot nodes exceed their 32-bit offset range.");
      slot.private_node_offset = plan.private_nodes;
      plan.private_nodes += widths[id];
    }
    else
      slot.private_node_offset = plan.faces[head].private_node_offset;
  }
  return plan;
}

} // namespace opensn::detail
