// SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep/fluds/cbcd_face_slot_plan.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep/spds/cbc.h"
#include "framework/mesh/mesh/mesh.h"
#include <algorithm>
#include <stdexcept>
#include <string>

namespace opensn::detail
{
namespace
{

static_assert(sizeof(double) == sizeof(std::uint64_t));

std::uint16_t
FaceNodes(const Cell& cell, std::size_t f)
{
  const auto nodes = cell.faces[f].vertex_ids.size();
  if (nodes == 0 or not std::in_range<std::uint16_t>(nodes))
    throw std::length_error("Device CBC face node count is outside its 16-bit range on cell " +
                            std::to_string(cell.global_id) + ", face " + std::to_string(f) + ".");
  return static_cast<std::uint16_t>(nodes);
}

std::size_t
CountReceives(std::span<const CBCDFaceSlotInput> inputs)
{
  std::size_t num_receives = 0;
  for (; num_receives < inputs.size(); ++num_receives)
  {
    const auto& input = inputs[num_receives];
    if (input.face.producer != CBC_NO_FACE)
      break;
    if (not std::in_range<std::uint16_t>(input.incoming_ordinal))
      throw std::length_error("Device CBC ordinary receive ordinal exceeds its 16-bit range.");
  }
  return num_receives;
}

} // namespace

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
  if (order.size() > CBC_NO_FACE)
    throw std::length_error("Device CBC task count exceeds its 32-bit range.");

  std::vector<std::uint32_t> task_by_cell(order.size());
  for (std::uint32_t task = 0; task < order.size(); ++task)
    task_by_cell[order[task]] = task;

  std::vector<CBCDFaceSlotInput> inputs;
  inputs.reserve(receives.size());
  for (const auto& [incidence, launch] : receives)
  {
    const auto c = launch.cell_local_id;
    inputs.push_back({{CBC_NO_FACE, task_by_cell[c], launch.num_face_nodes},
                      CBC_NO_FACE,
                      incidence,
                      c,
                      launch.face_index - incoming_offsets[c]});
  }
  for (const auto c : order)
  {
    const auto& cell = grid.GetLocalCell(c);
    for (unsigned int f = 0; f < cell.faces.size(); ++f)
    {
      const auto& info = neighbors[c][f];
      if (not info.neighbor_local or orientations[c][f] != FaceOrientation::OUTGOING)
        continue;
      const auto r = info.neighbor_local_id;
      if (spds.IsDelayedLocalDependency(c, r))
        continue;

      if (inputs.size() >= CBC_NO_FACE)
        throw std::length_error("Device CBC ordinary face count exceeds its 32-bit range.");
      inputs.push_back({{task_by_cell[c], task_by_cell[r], FaceNodes(cell, f)},
                        offsets[c] + f,
                        offsets[r] + info.neighbor_adj_face,
                        r,
                        CBC_NO_FACE});
    }
  }
  return inputs;
}

CBCDFaceSlotPlan
BuildCBCDFaceSlotPlan(std::uint32_t num_tasks, std::span<const CBCDFaceSlotInput> inputs)
{
  const auto num_receives = CountReceives(inputs);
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
