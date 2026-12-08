// SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep/fluds/cbcd_face_slot_plan.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep/spds/cbc.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep/sweep_setup_error.h"
#include "framework/mesh/mesh/mesh.h"
#include "framework/runtime.h"
#include "test/unit/common/mesh_builders.h"
#include "gtest/gtest.h"
#include <algorithm>
#include <array>
#include <filesystem>
#include <limits>
#include <map>
#include <numeric>
#include <set>
#include <utility>

using namespace opensn;
using namespace opensn::detail;

namespace
{

using Edge = std::pair<std::uint32_t, std::uint32_t>;

auto
Reachable(std::size_t num_cells, const std::vector<Edge>& edges)
{
  std::vector paths(num_cells, std::vector<bool>(num_cells));
  for (const auto& [u, v] : edges)
    paths.at(u).at(v) = true;
  for (std::size_t k = 0; k < num_cells; ++k)
    for (std::size_t u = 0; u < num_cells; ++u)
      for (std::size_t v = 0; v < num_cells; ++v)
        paths[u][v] = paths[u][v] or (paths[u][k] and paths[k][v]);
  return paths;
}

bool
Uniform(std::span<const CBCDFaceSlotInput> inputs)
{
  return std::ranges::all_of(
    inputs, [&](const auto& input) { return input.face.nodes == inputs.front().face.nodes; });
}

std::size_t
IndependentPrivateSlots(std::span<const CBCDFaceSlotInput> inputs,
                        std::size_t num_cells,
                        const std::vector<Edge>& edges,
                        bool include_receives)
{
  const auto paths = Reachable(num_cells, edges);
  std::vector<std::uint32_t> local;
  for (std::uint32_t id = 0; id < inputs.size(); ++id)
    if (inputs[id].face.producer != CBC_NO_FACE)
      local.push_back(id);
  std::vector<std::uint32_t> left_by_right(local.size(), CBC_NO_FACE);
  std::vector<bool> seen(local.size(), false);
  const auto match = [&](const auto& self, std::uint32_t left) -> bool
  {
    const auto reader = inputs[left].face.reader;
    for (std::size_t right = 0; right < local.size(); ++right)
    {
      const auto writer = inputs[local[right]].face.producer;
      if (seen[right] or (reader != writer and not paths.at(reader).at(writer)))
        continue;
      seen[right] = true;
      if (left_by_right[right] == CBC_NO_FACE or self(self, left_by_right[right]))
      {
        left_by_right[right] = left;
        return true;
      }
    }
    return false;
  };

  for (std::uint32_t left = 0; left < inputs.size(); ++left)
    if (include_receives or inputs[left].face.producer != CBC_NO_FACE)
    {
      std::fill(seen.begin(), seen.end(), false);
      match(match, left);
    }
  return std::ranges::count(left_by_right, CBC_NO_FACE);
}

struct JointCounts
{
  std::size_t private_slots = 0;
  std::size_t received_links = 0;
  std::size_t whole_slot_heads = 0;
};

JointCounts
CountJointSlots(std::uint32_t tasks, std::span<const CBCDFaceSlotInput> inputs)
{
  std::vector<CBCOrdinaryFace> faces;
  for (const auto& input : inputs)
    faces.push_back(input.face);
  const auto joint = BuildCBCIncomingLocalFaceSlotPlan(tasks, faces);
  JointCounts counts;
  std::vector<std::uint32_t> heads(faces.size(), CBC_NO_FACE);
  std::map<std::uint32_t, std::uint32_t> original_slot_heads;
  for (std::uint32_t id = 0; id < faces.size(); ++id)
  {
    if (faces[id].producer == CBC_NO_FACE)
    {
      heads[id] = id;
      continue;
    }
    const auto prev = joint.predecessors.at(id);
    counts.private_slots += prev == CBC_NO_FACE;
    if (prev != CBC_NO_FACE)
    {
      counts.received_links += faces[prev].producer == CBC_NO_FACE;
      heads[id] = heads[prev];
    }
    const auto [slot, inserted] =
      original_slot_heads.try_emplace(inputs[id].local_node_offset, heads[id]);
    if (not inserted and slot->second != heads[id])
      slot->second = CBC_NO_FACE;
  }
  std::set<std::uint32_t> whole_slot_heads;
  for (const auto& slot : original_slot_heads)
    if (slot.second != CBC_NO_FACE)
      whole_slot_heads.insert(slot.second);
  counts.whole_slot_heads = whole_slot_heads.size();
  return counts;
}

/// Check every chain link against the reachability matrix of the surviving cell graph.
void
CheckPlan(const CBCDFaceSlotPlan& plan,
          std::span<const CBCDFaceSlotInput> inputs,
          std::size_t num_cells,
          const std::vector<Edge>& edges,
          std::uint32_t local_nodes,
          bool keep_empty_plan_offsets = true)
{
  const auto paths = Reachable(num_cells, edges);
  const bool uniform = Uniform(inputs);
  for (std::size_t c = 0; c < num_cells; ++c)
    EXPECT_FALSE(paths[c][c]);
  ASSERT_EQ(plan.faces.size(), inputs.size());
  std::set<std::uint32_t> predecessors;
  std::map<std::uint32_t, std::pair<std::uint32_t, std::uint16_t>> private_slots;
  std::map<std::uint32_t, std::uint16_t> original_widths;
  std::set<std::uint32_t> local_chains;
  std::size_t next_chain = 0;
  for (std::uint32_t id = 0; id < inputs.size(); ++id)
  {
    SCOPED_TRACE(id);
    const auto& input = inputs[id];
    const auto& slot = plan.faces[id];
    ASSERT_LE(slot.head, id);
    if (input.face.producer == CBC_NO_FACE)
    {
      EXPECT_EQ(slot.head, id);
      EXPECT_EQ(slot.predecessor, CBC_NO_FACE);
      EXPECT_EQ(slot.private_node_offset, CBC_NO_FACE);
      EXPECT_FALSE(slot.writer_uses_launch_offset);
      if (slot.received_chain != CBC_NO_FACE)
      {
        EXPECT_EQ(slot.received_chain, next_chain++);
        ASSERT_LT(slot.received_chain, plan.received_chains.size());
        const auto& chain = plan.received_chains[slot.received_chain];
        EXPECT_EQ(chain.head, id);
        EXPECT_EQ(chain.cell, input.reader_cell);
        EXPECT_EQ(chain.incoming_ordinal, input.incoming_ordinal);
      }
      continue;
    }

    auto& width = original_widths[input.local_node_offset];
    width = std::max(width, input.face.nodes);
    if (slot.predecessor == CBC_NO_FACE)
      EXPECT_EQ(slot.head, id);
    else
    {
      ASSERT_LT(slot.predecessor, id);
      EXPECT_TRUE(predecessors.insert(slot.predecessor).second);
      const auto previous_reader = inputs[slot.predecessor].face.reader;
      const auto writer = input.face.producer;
      EXPECT_TRUE(previous_reader == writer or paths.at(previous_reader).at(writer));
      EXPECT_EQ(plan.faces[slot.predecessor].head, slot.head);
      EXPECT_EQ(plan.faces[slot.predecessor].private_node_offset, slot.private_node_offset);
      EXPECT_EQ(plan.faces[slot.predecessor].received_chain, slot.received_chain);
    }

    const auto& head = inputs[slot.head];
    if (head.face.producer == CBC_NO_FACE)
    {
      ASSERT_LT(slot.received_chain, plan.received_chains.size());
      local_chains.insert(slot.received_chain);
      EXPECT_EQ(plan.received_chains[slot.received_chain].head, slot.head);
      EXPECT_LE(input.face.nodes, head.face.nodes);
      EXPECT_EQ(slot.private_node_offset, CBC_NO_FACE);
      EXPECT_EQ(slot.writer_uses_launch_offset, input.face.producer == head.face.reader);
    }
    else
    {
      ASSERT_NE(slot.private_node_offset, CBC_NO_FACE);
      EXPECT_EQ(slot.received_chain, CBC_NO_FACE);
      EXPECT_FALSE(slot.writer_uses_launch_offset);
      auto& [owner, capacity] =
        private_slots.try_emplace(slot.private_node_offset, slot.head, 0).first->second;
      EXPECT_EQ(owner, slot.head);
      capacity = std::max(capacity, input.face.nodes);
      if (not uniform and slot.predecessor != CBC_NO_FACE)
        EXPECT_EQ(inputs[slot.predecessor].local_node_offset, input.local_node_offset);
      if (not uniform and keep_empty_plan_offsets and plan.received_chains.empty())
        EXPECT_EQ(slot.private_node_offset, input.local_node_offset);
    }
  }
  EXPECT_EQ(next_chain, plan.received_chains.size());
  EXPECT_EQ(local_chains.size(), plan.received_chains.size());

  std::uint64_t end = 0;
  for (const auto& [offset, slot] : private_slots)
  {
    EXPECT_EQ(end, offset);
    end = std::uint64_t{offset} + slot.second;
  }
  EXPECT_EQ(end, plan.private_nodes);

  ASSERT_LE(plan.private_nodes, local_nodes);
  const auto saved_nodes = local_nodes - plan.private_nodes;
  const auto num_chains = plan.received_chains.size();
  EXPECT_GE(saved_nodes, num_chains);
  if (uniform)
  {
    const auto width = inputs.empty() ? 1 : inputs.front().face.nodes;
    EXPECT_EQ(saved_nodes, width * num_chains);
  }
  // Remove one mixed-width chain from the original slots and measure the remaining width.
  for (std::size_t chain = 0; not uniform and chain < num_chains; ++chain)
  {
    auto remaining_widths = original_widths;
    for (auto& slot : remaining_widths)
      slot.second = 0;
    for (std::size_t id = 0; id < inputs.size(); ++id)
      if (inputs[id].face.producer != CBC_NO_FACE and plan.faces[id].received_chain != chain)
      {
        auto& width = remaining_widths.at(inputs[id].local_node_offset);
        width = std::max(width, inputs[id].face.nodes);
      }

    const auto remaining_nodes =
      std::accumulate(remaining_widths.begin(),
                      remaining_widths.end(),
                      std::uint64_t{0},
                      [](auto sum, const auto& slot) { return sum + slot.second; });
    EXPECT_LT(remaining_nodes, local_nodes) << "Chain " << chain << " saves no private nodes.";
    EXPECT_EQ(
      std::ranges::count_if(remaining_widths, [](const auto& slot) { return slot.second == 0; }),
      1);
  }
  for (const std::uint64_t stride : {1, 2, 64})
  {
    EXPECT_GE(sizeof(double) * saved_nodes * stride, sizeof(std::uint64_t) * num_chains);
    if (num_chains != 0 and saved_nodes * stride == num_chains)
    {
      EXPECT_EQ(stride, 1U);
      EXPECT_EQ(saved_nodes, num_chains);
    }
  }
}

struct FaceSpec
{
  std::uint32_t producer = CBC_NO_FACE, reader = CBC_NO_FACE;
  std::uint16_t nodes = 0;
  std::uint32_t offset = CBC_NO_FACE;
};

struct GraphFixture
{
  GraphFixture(std::uint32_t num_tasks, const std::vector<FaceSpec>& faces)
    : tasks(num_tasks), mesh_cells(num_tasks)
  {
    std::vector<std::uint32_t> next_ordinal(num_tasks, 0);
    std::uint32_t incidence = 0;
    for (const auto& face : faces)
    {
      CBCDFaceSlotInput input;
      input.face = {face.producer, face.reader, face.nodes};
      input.reader_cell = face.reader;
      input.reader_incidence = incidence++;
      if (face.producer == CBC_NO_FACE)
        input.incoming_ordinal = next_ordinal[face.reader]++;
      else
      {
        edges.emplace_back(face.producer, face.reader);
        input.writer_incidence = incidence++;
        input.local_node_offset = face.offset;
        local_nodes = std::max(local_nodes, face.offset + face.nodes);
      }
      inputs.push_back(input);
    }
  }

  CBCDFaceSlotPlan Plan() const
  {
    auto plan = BuildCBCDFaceSlotPlan(tasks, inputs, local_nodes);
    CheckPlan(plan, inputs, mesh_cells, edges, local_nodes);
    return plan;
  }

  std::vector<CBCDFaceSlotInput> inputs;
  std::vector<Edge> edges;
  std::uint32_t tasks;
  std::uint32_t mesh_cells;
  std::uint32_t local_nodes = 0;
};

void
SetPrivateOffsets(std::uint32_t cells, std::vector<FaceSpec>& faces)
{
  std::vector<CBCOrdinaryFace> local_faces;
  for (const auto& face : faces)
    if (face.producer != CBC_NO_FACE)
      local_faces.push_back({face.producer, face.reader, face.nodes});
  const auto plan = BuildCBCIncomingLocalFaceSlotPlan(cells, local_faces);
  const auto num_receives = faces.size() - local_faces.size();
  for (std::size_t f = 0; f < local_faces.size(); ++f)
    faces[num_receives + f].offset = plan.slot_node_offsets[plan.slots[f]];
}

JointCounts
CheckUniformOptimal(const GraphFixture& fixture, const CBCDFaceSlotPlan& plan)
{
  const auto width = fixture.inputs.empty() ? 1 : fixture.inputs.front().face.nodes;
  const auto joint = CountJointSlots(fixture.tasks, fixture.inputs);
  const auto old_slots =
    IndependentPrivateSlots(fixture.inputs, fixture.tasks, fixture.edges, false);
  const auto joint_slots =
    IndependentPrivateSlots(fixture.inputs, fixture.tasks, fixture.edges, true);
  EXPECT_EQ(fixture.local_nodes, old_slots * width);
  EXPECT_EQ(joint.private_slots, joint_slots);
  EXPECT_EQ(plan.private_nodes, joint_slots * width);
  EXPECT_EQ(plan.received_chains.size(), old_slots - joint_slots);

  const auto num_receives = std::ranges::count_if(
    fixture.inputs, [](const auto& input) { return input.face.producer == CBC_NO_FACE; });
  const auto compact = TryBuildUniformCBCDFaceSlotPlan(fixture.tasks, fixture.inputs);
  if (num_receives == 0)
    EXPECT_FALSE(compact);
  else
  {
    EXPECT_TRUE(compact);
    if (compact)
    {
      CheckPlan(
        *compact, fixture.inputs, fixture.mesh_cells, fixture.edges, fixture.local_nodes, false);
      EXPECT_EQ(compact->private_nodes, joint_slots * width);
      EXPECT_EQ(compact->received_chains.size(), old_slots - joint_slots);
    }
  }
  return joint;
}

std::uint32_t
ExactMixedCost(const GraphFixture& fixture)
{
  const auto& inputs = fixture.inputs;
  const auto paths = Reachable(fixture.mesh_cells, fixture.edges);
  struct Chain
  {
    std::uint32_t reader;
    std::uint16_t width;
  };
  const auto first_local = std::ranges::find_if(
    inputs, [](const CBCDFaceSlotInput& input) { return input.face.producer != CBC_NO_FACE; });
  const auto receives = static_cast<std::size_t>(first_local - inputs.begin());
  std::vector<Chain> private_chains(inputs.size() - receives);
  std::vector<std::uint32_t> receive_readers(receives, CBC_NO_FACE);
  auto best = fixture.local_nodes;
  const auto can_link = [&](auto reader, auto writer)
  { return reader == writer or paths.at(reader).at(writer); };
  const auto visit =
    [&](const auto& self, std::size_t id, std::uint32_t cost, std::size_t num_private) -> void
  {
    if (cost >= best)
      return;
    if (id == inputs.size())
    {
      best = cost;
      return;
    }
    const auto& face = inputs[id].face;
    for (std::size_t head = 0; head < receives; ++head)
    {
      const auto previous = receive_readers[head];
      const auto reader = previous == CBC_NO_FACE ? inputs[head].face.reader : previous;
      if (face.nodes <= inputs[head].face.nodes and can_link(reader, face.producer))
      {
        receive_readers[head] = face.reader;
        self(self, id + 1, cost + (previous == CBC_NO_FACE), num_private);
        receive_readers[head] = previous;
      }
    }
    for (std::size_t slot = 0; slot < num_private; ++slot)
    {
      const auto previous = private_chains[slot];
      if (can_link(previous.reader, face.producer))
      {
        const auto width = std::max(previous.width, face.nodes);
        private_chains[slot] = {face.reader, width};
        self(self, id + 1, cost + width - previous.width, num_private);
        private_chains[slot] = previous;
      }
    }
    private_chains[num_private] = {face.reader, face.nodes};
    self(self, id + 1, cost + face.nodes, num_private + 1);
  };
  visit(visit, receives, 0, 0);
  return best;
}

GraphFixture
BoxGraph(const std::array<int, 3>& direction)
{
  constexpr std::array dims{3, 2, 2};
  const auto task = [&](const std::array<int, 3>& point) -> std::uint32_t
  {
    std::uint32_t id = 0;
    for (std::size_t axis = 0; axis < dims.size(); ++axis)
    {
      const auto position = direction[axis] > 0 ? point[axis] : dims[axis] - 1 - point[axis];
      id = id * dims[axis] + position;
    }
    return id;
  };
  std::vector<FaceSpec> inputs, locals;
  for (int x = 0; x < dims[0]; ++x)
    for (int y = 0; y < dims[1]; ++y)
      for (int z = 0; z < dims[2]; ++z)
      {
        const std::array cell{x, y, z};
        for (std::size_t axis = 0; axis < dims.size(); ++axis)
        {
          auto previous = cell;
          previous[axis] -= direction[axis];
          if (previous[axis] < 0 or previous[axis] >= dims[axis])
            inputs.push_back({CBC_NO_FACE, task(cell), 4});
          else
            locals.push_back({task(previous), task(cell), 4});
        }
      }

  std::ranges::sort(inputs, {}, &FaceSpec::reader);
  std::ranges::sort(locals, {}, &FaceSpec::producer);
  inputs.insert(inputs.end(), locals.begin(), locals.end());
  constexpr std::uint32_t cells = dims[0] * dims[1] * dims[2];
  SetPrivateOffsets(cells, inputs);
  return {cells, inputs};
}

struct MeshEdge
{
  std::uint32_t writer, reader;
  std::uint16_t nodes;
  bool tangent = false;
};

struct MeshFixture
{
  MeshFixture(std::vector<int> owners, std::vector<MeshEdge> edges)
    : grid(Mesh::New()), owners(std::move(owners)), edges(std::move(edges))
  {
    std::vector<std::shared_ptr<Cell>> cells;
    for (std::size_t id = 0; id < this->owners.size(); ++id)
    {
      auto cell = std::make_shared<Cell>(CellType::POLYHEDRON, CellType::POLYHEDRON);
      cell->global_id = id;
      cell->partition_id = this->owners[id];
      grid->AddGlobalCell(cell);
      cells.push_back(std::move(cell));
    }

    std::uint64_t vertex = 0;
    for (const auto& [u, v, nodes, tangent] : this->edges)
    {
      sides.emplace_back(cells[u]->faces.size(), cells[v]->faces.size());
      CellFace outgoing;
      outgoing.has_neighbor = true;
      outgoing.neighbor_id = v;
      outgoing.normal = tangent ? Vector3{0, 1, 0} : Vector3{1, 0, 0};
      outgoing.vertex_ids.resize(nodes);
      std::iota(outgoing.vertex_ids.begin(), outgoing.vertex_ids.end(), vertex);
      vertex += nodes;
      auto incoming = outgoing;
      incoming.neighbor_id = u;
      incoming.normal *= -1.0;
      std::ranges::reverse(incoming.vertex_ids);
      cells[u]->faces.push_back(outgoing);
      cells[v]->faces.push_back(incoming);
    }
    for (const auto& cell : cells)
    {
      CellFace boundary;
      boundary.normal = {-1, 0, 0};
      boundary.vertex_ids = {vertex++};
      cell->faces.push_back(boundary);
    }
  }

  std::vector<CellFaceNodalMapping> Mappings() const
  {
    std::vector<CellFaceNodalMapping> mappings(grid->GetLocalCellCount());
    for (const auto& cell : grid->GetLocalCells())
      for (const auto& face : cell->faces)
      {
        std::vector<short> perm(face.vertex_ids.size());
        std::iota(perm.rbegin(), perm.rend(), short{0});
        const auto adj = face.has_neighbor ? face.GetNeighborAdjacentFaceIndex(grid.get()) : -1;
        mappings[cell->local_id].emplace_back(adj, perm, perm);
      }
    return mappings;
  }

  std::shared_ptr<Mesh> grid;
  std::vector<int> owners;
  std::vector<MeshEdge> edges;
  std::vector<std::pair<unsigned int, unsigned int>> sides;
};

struct ObservedPlan
{
  std::vector<CBCDFaceSlotInput> inputs;
  CBCDFaceSlotPlan plan;
};

ObservedPlan
CheckMeshPlan(const MeshFixture& mesh,
              const CBC_SPDS& spds,
              const std::set<std::size_t>& cuts,
              int rank,
              bool check_bad_census = false)
{
  const auto& grid = *mesh.grid;
  const auto cells = grid.GetLocalCellCount();
  const auto& offsets = spds.GetCellFaceOffsets();
  const auto& order = spds.GetLocalSubgrid();
  std::vector<std::uint32_t> tasks(cells);
  for (std::uint32_t i = 0; i < order.size(); ++i)
    tasks[order[i]] = i;
  std::vector<Edge> edges;
  std::vector<CBCDReceiveFace> receives;
  std::vector<std::uint32_t> incoming_offsets(cells + 1, 0);
  std::map<std::uint32_t, std::uint32_t> expected_writers;
  for (std::size_t e = 0; e < mesh.edges.size(); ++e)
  {
    const auto& edge = mesh.edges[e];
    if (edge.tangent or cuts.contains(e) or mesh.owners[edge.reader] != rank)
      continue;
    const auto r = static_cast<std::uint32_t>(grid.GetGlobalCell(edge.reader).local_id);
    const auto [f, g] = mesh.sides[e];
    const auto reader = offsets[r] + g;
    if (mesh.owners[edge.writer] != rank)
    {
      receives.push_back({reader, {0, r, edge.nodes}});
      ++incoming_offsets[r + 1];
      expected_writers.emplace(reader, CBC_NO_FACE);
    }
    else
    {
      const auto w = static_cast<std::uint32_t>(grid.GetGlobalCell(edge.writer).local_id);
      edges.emplace_back(tasks[w], tasks[r]);
      expected_writers.emplace(reader, offsets[w] + f);
    }
  }
  std::partial_sum(incoming_offsets.begin(), incoming_offsets.end(), incoming_offsets.begin());
  std::ranges::sort(receives, {}, &CBCDReceiveFace::incidence);
  for (std::uint32_t i = 0; i < receives.size(); ++i)
    receives[i].launch.face_index = i;

  const auto maps = mesh.Mappings();
  if (check_bad_census and receives.size() >= 2)
  {
    auto wrong = receives;
    std::swap(wrong[0].launch.face_index, wrong[1].launch.face_index);
    EXPECT_THROW(CollectCBCDFaceSlotInputs(spds, maps, wrong, incoming_offsets), std::logic_error);
  }
  auto inputs = CollectCBCDFaceSlotInputs(spds, maps, receives, incoming_offsets);
  EXPECT_EQ(inputs.size(), expected_writers.size());
  for (const auto& input : inputs)
  {
    const auto local = input.reader_cell;
    EXPECT_EQ(input.face.reader, tasks.at(local));
    const auto found = expected_writers.find(input.reader_incidence);
    EXPECT_NE(found, expected_writers.end());
    if (found != expected_writers.end())
    {
      EXPECT_EQ(input.writer_incidence, found->second);
      expected_writers.erase(found);
    }
  }
  EXPECT_TRUE(expected_writers.empty());
  const auto local_nodes =
    BuildCBCDFacePrivateSlots(static_cast<std::uint32_t>(order.size()), inputs);
  auto plan = BuildCBCDFaceSlotPlan(static_cast<std::uint32_t>(order.size()), inputs, local_nodes);
  CheckPlan(plan, inputs, cells, edges, local_nodes);
  if (Uniform(inputs) and not inputs.empty())
  {
    const auto width = inputs.front().face.nodes;
    EXPECT_EQ(local_nodes, width * IndependentPrivateSlots(inputs, cells, edges, false));
    EXPECT_EQ(plan.private_nodes, width * IndependentPrivateSlots(inputs, cells, edges, true));
  }
  return {std::move(inputs), std::move(plan)};
}

void
CheckRealMesh(const std::string& name, const std::shared_ptr<Mesh>& grid)
{
  const auto num_cells = grid->GetLocalCellCount();
  const auto neighbors =
    std::make_shared<const SPDSFaceNeighborInfoVec>(BuildSPDSFaceNeighborInfo(*grid));
  std::vector<CellFaceNodalMapping> mappings(num_cells);
  for (const auto& cell : grid->GetLocalCells())
    for (const auto& face : cell->faces)
    {
      std::vector<short> permutation;
      int adjacent = -1;
      if (face.has_neighbor)
      {
        adjacent = face.GetNeighborAdjacentFaceIndex(grid.get());
        grid->FindAssociatedVertices(face, permutation);
      }
      mappings[cell->local_id].emplace_back(adjacent, permutation, std::vector<short>{});
    }

  const std::array directions{
    Vector3{1.0, 0.7, 0.3}, Vector3{-0.4, 1.0, 0.8}, Vector3{0.5, -0.2, -1.0}};
  for (std::size_t ordering = 0; ordering < directions.size(); ++ordering)
  {
    SCOPED_TRACE(name + " ordering " + std::to_string(ordering));
    auto spds = std::make_shared<CBC_SPDS>(
      static_cast<int>(ordering), directions[ordering], grid, neighbors, true);
    CBC_SPDS::BreakCycles({spds}, *neighbors, std::array{0});
    RunSweepSetupCollectively(
      [&]
      {
        const auto& order = spds->GetLocalSubgrid();
        const auto& face_offsets = spds->GetCellFaceOffsets();
        const auto& orientation = spds->GetCellFaceOrientations();
        std::vector<CBCDReceiveFace> receives;
        std::vector<std::uint32_t> incoming_offsets(num_cells + 1, 0);
        std::vector<std::uint32_t> tasks(num_cells);
        for (std::uint32_t id = 0; id < order.size(); ++id)
          tasks[order[id]] = id;
        std::vector<Edge> edges;
        for (const auto& cell : grid->GetLocalCells())
        {
          const auto c = static_cast<std::uint32_t>(cell->local_id);
          for (const auto reader : spds->GetLocalSuccessors(c))
            edges.emplace_back(tasks[c], tasks[reader]);
          for (unsigned int f = 0; f < cell->faces.size(); ++f)
          {
            const auto& face = cell->faces[f];
            if (orientation[c][f] == FaceOrientation::INCOMING and face.has_neighbor and
                not face.IsNeighborLocal(grid.get()) and not spds->IsDelayedRemoteFace(c, f))
              receives.push_back({face_offsets[c] + f,
                                  {static_cast<std::uint32_t>(receives.size()),
                                   c,
                                   static_cast<std::uint16_t>(face.vertex_ids.size())}});
          }
          incoming_offsets[c + 1] = static_cast<std::uint32_t>(receives.size());
        }

        auto inputs = CollectCBCDFaceSlotInputs(*spds, mappings, receives, incoming_offsets);
        const auto tasks_count = static_cast<std::uint32_t>(num_cells);
        const auto old_nodes = BuildCBCDFacePrivateSlots(tasks_count, inputs);
        const auto plan = BuildCBCDFaceSlotPlan(tasks_count, inputs, old_nodes);
        CheckPlan(plan, inputs, num_cells, edges, old_nodes);
        EXPECT_EQ(inputs.size() - receives.size(), edges.size());
        const auto joint = CountJointSlots(tasks_count, inputs);
        if (Uniform(inputs) and not inputs.empty())
          EXPECT_EQ(plan.private_nodes, joint.private_slots * inputs.front().face.nodes);
      },
      "CBC");
  }
}

} // namespace

TEST(CBCDFaceSlotPlan, EmptyAndNoReceives)
{
  const GraphFixture empty(0, {});
  EXPECT_TRUE(empty.Plan().faces.empty());
  const GraphFixture local(3, {{0, 1, 4, 0}, {1, 2, 4, 0}});
  const auto plan = local.Plan();
  EXPECT_TRUE(plan.received_chains.empty());
  EXPECT_EQ(plan.faces.at(1).predecessor, 0U);
}

TEST(CBCDFaceSlotPlan, ForkAndSameCellWrite)
{
  const GraphFixture fixture(
    5, {{CBC_NO_FACE, 0, 4}, {0, 1, 4, 0}, {0, 2, 4, 4}, {1, 3, 4, 0}, {2, 4, 4, 4}});
  const auto plan = fixture.Plan();
  ASSERT_FALSE(plan.received_chains.empty());
  EXPECT_EQ(plan.private_nodes, 4U);
  const bool left = plan.faces.at(1).head == 0;
  EXPECT_NE(left, plan.faces.at(2).head == 0);
  EXPECT_EQ(plan.faces.at(left ? 3 : 4).predecessor, left ? 1U : 2U);
  EXPECT_EQ(plan.received_chains.size(), 1U);
  EXPECT_TRUE(plan.faces.at(left ? 1 : 2).writer_uses_launch_offset);
  EXPECT_FALSE(plan.faces.at(left ? 3 : 4).writer_uses_launch_offset);
  CheckUniformOptimal(fixture, plan);
}

TEST(CBCDFaceSlotPlan, TwoReceivesAndTwoFacesBetweenCells)
{
  const GraphFixture fixture(
    2, {{CBC_NO_FACE, 0, 4}, {CBC_NO_FACE, 0, 4}, {0, 1, 4, 0}, {0, 1, 4, 4}});
  const auto plan = fixture.Plan();
  ASSERT_FALSE(plan.received_chains.empty());
  EXPECT_EQ(plan.private_nodes, 0U);
  ASSERT_LT(plan.faces.at(2).head, 2U);
  ASSERT_LT(plan.faces.at(3).head, 2U);
  EXPECT_NE(plan.faces.at(2).head, plan.faces.at(3).head);
  ASSERT_EQ(plan.received_chains.size(), 2U);
  EXPECT_EQ(plan.received_chains[0].incoming_ordinal, 0U);
  EXPECT_EQ(plan.received_chains[1].incoming_ordinal, 1U);
}

TEST(CBCDFaceSlotPlan, OversizedFaceStartsPrivateSuffix)
{
  const GraphFixture fixture(6,
                             {{CBC_NO_FACE, 0, 3},
                              {CBC_NO_FACE, 4, 8},
                              {0, 1, 2, 0},
                              {1, 2, 5, 2},
                              {2, 3, 4, 2},
                              {4, 5, 8, 7}});
  const auto plan = fixture.Plan();
  ASSERT_FALSE(plan.received_chains.empty());
  EXPECT_EQ(plan.private_nodes, 5U);
  EXPECT_EQ(plan.faces.at(2).head, 0U);
  EXPECT_EQ(plan.faces.at(3).predecessor, CBC_NO_FACE);
  EXPECT_EQ(plan.faces.at(4).predecessor, 3U);
  EXPECT_EQ(plan.faces.at(5).head, 1U);
}

TEST(CBCDFaceSlotPlan, OneValueSlotPaysForItsAddress)
{
  const GraphFixture fixture(2, {{CBC_NO_FACE, 0, 1}, {0, 1, 1, 0}});
  const auto plan = fixture.Plan();
  EXPECT_EQ(plan.received_chains.size(), 1U);
  EXPECT_EQ(plan.private_nodes, 0U);
}

TEST(CBCDFaceSlotPlan, RejectsAWidthFittingHeadThatSavesNothing)
{
  const GraphFixture fixture(6,
                             {{CBC_NO_FACE, 0, 3},
                              {CBC_NO_FACE, 4, 8},
                              {0, 1, 2, 0},
                              {1, 2, 5, 0},
                              {2, 3, 4, 0},
                              {4, 5, 8, 5}});
  const auto plan = fixture.Plan();
  ASSERT_EQ(plan.received_chains.size(), 1U);
  EXPECT_EQ(plan.received_chains.front().head, 1U);
  EXPECT_EQ(plan.faces.at(0).received_chain, CBC_NO_FACE);
  EXPECT_EQ(plan.faces.at(2).head, 2U);
  EXPECT_EQ(plan.faces.at(3).predecessor, 2U);
  EXPECT_EQ(plan.private_nodes, 5U);

  const GraphFixture equal_capacity(3, {{CBC_NO_FACE, 1, 1}, {0, 1, 1, 0}, {1, 2, 1, 0}});
  const auto local = equal_capacity.Plan();
  EXPECT_TRUE(local.received_chains.empty());
  EXPECT_EQ(local.faces.at(2).predecessor, 1U);
  CheckUniformOptimal(equal_capacity, local);
}

TEST(CBCDFaceSlotPlan, MixedReceiveTakesACompleteOldSlot)
{
  const GraphFixture fixture(4, {{CBC_NO_FACE, 0, 4}, {0, 1, 4, 0}, {1, 2, 5, 4}, {2, 3, 4, 0}});
  const auto plan = fixture.Plan();
  ASSERT_EQ(plan.received_chains.size(), 1U);
  EXPECT_EQ(plan.private_nodes, 5U);
  EXPECT_EQ(plan.faces.at(1).head, 0U);
  EXPECT_EQ(plan.faces.at(2).private_node_offset, 0U);
  EXPECT_EQ(plan.faces.at(3).predecessor, 1U);
}

TEST(CBCDFaceSlotPlan, MixedSameCellTakesWidestFittingSlot)
{
  const GraphFixture fixture(2, {{CBC_NO_FACE, 0, 5}, {0, 1, 4, 0}, {0, 1, 5, 4}});
  const auto plan = fixture.Plan();
  ASSERT_EQ(plan.received_chains.size(), 1U);
  EXPECT_EQ(plan.private_nodes, 4U);
  EXPECT_EQ(plan.faces.at(2).predecessor, 0U);
  EXPECT_EQ(ExactMixedCost(fixture), 5U);
}

TEST(CBCDFaceSlotPlan, MixedSpareReceiveUsesSurvivingDependency)
{
  std::vector<FaceSpec> faces{{CBC_NO_FACE, 0, 3}, {0, 1, 6}, {0, 2, 5}, {1, 2, 6}, {1, 3, 3}};
  SetPrivateOffsets(4, faces);
  const GraphFixture reachable(4, faces);
  const auto plan = reachable.Plan();
  ASSERT_EQ(plan.received_chains.size(), 1U);
  EXPECT_EQ(plan.faces.at(4).predecessor, 0U);
  EXPECT_FALSE(plan.faces.at(4).writer_uses_launch_offset);
  EXPECT_EQ(plan.private_nodes + plan.received_chains.size(), ExactMixedCost(reachable));

  faces.erase(faces.begin() + 1);
  SetPrivateOffsets(4, faces);
  const GraphFixture cut(4, faces);
  const auto after = cut.Plan();
  EXPECT_TRUE(after.received_chains.empty());
  EXPECT_EQ(after.private_nodes, cut.local_nodes);
}

TEST(CBCDFaceSlotPlan, MixedNoReceivesKeepPrivateSlots)
{
  const GraphFixture fixture(3, {{0, 1, 5, 0}, {0, 1, 4, 5}, {1, 2, 3, 0}});
  const auto plan = fixture.Plan();
  EXPECT_TRUE(plan.received_chains.empty());
  EXPECT_EQ(plan.private_nodes, 9U);
  EXPECT_EQ(plan.faces.at(2).predecessor, 0U);
}

TEST(CBCDFaceSlotPlan, UniformGridInThreeDirections)
{
  for (const auto& direction :
       std::array{std::array{1, 1, 1}, std::array{-1, 1, -1}, std::array{1, -1, -1}})
  {
    const auto fixture = BoxGraph(direction);
    const auto plan = fixture.Plan();
    EXPECT_FALSE(plan.received_chains.empty());
    CheckUniformOptimal(fixture, plan);
  }
}

TEST(CBCDFaceSlotPlan, MixedUsesWiderReceiveThatFits)
{
  const GraphFixture fixture(2, {{CBC_NO_FACE, 0, 8}, {CBC_NO_FACE, 0, 2}, {0, 1, 8, 0}});
  const auto plan = fixture.Plan();
  ASSERT_EQ(plan.received_chains.size(), 1U);
  EXPECT_EQ(plan.received_chains.front().head, 0U);
  EXPECT_EQ(plan.private_nodes, 0U);
}

TEST(CBCDFaceSlotPlan, RejectsFlowNetworkBeyondItsIndexRange)
{
  GraphFixture fixture(2, {{CBC_NO_FACE, 0, 4}, {0, 1, 4, 0}});
  EXPECT_EQ(fixture.Plan().received_chains.size(), 1U);
  // A sparse descriptor list can exceed the flow network's vertex limit without allocating it.
  fixture.tasks = std::numeric_limits<std::uint32_t>::max() - 1;
  EXPECT_THROW(fixture.Plan(), std::length_error);
}

TEST(CBCDFaceSlotPlan, ReceiveOnlyRankHasAPlan)
{
  const GraphFixture fixture(2, {{CBC_NO_FACE, 0, 4}, {CBC_NO_FACE, 1, 4}});
  const auto compact = TryBuildUniformCBCDFaceSlotPlan(fixture.tasks, fixture.inputs);
  if (not compact.has_value())
    FAIL() << "Expected a compact plan";
  CheckPlan(*compact, fixture.inputs, fixture.mesh_cells, fixture.edges, 0);
  EXPECT_EQ(compact->private_nodes, 0U);
  EXPECT_TRUE(compact->received_chains.empty());
}

TEST(CBCDFaceSlotPlan, UniformBankLimitAppliesAfterTheReceives)
{
  // Each pair of tasks has one local face of 65535 nodes. Without receives, the private bank
  // needs 65538 * 65535 nodes, which exceeds the 32-bit offset range.
  constexpr std::uint32_t pairs = 65538;
  constexpr std::uint16_t width = std::numeric_limits<std::uint16_t>::max();
  const auto build = [&](std::uint32_t num_receives)
  {
    std::vector<CBCOrdinaryFace> faces;
    faces.reserve(num_receives + pairs);
    for (std::uint32_t pair = 0; pair < num_receives; ++pair)
      faces.push_back({CBC_NO_FACE, 2 * pair, width});
    for (std::uint32_t pair = 0; pair < pairs; ++pair)
      faces.push_back({2 * pair, 2 * pair + 1, width});
    return BuildCBCUniformIncomingLocalFacePredecessors(2 * pairs, faces, num_receives);
  };
  const auto private_slots = [](const std::vector<std::uint32_t>& predecessors, std::uint32_t first)
  { return std::count(predecessors.begin() + first, predecessors.end(), CBC_NO_FACE); };

  // A receive at every writer leaves no private slot.
  const auto covered = build(pairs);
  EXPECT_EQ(private_slots(covered, pairs), 0);
  for (std::uint32_t pair = 0; pair < pairs; ++pair)
    EXPECT_EQ(covered[pairs + pair], pair);
  // One receive leaves 65537 * 65535 = 2^32 - 1 private nodes, which fits.
  EXPECT_EQ(private_slots(build(1), 1), pairs - 1);
  EXPECT_THROW(build(0), std::length_error);
}

TEST(CBCDFaceSlotPlan, MixedCoverUsesEveryFittingReceive)
{
  // The wide slot fits no receive. Both narrow slots start at task 1, which task 0 reaches.
  const GraphFixture fixture(5,
                             {{CBC_NO_FACE, 0, 2},
                              {CBC_NO_FACE, 0, 2},
                              {0, 1, 4, 0},
                              {1, 2, 4, 0},
                              {1, 3, 2, 4},
                              {1, 4, 2, 6}});
  const auto plan = fixture.Plan();
  EXPECT_EQ(plan.private_nodes, 4U);
  EXPECT_EQ(plan.received_chains.size(), 2U);
  EXPECT_EQ(plan.private_nodes + plan.received_chains.size(), ExactMixedCost(fixture));
}

TEST(CBCDFaceSlotPlan, EqualTerminalSlotsFollowReceiveOrder)
{
  // Both receives fit both width-four slots at task 1. Receive 1 can reach
  // task 1 through the edge 0 -> 1. The tie assigns receive 0 first.
  const std::array<CBCOrdinaryFace, 3> faces{{{CBC_NO_FACE, 1, 4}, {CBC_NO_FACE, 0, 4}, {0, 1, 4}}};
  const std::array<CBCPrivateSlot, 2> slots{{{1, 4}, {1, 4}}};
  const std::vector<std::uint32_t> expected{0, 1};
  EXPECT_EQ(CoverCBCSlotsWithReceives(2, faces, 2, slots), expected);
}

TEST(CBCDFaceSlotPlan, MixedCoverPrefersWideSlots)
{
  // The receive fits both slots. Covering the wide slot saves more private nodes.
  const GraphFixture fixture(3, {{CBC_NO_FACE, 0, 6}, {0, 1, 2, 0}, {0, 2, 6, 2}});
  const auto plan = fixture.Plan();
  ASSERT_EQ(plan.received_chains.size(), 1U);
  EXPECT_EQ(plan.faces.at(2).head, 0U);
  EXPECT_EQ(plan.private_nodes, 2U);
}

TEST(CBCDFaceSlotPlan, ReplansUncompactedPrivateSlots)
{
  const GraphFixture fixture(3, {{CBC_NO_FACE, 2, 1}, {0, 1, 1, 0}, {1, 2, 1, 1}});
  const auto joint = CountJointSlots(fixture.tasks, fixture.inputs);
  EXPECT_EQ(joint.private_slots, 1U);
  const auto plan = BuildCBCDFaceSlotPlan(fixture.tasks, fixture.inputs, fixture.local_nodes);
  EXPECT_TRUE(plan.received_chains.empty());
  EXPECT_EQ(plan.private_nodes, 1U);
  EXPECT_EQ(plan.faces.at(2).predecessor, 1U);
  EXPECT_EQ(plan.faces.at(2).private_node_offset, 0U);
}

TEST(CBCDFaceSlotPlan, InvalidOrdinalReachesEveryRank)
{
  GraphFixture fixture(2, {{CBC_NO_FACE, 0, 4}, {0, 1, 4, 0}});
  if (mpi_comm.rank() == 0)
    fixture.inputs.front().incoming_ordinal = 1;
  EXPECT_THROW(RunSweepSetupCollectively([&] { fixture.Plan(); }, "CBC"), SweepSetupError);
}

TEST(CBCDFaceSlotPlan, RejectsReceiveOrdinalOutsideHeadField)
{
  constexpr std::uint32_t largest = std::numeric_limits<std::uint16_t>::max();
  std::vector<CBCDFaceSlotInput> inputs(largest + 2);
  for (std::uint32_t id = 0; id < inputs.size(); ++id)
    inputs[id] = {{CBC_NO_FACE, 0, 1}, CBC_NO_FACE, id, 0, id};
  EXPECT_THROW(BuildCBCDFaceSlotPlan(1, inputs, 0), std::length_error);
}

TEST(CBCDFaceSlotPlan, AcyclicOrderingAndDistinctMeshIncidences)
{
  const auto rank = mpi_comm.rank();
  MeshFixture mesh({rank, rank, rank}, {{0, 1, 3}, {0, 1, 3}, {1, 2, 3}, {0, 2, 1, true}});
  const auto neighbors =
    std::make_shared<const SPDSFaceNeighborInfoVec>(BuildSPDSFaceNeighborInfo(*mesh.grid));
  for (const bool allow_cycles : {false, true})
  {
    const CBC_SPDS spds(0, Vector3{1, 0, 0}, mesh.grid, neighbors, allow_cycles);
    EXPECT_TRUE(spds.GetLocalSweepFAS().empty());
    const auto observed = CheckMeshPlan(mesh, spds, {}, rank);
    EXPECT_TRUE(observed.plan.received_chains.empty());
    EXPECT_EQ(observed.inputs.size(), 3U);
  }
}

TEST(CBCDFaceSlotPlan, RejectsMismatchedLocalIncidencesAndNodeOrder)
{
  const auto rank = mpi_comm.rank();
  const MeshFixture mesh({rank, rank}, {{0, 1, 3}, {0, 1, 3}});
  const auto neighbors =
    std::make_shared<const SPDSFaceNeighborInfoVec>(BuildSPDSFaceNeighborInfo(*mesh.grid));
  const CBC_SPDS spds(0, Vector3{1, 0, 0}, mesh.grid, neighbors, false);
  const std::array<std::uint32_t, 3> incoming_offsets{};
  const auto maps = mesh.Mappings();
  EXPECT_NO_THROW(CollectCBCDFaceSlotInputs(spds, maps, {}, incoming_offsets));

  const auto replace_reader_map = [&](int adjacent, const std::vector<short>& permutation)
  {
    auto invalid = maps;
    invalid[1].clear();
    invalid[1].emplace_back(adjacent, permutation, permutation);
    for (std::size_t f = 1; f < maps[1].size(); ++f)
      invalid[1].push_back(maps[1][f]);
    EXPECT_THROW(CollectCBCDFaceSlotInputs(spds, invalid, {}, incoming_offsets), std::logic_error);
  };
  replace_reader_map(1, {2, 1, 0});
  replace_reader_map(0, {0, 1, 2});
}

TEST(CBCDFaceSlotPlan, RejectsTwoLocalFacesWithTheSameNeighborFace)
{
  const auto rank = mpi_comm.rank();
  const MeshFixture mesh({rank, rank}, {{0, 1, 3}, {0, 1, 3}});
  for (std::uint32_t c = 0; c < 2; ++c)
  {
    auto& cell = mesh.grid->GetLocalCell(c);
    cell.faces[1].vertex_ids = cell.faces[0].vertex_ids;
  }
  const auto neighbors =
    std::make_shared<const SPDSFaceNeighborInfoVec>(BuildSPDSFaceNeighborInfo(*mesh.grid));
  const auto maps = mesh.Mappings();
  ASSERT_EQ(maps[0][0].associated_face_, 0);
  ASSERT_EQ(maps[0][1].associated_face_, 0);
  try
  {
    ValidateCBCDFaceSlotTopology(*mesh.grid, maps, *neighbors);
    ADD_FAILURE() << "The topology check accepted two faces with the same neighbor face.";
  }
  catch (const std::logic_error& error)
  {
    EXPECT_NE(std::string(error.what()).find("cell 0, face 1"), std::string::npos);
  }
}

TEST(CBCDFaceSlotPlan, OnlyPathDisappearsAfterLocalCycleCut)
{
  const bool distributed = mpi_comm.size() >= 2;
  const auto rank = mpi_comm.rank();
  const std::vector<int> owners{0, 0, 0, distributed ? 1 : 0};
  const std::vector<MeshEdge> acyclic{{0, 1, 1}, {1, 2, 4}, {3, 0, 4}};
  MeshFixture before(owners, acyclic);
  const auto before_neighbors =
    std::make_shared<const SPDSFaceNeighborInfoVec>(BuildSPDSFaceNeighborInfo(*before.grid));
  const CBC_SPDS intact(0, Vector3{1, 0, 0}, before.grid, before_neighbors, false);
  const auto old = CheckMeshPlan(before, intact, {}, rank);
  EXPECT_TRUE(Reachable(3, {{0, 1}, {1, 2}})[0][1]);
  if (distributed and rank == 0)
  {
    ASSERT_EQ(old.plan.received_chains.size(), 1U);
    EXPECT_EQ(old.plan.faces.back().head, 0U);
  }

  auto cyclic = acyclic;
  cyclic.push_back({2, 0, 4});
  MeshFixture after(owners, cyclic);
  const auto after_neighbors =
    std::make_shared<const SPDSFaceNeighborInfoVec>(BuildSPDSFaceNeighborInfo(*after.grid));
  const CBC_SPDS cut(0, Vector3{1, 0, 0}, after.grid, after_neighbors, true);
  EXPECT_FALSE(Reachable(3, {{1, 2}, {2, 0}})[0][1]);
  const auto observed = CheckMeshPlan(after, cut, {0}, rank);
  if (rank == 0)
  {
    EXPECT_EQ(cut.GetLocalSweepFAS(), (std::vector<Edge>{{0, 1}}));
    EXPECT_TRUE(observed.plan.received_chains.empty());
  }
}

TEST(CBCDFaceSlotPlan, RemoteCycleKeepsOrdinaryOrdinalsInBothMeshOrders)
{
  if (mpi_comm.size() < 2)
    GTEST_SKIP() << "The remote cycle requires two ranks.";
  const auto rank = mpi_comm.rank();
  for (const bool lagged_first : {false, true})
  {
    SCOPED_TRACE(lagged_first);
    std::vector<MeshEdge> edges{{3, 0, 4}, {4, 0, 4}, {2, 0, 1}, {0, 2, 4}, {0, 1, 4}};
    if (lagged_first)
      std::rotate(edges.begin(), edges.begin() + 2, edges.begin() + 3);
    const std::size_t cut_index = lagged_first ? 0 : 2;
    MeshFixture mesh({0, 0, 1, 1, 1}, std::move(edges));
    const auto neighbors =
      std::make_shared<const SPDSFaceNeighborInfoVec>(BuildSPDSFaceNeighborInfo(*mesh.grid));
    const auto spds = std::make_shared<CBC_SPDS>(0, Vector3{1, 0, 0}, mesh.grid, neighbors, true);
    CBC_SPDS::BreakCycles({spds}, *neighbors, std::array{0});
    RunSweepSetupCollectively(
      [&]
      {
        const auto observed = CheckMeshPlan(mesh, *spds, {cut_index}, rank, true);
        EXPECT_EQ(spds->GetRemoteCycleFaces().size(), rank < 2 ? 1U : 0U);
        if (rank != 0)
          return;
        ASSERT_EQ(observed.inputs.size(), 3U);
        EXPECT_EQ(observed.inputs[0].reader_incidence, lagged_first ? 1U : 0U);
        EXPECT_EQ(observed.inputs[1].reader_incidence, lagged_first ? 2U : 1U);
        EXPECT_EQ(observed.inputs[0].incoming_ordinal, 0U);
        EXPECT_EQ(observed.inputs[1].incoming_ordinal, 1U);
        EXPECT_EQ(observed.plan.received_chains.size(), 1U);
      },
      "CBC");
  }
}

TEST(CBCDFaceSlotPlan, RealDistributedMeshes)
{
  if (mpi_comm.size() < 2)
    GTEST_SKIP() << "These meshes use several rank partitions.";
  const auto meshes = std::filesystem::path(OPENSN_TEST_ROOT) / "assets" / "mesh";
  CheckRealMesh("tet", BuildMeshFromFile(meshes / "uncollided_cube_coarse.msh"));
  CheckRealMesh("hex", BuildBoxMesh(1.0, 3, 0.0));
  CheckRealMesh("prism", BuildExtrudedMeshFromFile(meshes / "two_triangles_valid.msh", 2.0, 6));
  CheckRealMesh("mixed", BuildMeshFromFile(meshes / "gmsh_hybrid_v22.msh"));
}
