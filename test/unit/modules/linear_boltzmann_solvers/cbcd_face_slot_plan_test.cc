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
  for (std::size_t u = 0; u < num_cells; ++u)
    paths[u][u] = true;
  return paths;
}

void
CheckPlan(const CBCDFaceSlotPlan& plan,
          std::span<const CBCDFaceSlotInput> inputs,
          std::size_t tasks,
          const std::vector<Edge>& edges)
{
  const auto reach = Reachable(tasks, edges);
  ASSERT_EQ(plan.faces.size(), inputs.size());
  std::vector<bool> has_writer(plan.received_chains.size());
  for (std::size_t c = 0; c < plan.received_chains.size(); ++c)
  {
    const auto& chain = plan.received_chains[c];
    ASSERT_LT(chain.head, inputs.size());
    const auto& head = inputs[chain.head];
    EXPECT_EQ(head.face.producer, CBC_NO_FACE);
    EXPECT_EQ(plan.faces[chain.head].received_chain, c);
    EXPECT_EQ(chain.incoming_ordinal, head.incoming_ordinal);
  }
  for (std::size_t i = 0; i < inputs.size(); ++i)
  {
    const auto& face = inputs[i].face;
    const auto& slot = plan.faces[i];
    const bool receive = face.producer == CBC_NO_FACE;
    if (slot.received_chain != CBC_NO_FACE)
    {
      ASSERT_LT(slot.received_chain, plan.received_chains.size());
      const auto head = plan.received_chains[slot.received_chain].head;
      EXPECT_EQ(slot.private_node_offset, CBC_NO_FACE);
      EXPECT_EQ(slot.writer_uses_launch_offset,
                not receive and face.producer == inputs[head].face.reader);
      EXPECT_LE(face.nodes, inputs[head].face.nodes);
      if (receive)
        EXPECT_EQ(i, head);
      else
        has_writer[slot.received_chain] = true;
    }
    else
    {
      EXPECT_FALSE(slot.writer_uses_launch_offset);
      if (receive)
        EXPECT_EQ(slot.private_node_offset, CBC_NO_FACE);
      else
        EXPECT_LE(std::uint64_t{slot.private_node_offset} + face.nodes, plan.private_nodes);
    }
    for (std::size_t j = 0; not receive and j < i; ++j)
    {
      const auto& earlier = plan.faces[j];
      const auto& a = inputs[j].face;
      const bool same_receive =
        slot.received_chain != CBC_NO_FACE and slot.received_chain == earlier.received_chain;
      const bool overlap =
        slot.private_node_offset != CBC_NO_FACE and earlier.private_node_offset != CBC_NO_FACE and
        earlier.private_node_offset < std::uint64_t{slot.private_node_offset} + face.nodes and
        slot.private_node_offset < std::uint64_t{earlier.private_node_offset} + a.nodes;
      if (same_receive or overlap)
        EXPECT_TRUE(reach[a.reader][face.producer]) << "Overlapping faces " << j << " and " << i;
    }
  }
  EXPECT_TRUE(std::ranges::all_of(has_writer, [](bool writer) { return writer; }));
}

std::uint32_t
FewestPrivateSlots(std::span<const CBCDFaceSlotInput> inputs,
                   const std::vector<std::vector<bool>>& reach,
                   std::array<unsigned, 4> slots)
{
  if (inputs.empty())
    return 0;
  const auto& face = inputs.front().face;
  auto next = slots;
  ++next[face.reader];
  const auto rest = inputs.subspan(1);
  const bool local = face.producer != CBC_NO_FACE;
  auto best = FewestPrivateSlots(rest, reach, next) + local;
  for (std::size_t t = 0; local and t < slots.size(); ++t)
    if (slots[t] and reach[t][face.producer])
    {
      next = slots;
      --next[t];
      ++next[face.reader];
      best = std::min(best, FewestPrivateSlots(rest, reach, next));
    }
  return best;
}

struct GraphFixture
{
  GraphFixture(std::uint32_t num_tasks, const std::vector<CBCOrdinaryFace>& faces)
    : tasks(num_tasks)
  {
    std::vector<std::uint32_t> next_ordinal(num_tasks, 0);
    std::uint32_t incidence = 0;
    for (const auto& face : faces)
    {
      CBCDFaceSlotInput input;
      input.face = face;
      input.reader_cell = face.reader;
      input.reader_incidence = incidence++;
      if (face.producer == CBC_NO_FACE)
        input.incoming_ordinal = next_ordinal[face.reader]++;
      else
      {
        edges.emplace_back(face.producer, face.reader);
        input.writer_incidence = incidence++;
      }
      inputs.push_back(input);
    }
  }

  CBCDFaceSlotPlan Plan() const
  {
    auto plan = BuildCBCDFaceSlotPlan(tasks, inputs);
    CheckPlan(plan, inputs, tasks, edges);
    return plan;
  }

  std::vector<CBCDFaceSlotInput> inputs;
  std::vector<Edge> edges;
  std::uint32_t tasks;
};

void
CheckRealMesh(const std::string& name, const std::shared_ptr<Mesh>& grid)
{
  const auto num_cells = grid->GetLocalCellCount();
  const auto neighbors =
    std::make_shared<const SPDSFaceNeighborInfoVec>(BuildSPDSFaceNeighborInfo(*grid));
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
        ASSERT_EQ(order.size(), num_cells);
        ASSERT_EQ(face_offsets.size(), num_cells + 1);
        ASSERT_EQ(orientation.size(), num_cells);
        std::vector<CBCDReceiveFace> receives;
        std::vector<std::uint32_t> incoming_offsets(num_cells + 1, 0);
        std::vector<std::uint32_t> tasks(num_cells);
        for (std::uint32_t id = 0; id < order.size(); ++id)
        {
          ASSERT_LT(order[id], num_cells);
          tasks[order[id]] = id;
        }
        std::vector<Edge> edges;
        for (const auto& cell : grid->GetLocalCells())
        {
          const auto c = static_cast<std::uint32_t>(cell->local_id);
          ASSERT_EQ(orientation[c].size(), cell->faces.size());
          for (const auto reader : spds->GetLocalSuccessors(c))
          {
            ASSERT_LT(reader, num_cells);
            edges.emplace_back(tasks[c], tasks[reader]);
          }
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

        const auto inputs = CollectCBCDFaceSlotInputs(*spds, receives, incoming_offsets);
        const auto plan = BuildCBCDFaceSlotPlan(static_cast<std::uint32_t>(num_cells), inputs);
        CheckPlan(plan, inputs, num_cells, edges);
        EXPECT_EQ(inputs.size(), receives.size() + edges.size());
        for (const auto& input : inputs)
          EXPECT_EQ(input.face.reader, tasks.at(input.reader_cell));
      },
      "CBC");
  }
}

} // namespace

TEST(CBCDFaceSlotPlan, UniformPlansOfAllSmallGraphs)
{
  for (const auto& [tasks, radix, configurations] :
       {std::array{3U, 3U, 729U}, std::array{4U, 2U, 1024U}})
    for (unsigned graph = 0; graph < configurations; ++graph)
    {
      SCOPED_TRACE(graph);
      std::vector<CBCOrdinaryFace> faces;
      auto digits = graph;
      const auto Copies = [&]()
      {
        const auto count = digits % radix;
        digits /= radix;
        return count;
      };
      for (unsigned r = 0; r < tasks; ++r)
        faces.insert(faces.end(), Copies(), {CBC_NO_FACE, r, 4});
      for (unsigned u = 0; u < tasks; ++u)
        for (unsigned v = u + 1; v < tasks; ++v)
          faces.insert(faces.end(), Copies(), {u, v, 4});
      const GraphFixture fixture(tasks, faces);
      const auto plan = fixture.Plan();
      EXPECT_EQ(plan.private_nodes,
                4 * FewestPrivateSlots(fixture.inputs, Reachable(tasks, fixture.edges), {}));
    }
}

TEST(CBCDFaceSlotPlan, MixedPlansOfAllSmallGraphs)
{
  for (std::uint16_t width = 1; width <= 3; ++width)
    for (std::uint16_t receive = 0; receive <= 3; ++receive)
    {
      SCOPED_TRACE(width * 4 + receive);
      std::vector<CBCOrdinaryFace> faces;
      if (receive)
        faces.push_back({CBC_NO_FACE, 0, receive});
      faces.push_back({0, 1, width});
      faces.push_back({0, 2, 4});
      const auto plan = GraphFixture(3, faces).Plan();
      EXPECT_EQ(plan.private_nodes, 4U + (receive >= width ? 0U : width));
      EXPECT_EQ(plan.received_chains.size(), receive >= width ? 1U : 0U);
    }
}

TEST(CBCDFaceSlotPlan, UniformBankLimitAppliesAfterTheReceives)
{
  // Each pair of tasks has one local face of 65535 nodes. Without receives, the private bank
  // needs 65538 * 65535 nodes, which exceeds the 32-bit offset range.
  constexpr std::uint32_t pairs = 65538;
  constexpr std::uint16_t width = std::numeric_limits<std::uint16_t>::max();
  const auto Build = [&](std::uint32_t num_receives)
  {
    std::vector<CBCOrdinaryFace> faces;
    faces.reserve(num_receives + pairs);
    for (std::uint32_t pair = 0; pair < num_receives; ++pair)
      faces.push_back({CBC_NO_FACE, 2 * pair, width});
    for (std::uint32_t pair = 0; pair < pairs; ++pair)
      faces.push_back({2 * pair, 2 * pair + 1, width});
    const GraphFixture fixture(2 * pairs, faces);
    return BuildCBCDFaceSlotPlan(fixture.tasks, fixture.inputs);
  };

  // A receive at every writer leaves no private slot.
  const auto covered = Build(pairs);
  EXPECT_EQ(covered.private_nodes, 0U);
  for (std::uint32_t pair = 0; pair < pairs; ++pair)
    EXPECT_EQ(covered.faces[pairs + pair].received_chain, pair);
  // One receive leaves 65537 * 65535 = 2^32 - 1 private nodes, which fits.
  EXPECT_EQ(Build(1).private_nodes, std::numeric_limits<std::uint32_t>::max());
  EXPECT_THROW(Build(0), std::length_error);
}

TEST(CBCDFaceSlotPlan, UniformHandoffsAcrossSharedCorridor)
{
  constexpr std::uint32_t width = 128;
  constexpr std::uint32_t length = 128;
  std::vector<CBCOrdinaryFace> faces(width, {CBC_NO_FACE, 0, 4});
  for (std::uint32_t task = 0; task < length; ++task)
    faces.push_back({task, task + 1, 4});
  for (std::uint32_t task = 0; task < width; ++task)
    faces.push_back({length, length + 1 + task, 4});
  const auto predecessors = BuildCBCFaceSlotPredecessors(length + 1 + width, faces);

  ASSERT_EQ(predecessors.size(), faces.size());
  // Every writer can reuse a face, and a face can hand off its slot at most once.
  std::vector<bool> used(faces.size());
  for (std::uint32_t i = width; i < faces.size(); ++i)
  {
    const auto predecessor = predecessors[i];
    ASSERT_LT(predecessor, faces.size());
    EXPECT_LE(faces[predecessor].reader, faces[i].producer);
    EXPECT_FALSE(used[predecessor]);
    used[predecessor] = true;
  }
}

TEST(CBCDFaceSlotPlan, MixedHandoffsAcrossSharedCorridor)
{
  constexpr std::uint32_t width = 128;
  constexpr std::uint32_t length = 128;
  std::vector<CBCOrdinaryFace> faces;
  faces.reserve(2 * width + length);
  const auto Nodes = [](std::uint32_t i) { return static_cast<std::uint16_t>(2 + 2 * (i % 2)); };
  for (std::uint32_t i = 0; i < width; ++i)
    faces.push_back({CBC_NO_FACE, 0, Nodes(i)});
  for (std::uint32_t task = 0; task < length; ++task)
    faces.push_back({task, task + 1, 4});
  for (std::uint32_t i = 0; i < width; ++i)
    faces.push_back({length, length + 1 + i, Nodes(i)});
  // Narrow faces go from task 0 to the end of the corridor through wide faces only.
  const GraphFixture fixture(length + 1 + width, faces);
  const auto plan = BuildCBCDFaceSlotPlan(fixture.tasks, fixture.inputs);
  EXPECT_EQ(plan.private_nodes, 0U);
  EXPECT_EQ(plan.received_chains.size(), width);
}

TEST(CBCDFaceSlotPlan, RejectsReceiveOrdinalOutsideHeadField)
{
  constexpr std::uint32_t largest = std::numeric_limits<std::uint16_t>::max();
  std::vector<CBCDFaceSlotInput> inputs(largest + 2);
  for (std::uint32_t id = 0; id < inputs.size(); ++id)
    inputs[id] = {{CBC_NO_FACE, 0, 1}, CBC_NO_FACE, id, 0, id};
  EXPECT_THROW(BuildCBCDFaceSlotPlan(1, inputs), std::length_error);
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
