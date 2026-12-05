// SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep/spds/cbc.h"
#include "framework/mesh/mesh/mesh.h"
#include "framework/runtime.h"
#include "gtest/gtest.h"
#include <boost/graph/topological_sort.hpp>
#include <algorithm>
#include <cstdint>
#include <iterator>
#include <numeric>
#include <unordered_map>
#include <set>
#include <utility>
#include <vector>

using namespace opensn;

namespace
{

using CellPair = std::pair<std::uint32_t, std::uint32_t>;

// Ring of cells with two faces to each successor. Each face has the same weight in nodes.
std::vector<CBC_SPDS::LocalFaceEdge>
DoubledFaceRing(std::uint32_t num_cells, double weight)
{
  std::vector<CBC_SPDS::LocalFaceEdge> face_edges;
  for (std::uint32_t c = 0; c < num_cells; ++c)
    for (int copy = 0; copy < 2; ++copy)
      face_edges.push_back({c, (c + 1) % num_cells, weight});
  return face_edges;
}

bool
IsAcyclic(const Graph& graph)
{
  std::vector<Vertex> order;
  try
  {
    // An explicit color map avoids analyzer false positives in Boost's shared_array map.
    std::vector<boost::default_color_type> colors(boost::num_vertices(graph), boost::white_color);
    boost::topological_sort(graph,
                            std::back_inserter(order),
                            boost::color_map(boost::make_iterator_property_map(
                              colors.begin(), boost::get(boost::vertex_index, graph)))); // NOLINT
  }
  catch (const boost::not_a_dag&)
  {
    return false;
  }
  return true;
}

} // namespace

TEST(CBCSPDSCycleRemovalTest, ParallelFacesAreLaggedAsOneCellPair)
{
  // Use ring sizes below and above MAX_EXACT_FAS_SCC_SIZE to test both methods for the FAS.
  // If the greedy method receives separate parallel faces, it lists a pair once per face.
  for (const std::uint32_t n : {6U, 12U, 13U, 21U})
  {
    Graph graph(n);
    const auto fas = CBC_SPDS::RemoveLocalCellCycles(graph, DoubledFaceRing(n, 4.0));
    EXPECT_EQ(fas.size(), 1U) << "ring of " << n << " cells";
    EXPECT_EQ(std::set<CellPair>(fas.begin(), fas.end()).size(), fas.size())
      << "ring of " << n << " cells";
    EXPECT_TRUE(IsAcyclic(graph)) << "ring of " << n << " cells";
    EXPECT_EQ(boost::num_edges(graph), n - 1) << "ring of " << n << " cells";
  }
}

TEST(CBCSPDSCycleRemovalTest, ParallelFaceWeightsAreSummed)
{
  // Cells 0 and 1 share two faces of 3 nodes from 0 to 1 and one face of 4 nodes from 1 to 0.
  // Each face from 0 to 1 has a smaller weight than the reverse face. Their sum is larger.
  Graph graph(2);
  const auto fas = CBC_SPDS::RemoveLocalCellCycles(graph, {{0, 1, 3.0}, {0, 1, 3.0}, {1, 0, 4.0}});
  EXPECT_EQ(fas, (std::vector<CellPair>{{1, 0}}));
  EXPECT_TRUE(IsAcyclic(graph));
}

TEST(CBCCycleSelection, IndependentCellComponents)
{
  const std::unordered_map<std::uint64_t, int> owners{
    {0, 0}, {1, 1}, {2, 0}, {3, 1}, {4, 0}, {5, 1}};
  const std::vector<CBC_SPDS::CellEdge> edges{{0, 1, 0, 0, 2},
                                              {1, 0, 1, 1, 6},
                                              {2, 3, 0, 0, 8},
                                              {3, 2, 1, 1, 3},
                                              {4, 5, 0, 0, 4},
                                              {1, 2, 2, 2, 7}};
  const auto cuts = CBC_SPDS::SelectRemoteCycleFaces(owners, edges, 2);
  ASSERT_EQ(cuts.size(), 2U);
  EXPECT_EQ(cuts[0].upwind, 0U);
  EXPECT_EQ(cuts[0].downwind, 1U);
  EXPECT_EQ(cuts[1].upwind, 3U);
  EXPECT_EQ(cuts[1].downwind, 2U);
}

TEST(CBCCycleSelection, ApproximateComponentUsesCheaperValidCut)
{
  std::unordered_map<std::uint64_t, int> owners;
  std::vector<CBC_SPDS::CellEdge> edges;
  for (int rank = 0; rank < 13; ++rank)
  {
    owners.emplace(rank, rank);
    edges.push_back({static_cast<std::uint64_t>(rank),
                     static_cast<std::uint64_t>((rank + 1) % 13),
                     0,
                     0,
                     rank == 0   ? 24U
                     : rank == 1 ? 20U
                                 : 4U});
  }
  owners.emplace(13, 0);
  owners.emplace(14, 1);
  edges.insert(
    edges.end(),
    {{1, 0, 1, 1, 4}, {2, 0, 1, 2, 8}, {2, 1, 2, 1, 16}, {13, 14, 0, 0, 12}, {14, 13, 1, 1, 16}});
  const auto cuts = CBC_SPDS::SelectRemoteCycleFaces(owners, edges, 13);
  const auto cost =
    std::accumulate(cuts.begin(),
                    cuts.end(),
                    0U,
                    [](auto total, const auto& face) { return total + face.face_nodes; });
  EXPECT_EQ(cost, 36U);
  // Each cut must name one input face with its cells, face indices, and node count.
  const auto same_face = [](const CBC_SPDS::CellEdge& a, const CBC_SPDS::CellEdge& b)
  {
    return a.upwind == b.upwind and a.downwind == b.downwind and a.upwind_face == b.upwind_face and
           a.downwind_face == b.downwind_face and a.face_nodes == b.face_nodes;
  };
  for (const auto& cut : cuts)
    EXPECT_TRUE(std::ranges::any_of(edges, [&](const auto& edge) { return same_face(cut, edge); }));
  Graph graph(owners.size());
  for (const auto& edge : edges)
    if (std::ranges::none_of(cuts, [&](const auto& cut) { return same_face(cut, edge); }))
      boost::add_edge(edge.upwind, edge.downwind, graph);
  EXPECT_TRUE(IsAcyclic(graph));
}
