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
    ASSERT_EQ(fas.size(), 1U) << "ring of " << n << " cells";
    ASSERT_LT(fas.front().first, n);
    EXPECT_EQ(fas.front().second, (fas.front().first + 1) % n);
    for (std::uint32_t from = 0; from < n; ++from)
    {
      const auto to = (from + 1) % n;
      EXPECT_EQ(boost::edge(from, to, graph).second, fas.front() != CellPair(from, to));
    }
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

TEST(CBCCycleSelection, RankCycleWithNoCellCycle)
{
  const std::unordered_map<std::uint64_t, int> owners{{0, 0}, {1, 1}, {2, 1}, {3, 0}};
  const std::vector<CBC_SPDS::CellEdge> edges{{0, 1, 0, 0, 4}, {2, 3, 0, 0, 4}};
  EXPECT_TRUE(CBC_SPDS::SelectRemoteCycleFaces(owners, edges, 2).empty());
}

TEST(CBCCycleSelection, CutOnlyFacesInCellCycles)
{
  const std::unordered_map<std::uint64_t, int> owners{{0, 0}, {1, 1}, {2, 0}, {3, 0}, {4, 1}};
  const std::vector<CBC_SPDS::CellEdge> edges{
    {0, 1, 0, 1, 3}, {1, 2, 0, 1, 5}, {2, 0, 0, 0, 1}, {3, 4, 0, 0, 12}};
  const auto cut = CBC_SPDS::SelectRemoteCycleFaces(owners, edges, 2);
  ASSERT_EQ(cut.size(), 1U);
  EXPECT_EQ(cut.front().upwind, 0U);
  EXPECT_EQ(cut.front().downwind, 1U);
  EXPECT_EQ(cut.front().downwind_face, 1U);
}
