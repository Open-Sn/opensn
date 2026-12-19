// SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep/sweep_setup_error.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep/spds/cbc.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep/fluds/cbc_fluds.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep/fluds/cbc_fluds_common_data.h"
#include "framework/mesh/mesh/mesh.h"
#include "framework/runtime.h"
#include "gtest/gtest.h"
#include <array>
#include <optional>
#include <random>
#include <memory>
#include <new>
#include <stdexcept>
#include <string>
#include <utility>

using namespace opensn;

TEST(CBCSetupValidation, OrderingAgreement)
{
  EXPECT_NO_THROW(CBC_SPDS::CheckOrderingAgreement({}));
  const std::vector<std::uint64_t> same{0, 2, 5, 8};
  EXPECT_NO_THROW(CBC_SPDS::CheckOrderingAgreement(same));
  if (mpi_comm.size() < 2)
    return;
  auto different = same;
  if (mpi_comm.rank() == 0)
    different.pop_back();
  EXPECT_THROW(CBC_SPDS::CheckOrderingAgreement(different), std::logic_error);
  different = same;
  if (mpi_comm.rank() == 0)
    different.back() = 9;
  EXPECT_THROW(CBC_SPDS::CheckOrderingAgreement(different), std::logic_error);
  if (mpi_comm.rank() == 0)
    different.clear();
  EXPECT_THROW(CBC_SPDS::CheckOrderingAgreement(different), std::logic_error);
}

TEST(CBCSetupValidation, FLUDSRequiresFinalization)
{
  for (bool has_cells : {false, true})
  {
    SCOPED_TRACE(has_cells);
    auto mesh = Mesh::New();
    if (has_cells)
    {
      auto cell = std::make_shared<Cell>(CellType::SLAB, CellType::SLAB);
      cell->global_id = static_cast<std::uint64_t>(mpi_comm.rank());
      cell->partition_id = mpi_comm.rank();
      mesh->AddGlobalCell(cell);
    }
    CBC_SPDS spds(0,
                  Vector3{1, 0, 0},
                  mesh,
                  std::make_shared<const SPDSFaceNeighborInfoVec>(has_cells),
                  false,
                  CBC_SPDS::TaskStorage::HOST_CSR);
    const std::vector<CellFaceNodalMapping> mappings(has_cells);
    const auto common = CBC_FLUDSCommonData::MakeAlpha(spds, mappings);
    EXPECT_THROW((CBC_FLUDS(1, 1, *common)), std::logic_error);
    common->FinalizeBeta();
    EXPECT_NO_THROW((CBC_FLUDS(1, 1, *common)));
  }
}

namespace
{
std::optional<CBC_SPDS::CyclicOrdering>
CheckGraph(const std::vector<int>& owners,
           const std::vector<std::pair<unsigned int, unsigned int>>& edges,
           int ordering_owner = 0,
           bool omit_first_face = false,
           bool compare_cuts = false)
{
  auto grid = Mesh::New();
  std::vector<std::shared_ptr<Cell>> cells;
  for (std::size_t id = 0; id < owners.size(); ++id)
  {
    auto cell = std::make_shared<Cell>(CellType::POLYHEDRON, CellType::POLYHEDRON);
    cell->global_id = id;
    cell->partition_id = owners[id];
    cells.push_back(cell);
    grid->AddGlobalCell(cell);
  }
  std::uint64_t vertex = 0;
  for (const auto& [u, v] : edges)
  {
    const double direction = omit_first_face and vertex == 0 ? 0.0 : 1.0;
    CellFace outgoing;
    outgoing.has_neighbor = true;
    outgoing.neighbor_id = v;
    outgoing.normal = Vector3{direction, 0, 0};
    outgoing.vertex_ids = {vertex++};
    auto incoming = outgoing;
    incoming.neighbor_id = u;
    incoming.normal = Vector3{-direction, 0, 0};
    cells[u]->faces.push_back(outgoing);
    cells[v]->faces.push_back(incoming);
  }
  const auto neighbors =
    std::make_shared<const SPDSFaceNeighborInfoVec>(BuildSPDSFaceNeighborInfo(*grid));
  if (compare_cuts)
  {
    const std::array graph_owners{0, mpi_comm.size() - 1, 0, mpi_comm.size() - 1};
    const auto Solve = [&](std::size_t threads)
    {
      std::vector<std::shared_ptr<CBC_SPDS>> graphs;
      graphs.reserve(graph_owners.size());
      for (std::size_t g = 0; g < graph_owners.size(); ++g)
        graphs.push_back(std::make_shared<CBC_SPDS>(
          g, Vector3{1, 0, 0}, grid, neighbors, true, CBC_SPDS::TaskStorage::HOST_CSR));
      CBC_SPDS::BreakCycles(graphs, *neighbors, graph_owners, threads);
      return graphs;
    };
    const auto serial = Solve(1);
    const auto threaded = Solve(4);
    for (std::size_t g = 0; g < graph_owners.size(); ++g)
    {
      // Cutting one rank direction on the alternating ring delays both faces in it.
      const auto cuts = serial[g]->GetRemoteCycleFaces();
      EXPECT_EQ(cuts.size(), mpi_comm.rank() < 2 ? 2U : 0U);
      EXPECT_TRUE(std::ranges::equal(cuts, threaded[g]->GetRemoteCycleFaces()));
    }
  }
  const std::array orderings{std::make_shared<CBC_SPDS>(
    0, Vector3{1, 0, 0}, grid, neighbors, false, CBC_SPDS::TaskStorage::HOST_CSR)};
  const std::array graph_owners{ordering_owner};
  return CBC_SPDS::FindFirstCyclicOrdering(orderings, graph_owners, 1);
}

TEST(CBCSetupValidation, ThreadedCutsMatchSerialAcrossOwners)
{
  if (mpi_comm.size() < 2)
    GTEST_SKIP() << "This test requires two ranks.";
  EXPECT_TRUE(CheckGraph({0, 1, 0, 1}, {{0, 1}, {1, 2}, {2, 3}, {3, 0}}, 0, false, true));
}

// Depth-first search supplies an independent cycle test for the distributed peel.
bool
OracleHasCycle(unsigned int n, const std::vector<std::pair<unsigned int, unsigned int>>& edges)
{
  enum class Mark
  {
    NEW,
    ACTIVE,
    DONE
  };
  std::vector<Mark> marks(n, Mark::NEW);
  const auto Visit = [&](const auto& self, unsigned int cell) -> bool
  {
    marks[cell] = Mark::ACTIVE;
    for (const auto& [u, v] : edges)
      if (u == cell and (marks[v] == Mark::ACTIVE or (marks[v] == Mark::NEW and self(self, v))))
        return true;
    marks[cell] = Mark::DONE;
    return false;
  };
  for (unsigned int c = 0; c < n; ++c)
    if (marks[c] == Mark::NEW and Visit(Visit, c))
      return true;
  return false;
}
} // namespace

TEST(CBCGlobalCellGraph, ClassifiesGraphAndReportsLowestRemainingCell)
{
  EXPECT_FALSE(CheckGraph({}, {}));
  EXPECT_FALSE(CheckGraph({0, 0, mpi_comm.size() - 1}, {{0, 1}, {1, 2}}));
  if (mpi_comm.size() >= 2)
  {
    // A rank cycle can still be a cell path from A to D.
    EXPECT_FALSE(CheckGraph({0, 1, 1, 0}, {{0, 1}, {1, 2}, {2, 3}}));
    // Cell 0 survives the peel downstream of the cycle between cells 1 and 2.
    const auto cycle = CheckGraph({0, 0, 1}, {{1, 2}, {2, 1}, {2, 0}});
    if (cycle)
    {
      EXPECT_EQ(cycle->index, 0);
      EXPECT_EQ(cycle->lowest_remaining_cell, 0);
    }
    else
      ADD_FAILURE() << "Expected a witness for the cell cycle";
  }
}

TEST(CBCGlobalCellGraph, MalformedGraphFailsCollectively)
{
  if (mpi_comm.size() < 2)
    GTEST_SKIP() << "This test requires two ranks.";
  const auto rank = mpi_comm.rank();
  const std::vector<int> owners{0, 1};
  const std::vector<std::pair<unsigned int, unsigned int>> edges{{0, 1}, {1, 0}};
  EXPECT_THROW(CheckGraph(owners, edges, rank == 1 ? -1 : 0), detail::SweepSetupError);
  EXPECT_THROW(CheckGraph(owners, edges, 0, rank == 1), detail::SweepSetupError);
}

TEST(CBCGlobalCellGraph, IndependentOracleAndParallelFaces)
{
  if (mpi_comm.size() < 2)
    GTEST_SKIP() << "This test requires two ranks.";
  const std::vector<int> owners{0, 1, 0, 1, 0, 1};
  std::mt19937 random(673); // NOLINT(bugprone-random-generator-seed)
  for (int trial = 0; trial < 128; ++trial)
  {
    std::vector<std::pair<unsigned int, unsigned int>> edges;
    for (unsigned int u = 0; u < owners.size(); ++u)
      for (unsigned int v = 0; v < owners.size(); ++v)
        if (u != v and (owners[u] != owners[v] or u < v) and random() % 4 == 0)
        {
          edges.emplace_back(u, v);
          if (random() % 2 == 0)
            edges.emplace_back(u, v);
        }
    EXPECT_EQ(CheckGraph(owners, edges).has_value(), OracleHasCycle(owners.size(), edges)) << trial;
  }
}

TEST(CBCGlobalCellGraph, SharedLocalPaths)
{
  if (mpi_comm.size() < 2)
    GTEST_SKIP() << "This test requires two ranks.";
  constexpr unsigned int branches = 64, hub = 4 * branches;
  std::vector<int> owners(hub + 1);
  std::vector<std::pair<unsigned int, unsigned int>> edges;
  for (unsigned int i = 0; i < branches; ++i)
  {
    const auto root = 4 * i, incoming = root + 1, outgoing = root + 2, sink = root + 3;
    owners[root] = owners[sink] = 1;
    edges.insert(edges.end(),
                 {{root, incoming}, {incoming, hub}, {hub, outgoing}, {outgoing, sink}});
  }
  EXPECT_FALSE(OracleHasCycle(owners.size(), edges));
  EXPECT_TRUE(not CheckGraph(owners, edges));
  edges.emplace_back(3, 0); // A local edge on rank 1 closes the global cell cycle.
  EXPECT_TRUE(OracleHasCycle(owners.size(), edges));
  EXPECT_TRUE(CheckGraph(owners, edges));
}

TEST(CBCSetupValidation, ReportOneRankLocalSetupFailureOnEveryRank)
{
  const int failed_rank = mpi_comm.size() - 1;
  // The old buffer lost the end of any diagnostic longer than 2047 bytes.
  const std::string diagnostic = std::string(4096, 'x') + " end";
  std::string message;
  try
  {
    detail::RunSweepSetupCollectively(
      [&]
      {
        if (mpi_comm.rank() == failed_rank)
          throw std::logic_error(diagnostic);
      },
      "CBC");
  }
  catch (const detail::SweepSetupError& error)
  {
    message = error.what();
  }
  EXPECT_EQ(message,
            "CBC sweep setup failed on rank " + std::to_string(failed_rank) + ": " + diagnostic);
}

TEST(CBCSetupValidation, ReportDiagnosticAllocationFailureOnEveryRank)
{
  const int failed_rank = mpi_comm.size() - 1;
  std::string message;
  try
  {
    detail::RunSweepSetupCollectively(
      [&]
      {
        if (mpi_comm.rank() == failed_rank)
          throw std::logic_error("CBC setup test failed.");
      },
      []
      {
        // On multiple ranks, a receiver fails to prepare the report.
        if (mpi_comm.rank() == 0)
          throw std::bad_alloc();
        return std::string("CBC sweep setup failed");
      });
  }
  catch (const detail::SweepSetupError& error)
  {
    message = error.what();
  }
  EXPECT_EQ(message, "Sweep setup failed. No diagnostic is available.");
}
