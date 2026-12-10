// SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep/sweep_setup_error.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep/spds/cbc.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep/fluds/cbc_fluds.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep/fluds/cbc_fluds_common_data.h"
#include "framework/mesh/mesh/mesh.h"
#include "framework/runtime.h"
#include "gtest/gtest.h"
#include <algorithm>
#include <numeric>
#include <random>
#include <memory>
#include <stdexcept>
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

TEST(CBCSetupValidation, EmptyFLUDSRequiresFinalization)
{
  auto mesh = Mesh::New();
  CBC_SPDS spds(
    0, Vector3{1, 0, 0}, mesh, std::make_shared<const SPDSFaceNeighborInfoVec>(), false);
  const std::vector<CellFaceNodalMapping> mappings;
  const auto common = CBC_FLUDSCommonData::MakeAlpha(spds, mappings);
  EXPECT_THROW((CBC_FLUDS(1, 1, *common)), std::logic_error);
  common->FinalizeBeta();
  EXPECT_NO_THROW((CBC_FLUDS(1, 1, *common)));
}

namespace
{
// Check a graph given as per-cell successor lists. The check takes them in CSR form.
std::string
CheckListGraph(const std::vector<std::uint64_t>& ids,
               const std::vector<std::vector<std::uint32_t>>& successors,
               const std::vector<CBC_SPDS::BoundaryEdge>& incoming,
               const std::vector<CBC_SPDS::BoundaryEdge>& outgoing)
{
  std::vector<std::uint32_t> offsets(1, 0), flat;
  for (const auto& row : successors)
  {
    flat.insert(flat.end(), row.begin(), row.end());
    offsets.push_back(static_cast<std::uint32_t>(flat.size()));
  }
  return CBC_SPDS::CheckGlobalCellGraph(ids, offsets, flat, incoming, outgoing);
}

// Derive each rank's local DAG and boundary faces from the reference graph.
std::string
CheckGraph(const std::vector<int>& owners,
           const std::vector<std::pair<unsigned int, unsigned int>>& edges)
{
  std::vector<std::uint64_t> ids;
  std::vector<unsigned int> local(owners.size());
  for (unsigned int c = 0; c < owners.size(); ++c)
    if (owners[c] == mpi_comm.rank())
    {
      local[c] = static_cast<unsigned int>(ids.size());
      ids.push_back(c);
    }
  std::vector<std::vector<std::uint32_t>> successors(ids.size());
  std::vector<CBC_SPDS::BoundaryEdge> incoming, outgoing;
  for (const auto& [u, v] : edges)
  {
    if (owners[u] == mpi_comm.rank())
    {
      if (owners[v] == mpi_comm.rank())
        successors[local[u]].push_back(local[v]);
      else
        outgoing.push_back({local[u], owners[v], v});
    }
    if (owners[v] == mpi_comm.rank() and owners[u] != mpi_comm.rank())
      incoming.push_back({local[v], owners[u], u});
  }
  return CheckListGraph(ids, successors, incoming, outgoing);
}

// Use a depth-first search, not the peel that CheckGlobalCellGraph uses.
// An edge to a cell on the active search path closes a cycle.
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
  const auto visit = [&](const auto& self, unsigned int cell) -> bool
  {
    marks[cell] = Mark::ACTIVE;
    for (const auto& [u, v] : edges)
      if (u == cell and (marks[v] == Mark::ACTIVE or (marks[v] == Mark::NEW and self(self, v))))
        return true;
    marks[cell] = Mark::DONE;
    return false;
  };
  for (unsigned int c = 0; c < n; ++c)
    if (marks[c] == Mark::NEW and visit(visit, c))
      return true;
  return false;
}
} // namespace

TEST(CBCGlobalCellGraph, EmptyAndAcyclicRankGraph)
{
  EXPECT_TRUE(CheckGraph({}, {}).empty());
  EXPECT_TRUE(CheckGraph({0, 0, mpi_comm.size() - 1}, {{0, 1}, {1, 2}}).empty());
}

TEST(CBCGlobalCellGraph, CyclicRankQuotientIsAccepted)
{
  if (mpi_comm.size() < 2)
    GTEST_SKIP() << "This test requires two ranks.";
  // The path is A -> B -> C -> D. Rank 0 owns A and D. Ranks beyond this fixture own no cells.
  EXPECT_TRUE(CheckGraph({0, 1, 1, 0}, {{0, 1}, {1, 2}, {2, 3}}).empty());
}

TEST(CBCGlobalCellGraph, GenuineCycleAndDeterministicWitness)
{
  if (mpi_comm.size() < 2)
    GTEST_SKIP() << "This test requires two ranks.";
  const auto witness = CheckGraph({0, 1, 1, 0}, {{0, 1}, {1, 2}, {2, 3}, {3, 0}});
  // From each outgoing cell, follow local predecessors to the incoming face.
  // The resulting cycle has outgoing cells 0 and 2.
  EXPECT_TRUE(witness.find("rank 1 cell 2 <- rank 0 cell 0") != std::string::npos or
              witness.find("rank 0 cell 0 <- rank 1 cell 2") != std::string::npos)
    << witness;
  EXPECT_EQ(witness, CheckGraph({0, 1, 1, 0}, {{0, 1}, {1, 2}, {2, 3}, {3, 0}}));
  std::string root = witness;
  mpi_comm.broadcast(root, 0);
  EXPECT_EQ(witness, root);
}

TEST(CBCGlobalCellGraph, MalformedGraphFailsCollectively)
{
  if (mpi_comm.size() < 2)
    GTEST_SKIP() << "This test requires two ranks.";
  const int rank = mpi_comm.rank();
  const std::vector<std::uint64_t> ids = rank < 2
                                           ? std::vector<std::uint64_t>{static_cast<unsigned>(rank)}
                                           : std::vector<std::uint64_t>{};
  std::vector<std::vector<std::uint32_t>> successors(ids.size());
  std::vector<CBC_SPDS::BoundaryEdge> incoming, outgoing;
  if (rank < 2)
  {
    const int peer = 1 - rank;
    incoming.push_back({0, peer, static_cast<unsigned>(peer)});
    outgoing = incoming;
  }
  if (rank == 1)
    successors.front().push_back(1);
  EXPECT_THROW(CheckListGraph(ids, successors, incoming, outgoing), detail::SweepSetupError);
  if (rank == 1)
  {
    successors.front().clear();
    outgoing.front().remote_cell = 2;
  }
  EXPECT_THROW(CheckListGraph(ids, successors, incoming, outgoing), detail::SweepSetupError);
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
    EXPECT_EQ(not CheckGraph(owners, edges).empty(), OracleHasCycle(owners.size(), edges)) << trial;
  }
}

TEST(CBCGlobalCellGraph, SharedLocalPaths)
{
  if (mpi_comm.size() < 2)
    GTEST_SKIP() << "This test requires two ranks.";
  // The sparse hub gives every incoming branch a path to every outgoing branch.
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
  EXPECT_TRUE(CheckGraph(owners, edges).empty());
  edges.emplace_back(3, 0); // A local edge on rank 1 closes the global cell cycle.
  EXPECT_TRUE(OracleHasCycle(owners.size(), edges));
  EXPECT_FALSE(CheckGraph(owners, edges).empty());
}

TEST(CBCSetupValidation, NonemptyFLUDSRequiresFinalization)
{
  auto mesh = Mesh::New();
  auto cell = std::make_shared<Cell>(CellType::SLAB, CellType::SLAB);
  cell->global_id = static_cast<std::uint64_t>(mpi_comm.rank());
  cell->partition_id = mpi_comm.rank();
  mesh->AddGlobalCell(cell);
  CBC_SPDS spds(0,
                Vector3{1, 0, 0},
                mesh,
                std::make_shared<const SPDSFaceNeighborInfoVec>(1),
                false,
                CBC_SPDS::TaskStorage::HOST_CSR);
  const std::vector<CellFaceNodalMapping> mappings(1);
  const auto common = CBC_FLUDSCommonData::MakeAlpha(spds, mappings);
  EXPECT_THROW((CBC_FLUDS(1, 1, *common)), std::logic_error);
}

TEST(CBCSetupValidation, RejectMissingFaceNeighborInfo)
{
  auto mesh = Mesh::New();
  EXPECT_THROW(CBC_SPDS(0, Vector3{1, 0, 0}, mesh, nullptr, false), std::invalid_argument);
}

TEST(CBCSetupValidation, RejectInvalidRemoteCutIndex)
{
  auto mesh = Mesh::New();
  CBC_SPDS spds(0, Vector3{1, 0, 0}, mesh, std::make_shared<const SPDSFaceNeighborInfoVec>(), true);
  EXPECT_NO_THROW(spds.ApplyRemoteCycleFaces({}));
  EXPECT_THROW(spds.ApplyRemoteCycleFaces({0}), std::logic_error);
}

TEST(CBCSetupValidation, ReportOneRankLocalSetupFailureOnEveryRank)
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
      "CBC");
  }
  catch (const std::logic_error& error)
  {
    message = error.what();
  }
  EXPECT_EQ(message,
            "CBC sweep setup failed on rank " + std::to_string(failed_rank) +
              ": CBC setup test failed.");
}
