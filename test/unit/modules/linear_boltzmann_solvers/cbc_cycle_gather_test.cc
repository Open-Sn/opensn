// SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#include "framework/runtime.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep/spds/cbc_cycle_gather.h"
#include <gtest/gtest.h>
#include <cstdint>
#include <map>
#include <set>
#include <stdexcept>
#include <vector>

#include <array>
#include <utility>

namespace opensn
{

TEST(CBCCycleGatherTest, GathersInRankOrderOnOwnerOnly)
{
  const auto rank = mpi_comm.rank();
  const auto size = mpi_comm.size();
  const auto owner = size - 1;
  for (const bool all_empty : {false, true})
  {
    SCOPED_TRACE(all_empty);
    const auto WordsFrom = [all_empty](int source)
    {
      return (not all_empty and source % 2 == 0)
               ? std::vector<std::uint64_t>{static_cast<std::uint64_t>(source), 42}
               : std::vector<std::uint64_t>{};
    };
    detail::CBCPackets packets;
    if (auto words = WordsFrom(rank); not words.empty())
      packets.emplace(owner, std::move(words));
    const std::array owners{owner, owner};
    const auto gathered = detail::GatherCBCCycleWords(mpi_comm, packets, owners);
    detail::CBCPackets expected;
    if (rank == owner)
      for (int source = 0; source < size; ++source)
        if (auto words = WordsFrom(source); not words.empty())
          expected.emplace(source, std::move(words));
    EXPECT_EQ(gathered, expected);
  }
}

// Ranks 0 and 1 form a cycle. Ranks 2 and 3 are only downstream or upstream of it.
TEST(CBCRankGraphTest, FindsNeighborsOnCycles)
{
  const detail::RankEdges edges{{0, 1}, {1, 0}, {1, 2}, {3, 0}};
  const std::map<int, std::set<int>> expected{{0, {1}}, {1, {0}}};
  EXPECT_EQ(detail::FindCyclicRankNeighbors(edges, edges), expected);
}

// If a face is missing on one rank only, just one of the two ranks reports the edge.
TEST(CBCRankGraphTest, RejectsEdgeThatOnlyOneRankReports)
{
  const detail::RankEdges edges{{0, 1}, {1, 0}};
  for (const auto& missing : edges)
  {
    auto partial = edges;
    partial.erase(missing);
    EXPECT_THROW(detail::FindCyclicRankNeighbors(edges, partial), std::logic_error);
    EXPECT_THROW(detail::FindCyclicRankNeighbors(partial, edges), std::logic_error);
  }
}

} // namespace opensn
