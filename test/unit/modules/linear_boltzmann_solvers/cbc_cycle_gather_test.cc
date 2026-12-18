// SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#include "framework/runtime.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep/spds/cbc_cycle_gather.h"
#include <gtest/gtest.h>
#include <cstdint>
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
    const auto words_from = [all_empty](int source)
    {
      return (not all_empty and source % 2 == 0)
               ? std::vector<std::uint64_t>{static_cast<std::uint64_t>(source), 42}
               : std::vector<std::uint64_t>{};
    };
    detail::CBCPackets packets;
    if (auto words = words_from(rank); not words.empty())
      packets.emplace(owner, std::move(words));
    const std::array owners{owner, owner};
    const auto gathered = detail::GatherCBCCycleWords(mpi_comm, packets, owners);
    detail::CBCPackets expected;
    if (rank == owner)
      for (int source = 0; source < size; ++source)
        if (auto words = words_from(source); not words.empty())
          expected.emplace(source, std::move(words));
    EXPECT_EQ(gathered, expected);
  }
}

} // namespace opensn
