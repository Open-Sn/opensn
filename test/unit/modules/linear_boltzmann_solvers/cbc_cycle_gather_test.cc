// SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#include "framework/runtime.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep/spds/cbc_cycle_gather.h"
#include <gtest/gtest.h>
#include <cstdint>
#include <vector>

namespace opensn
{

TEST(CBCCycleGatherTest, GathersInRankOrderOnOwnerOnly)
{
  const auto rank = mpi_comm.rank();
  const auto size = mpi_comm.size();
  const auto owner = size - 1;
  const auto words_from = [](int source)
  {
    return (source % 2 == 0) ? std::vector<std::uint64_t>{static_cast<std::uint64_t>(source), 42}
                             : std::vector<std::uint64_t>{};
  };
  const auto gathered = detail::GatherCBCCycleWords(mpi_comm, words_from(rank), owner);
  if (rank != owner)
  {
    EXPECT_TRUE(gathered.values.empty());
    EXPECT_TRUE(gathered.counts.empty());
    EXPECT_TRUE(gathered.offsets.empty());
    return;
  }

  ASSERT_EQ(gathered.counts.size(), size);
  ASSERT_EQ(gathered.offsets.size(), size);
  for (int source = 0; source < size; ++source)
  {
    const auto words = gathered.From(source);
    EXPECT_EQ((std::vector<std::uint64_t>{words.begin(), words.end()}), words_from(source));
  }
  EXPECT_EQ(gathered.values.size(), 2 * ((size + 1) / 2));
}

TEST(CBCCycleGatherTest, GathersEmptyInput)
{
  const auto size = mpi_comm.size();
  const auto owner = size - 1;
  const auto gathered = detail::GatherCBCCycleWords(mpi_comm, {}, owner);
  EXPECT_TRUE(gathered.values.empty());
  if (mpi_comm.rank() == owner)
  {
    EXPECT_EQ(gathered.counts, std::vector<std::uint64_t>(size));
    EXPECT_EQ(gathered.offsets, std::vector<std::size_t>(size));
  }
  else
  {
    EXPECT_TRUE(gathered.counts.empty());
    EXPECT_TRUE(gathered.offsets.empty());
  }
}

} // namespace opensn
