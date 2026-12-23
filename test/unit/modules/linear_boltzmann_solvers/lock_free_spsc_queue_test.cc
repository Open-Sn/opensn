// SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep/communicators/lock_free_spsc_queue.h"
#include "gtest/gtest.h"
#include <algorithm>
#include <array>

namespace opensn::test
{

TEST(CBCDOutgoingFaceQueue, PublishesOnlyCompletedEntries)
{
  LockFreeSPSCQueue<int> queue(3);
  auto space = queue.GetAppendSpace();
  ASSERT_EQ(space.size(), 3U);
  space[0] = 1;
  space[1] = 2;
  EXPECT_TRUE(queue.Take().empty());

  queue.PublishThrough(space.data() + 2);
  const auto first = queue.Take();
  EXPECT_TRUE(std::ranges::equal(first, std::array{1, 2}));

  space = queue.GetAppendSpace();
  ASSERT_EQ(space.size(), 1U);
  space.front() = 3;
  EXPECT_TRUE(queue.Take().empty());
  queue.PublishThrough(space.data() + 1);
  EXPECT_TRUE(std::ranges::equal(queue.Take(), std::array{3}));
  EXPECT_TRUE(std::ranges::equal(first, std::array{1, 2}));

  queue.Reset();
  EXPECT_EQ(queue.GetAppendSpace().size(), 3U);
  EXPECT_TRUE(queue.Take().empty());
}

} // namespace opensn::test
