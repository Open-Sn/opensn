// SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep/scheduler/spmd_threadpool.h"
#include <gtest/gtest.h>
#include <array>
#include <memory>

namespace opensn
{
namespace
{

TEST(SPMDThreadPool, RepeatedRequestsAndTaskReplacement)
{
  // OPENSN_NUM_THREADS can limit the pool to one worker
  SPMD_ThreadPool pool(2);
  const std::size_t num_workers = pool.GetSize();
  ASSERT_GE(num_workers, 1);
  ASSERT_LE(num_workers, 2);
  std::array<int, 2> calls{};
  pool.AssignTask([&](std::size_t i) { ++calls[i]; });
  pool.Run(0);
  for (std::size_t i = 0; i < num_workers; ++i)
    pool.Run(i);
  pool.WaitAll();
  EXPECT_EQ(calls[0], 2);
  EXPECT_EQ(calls[1], num_workers == 2 ? 1 : 0);

  pool.ExecuteBatch([&](std::size_t i) { calls[i] += 3; });
  EXPECT_EQ(calls[0], 5);
  EXPECT_EQ(calls[1], num_workers == 2 ? 4 : 0);
  pool.WaitAll();
}

TEST(SPMDThreadPool, ResizeAndStopPreserveTheCallable)
{
  SPMD_ThreadPool pool(1);
  int calls = 0;
  pool.AssignTask([&](std::size_t) { ++calls; });
  pool.Resize(1);
  pool.Run(0);
  pool.WaitAll();
  EXPECT_EQ(calls, 1);
  pool.Stop();
  pool.Stop();
  EXPECT_EQ(pool.GetSize(), 0);
  pool.Resize(1);
  pool.ExecuteBatch([&](std::size_t) { ++calls; });
  EXPECT_EQ(calls, 2);

  pool.Stop();
  calls = 0;
  auto owner = std::make_shared<int>(0);
  std::weak_ptr<int> borrowed = owner;
  pool.ExecuteBatch(
    [owner, &calls](std::size_t)
    {
      ++*owner;
      ++calls;
    });
  owner.reset();
  pool.Stop();
  EXPECT_FALSE(borrowed.expired());
  EXPECT_EQ(calls, 0);
  pool.AssignTask([](std::size_t) {});
  EXPECT_TRUE(borrowed.expired());
}

} // namespace
} // namespace opensn
