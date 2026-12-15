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
  SPMD_ThreadPool pool(2);
  std::array<int, 2> calls{};
  pool.AssignTask([&](std::size_t i) { ++calls[i]; });
  pool.Run(0);
  pool.Run(0);
  pool.Run(1);
  pool.WaitAll();
  EXPECT_EQ(calls[0], 2);
  EXPECT_EQ(calls[1], 1);

  pool.ExecuteBatch([&](std::size_t i) { calls[i] += 3; });
  EXPECT_EQ(calls[0], 5);
  EXPECT_EQ(calls[1], 4);
  pool.WaitAll();
}

TEST(SPMDThreadPool, SameSizeResizeKeepsCallableAndStopAllowsRestart)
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
}

TEST(SPMDThreadPool, EmptyPoolRetainsCallableWithoutInvokingIt)
{
  SPMD_ThreadPool pool;
  int calls = 0;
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
