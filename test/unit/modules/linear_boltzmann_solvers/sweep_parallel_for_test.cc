// SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep/sweep_parallel_for.h"
#include <gtest/gtest.h>
#include <array>
#include <atomic>
#include <chrono>
#include <cstddef>
#include <set>
#include <stdexcept>
#include <string>
#include <thread>
#include <vector>

using namespace opensn;

namespace
{
constexpr std::size_t max_test_threads = 16;

// Items below 8 wait so later items can fail first.
std::string
RunWithFailures(std::size_t count,
                std::size_t num_threads,
                const std::set<std::size_t>& failed,
                std::vector<std::atomic<int>>& calls,
                SPMD_ThreadPool* pool = nullptr)
{
  try
  {
    ParallelFor(
      count,
      num_threads,
      [&](std::size_t item)
      {
        ++calls[item];
        if (item < 8)
          std::this_thread::sleep_for(std::chrono::microseconds(200));
        if (failed.contains(item))
          throw std::runtime_error("item " + std::to_string(item));
      },
      pool);
  }
  catch (const std::runtime_error& error)
  {
    return error.what();
  }
  return {};
}

} // namespace

TEST(SweepParallelFor, OneWorkerRunsOnCaller)
{
  const auto caller = std::this_thread::get_id();
  ParallelFor(3, 1, [&](std::size_t) { EXPECT_EQ(std::this_thread::get_id(), caller); });
}

TEST(SweepParallelFor, RunsEachItemOnce)
{
  for (const auto num_threads :
       std::array<std::size_t, 9>{1, 2, 3, 4, 5, 6, 7, 8, max_test_threads})
    for (const std::size_t count : {std::size_t{0},
                                    std::size_t{1},
                                    std::size_t{3},
                                    std::size_t{5},
                                    num_threads - 1,
                                    num_threads,
                                    num_threads + 1,
                                    std::size_t{10007}})
    {
      std::vector<std::atomic<int>> calls(count);
      ParallelFor(count, num_threads, [&](std::size_t item) { ++calls[item]; });
      for (std::size_t item = 0; item < count; ++item)
        EXPECT_EQ(calls[item].load(), 1) << "item " << item << ", " << num_threads << " threads";
    }

  int calls = 0;
  ParallelFor(5, 0, [&](std::size_t) { ++calls; });
  EXPECT_EQ(calls, 0);

  EXPECT_EQ(SetupThreadCount(0, 5), 1U);
  EXPECT_EQ(SetupThreadCount(4, 5), 4U);
  EXPECT_EQ(SetupThreadCount(8, 5), 5U);
  EXPECT_EQ(SetupThreadCount(4, 0), 0U);
}

TEST(SweepParallelFor, ClaimsFollowFactoringWithHalfBatches)
{
  // Chunk sizes ceil((1/2)^(j+1) N / P) for N = 1000 and P = 4, from equation (6) of
  // Flynn Hummel, Schonberg and Flynn (1992).
  const std::array<std::size_t, 9> expected{125, 63, 32, 16, 8, 4, 2, 1, 1};
  for (std::size_t batch = 0; batch < expected.size(); ++batch)
    EXPECT_EQ(FactoringChunkSize(1000, 4, batch), expected[batch]) << "batch " << batch;
  EXPECT_EQ(FactoringChunkSize(1000, 4, 200), 1U);
  EXPECT_EQ(FactoringChunkSize(0, 4, 0), 0U);

  // The claims are consecutive and cover every item once, and later claims are empty.
  for (const std::size_t num_threads : {std::size_t{2}, std::size_t{3}, std::size_t{4}})
    for (const std::size_t count : {std::size_t{1}, std::size_t{5}, std::size_t{1000}})
    {
      std::size_t next = 0;
      std::size_t claim = 0;
      for (; next < count; ++claim)
      {
        ASSERT_LT(claim, count + num_threads) << count << " items, " << num_threads << " threads";
        EXPECT_EQ(FactoringClaimStart(count, num_threads, claim), next);
        next += FactoringChunkSize(count, num_threads, claim / num_threads);
      }
      EXPECT_EQ(FactoringClaimStart(count, num_threads, claim + num_threads), count);
    }
}

TEST(SweepParallelFor, ReportsTheLowestFailedItemAndRunsTheItemsBelowIt)
{
  const std::size_t count = 64;
  const std::vector<std::set<std::size_t>> cases = {
    {0}, {1, 2}, {6, 9}, {7, 8, 40}, {30, 63}, {63}, {5, 6, 7, 8, 9, 10, 11, 12}};
  for (const auto& failed : cases)
    for (std::size_t num_threads = 1; num_threads <= 8; ++num_threads)
      for (int trial = 0; trial < 3; ++trial)
      {
        std::vector<std::atomic<int>> calls(count);
        const auto lowest = *failed.begin();
        EXPECT_EQ(RunWithFailures(count, num_threads, failed, calls),
                  "item " + std::to_string(lowest))
          << num_threads << " threads";
        for (std::size_t item = 0; item < count; ++item)
          if (item <= lowest)
            EXPECT_EQ(calls[item].load(), 1)
              << "item " << item << ", " << num_threads << " threads";
          else
            EXPECT_LE(calls[item].load(), 1)
              << "item " << item << ", " << num_threads << " threads";
      }

  const std::size_t repeated_items = 97;
  for (int call = 0; call < 50; ++call)
  {
    const std::size_t num_threads = 1 + call % 8;
    std::vector<std::atomic<int>> calls(repeated_items);
    if (call % 2 == 0)
    {
      ParallelFor(repeated_items, num_threads, [&](std::size_t item) { ++calls[item]; });
      for (const auto& item_calls : calls)
        EXPECT_EQ(item_calls.load(), 1);
    }
    else
      EXPECT_EQ(RunWithFailures(repeated_items, num_threads, {13, 50}, calls), "item 13");
  }
}

TEST(SweepParallelFor, PoolRunsEachItemOnceAndReportsTheLowestFailure)
{
  SPMD_ThreadPool pool;
  for (std::size_t num_threads = 1; num_threads <= 8; ++num_threads)
    for (const std::size_t count : {std::size_t{1}, num_threads, std::size_t{10007}})
    {
      std::vector<std::atomic<int>> calls(count);
      ParallelFor(count, num_threads, [&](std::size_t item) { ++calls[item]; }, &pool);
      for (std::size_t item = 0; item < count; ++item)
        EXPECT_EQ(calls[item].load(), 1) << "item " << item << ", " << num_threads << " threads";
    }

  for (std::size_t num_threads = 2; num_threads <= 8; ++num_threads)
  {
    std::vector<std::atomic<int>> calls(64);
    EXPECT_EQ(RunWithFailures(64, num_threads, {7, 8, 40}, calls, &pool), "item 7")
      << num_threads << " threads";
    for (std::size_t item = 0; item <= 7; ++item)
      EXPECT_EQ(calls[item].load(), 1) << "item " << item << ", " << num_threads << " threads";
  }
}

TEST(SweepParallelFor, PoolKeepsItsWorkersAcrossCalls)
{
  constexpr std::size_t num_threads = 4;
  SPMD_ThreadPool pool;
  // Thread identifiers can be reused, so count the threads that initialize a thread-local value.
  static std::atomic<std::size_t> num_started{0};
  num_started = 0;
  for (int call = 0; call < 20; ++call)
    ParallelFor(
      64,
      num_threads,
      [&](std::size_t)
      {
        [[maybe_unused]] thread_local const std::size_t id = num_started++;
        std::this_thread::sleep_for(std::chrono::microseconds(50));
      },
      &pool);
  EXPECT_GE(pool.GetSize(), 1U);
  EXPECT_LE(pool.GetSize(), num_threads - 1);
  // The pool workers and the caller run every call.
  EXPECT_LE(num_started, pool.GetSize() + 1);
}
