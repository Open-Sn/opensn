// SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep/sweep_parallel_for.h"
#include <gtest/gtest.h>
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

// Run items [0, count). The items in `failed` throw. An item below 8 waits first, so higher
// items can fail earlier in time. Return the reported message and count the calls of each item.
std::string
RunWithFailures(std::size_t count,
                std::size_t num_threads,
                const std::set<std::size_t>& failed,
                std::vector<std::atomic<int>>& calls)
{
  try
  {
    ParallelFor(count,
                num_threads,
                [&](std::size_t item)
                {
                  ++calls[item];
                  if (item < 8)
                    std::this_thread::sleep_for(std::chrono::microseconds(200));
                  if (failed.contains(item))
                    throw std::runtime_error("item " + std::to_string(item));
                });
  }
  catch (const std::runtime_error& error)
  {
    return error.what();
  }
  return {};
}

// Run items 0 to 15. Items 6 and 9 throw. Return the message that ParallelFor reports.
std::string
FailedItemMessage(std::size_t num_threads)
{
  std::vector<std::atomic<int>> calls(16);
  return RunWithFailures(16, num_threads, {6, 9}, calls);
}
} // namespace

TEST(SweepParallelFor, ReportsTheLowestFailedItemForEachThreadCount)
{
  // Item 6 waits before it fails, so item 9 can fail first in time. A report by thread order
  // or by time gives item 9 in some runs.
  for (int trial = 0; trial < 20; ++trial)
  {
    EXPECT_EQ(FailedItemMessage(1), "item 6");
    EXPECT_EQ(FailedItemMessage(4), "item 6");
  }
}

TEST(SweepParallelFor, RunsEachItemOnce)
{
  for (std::size_t num_threads = 1; num_threads <= 8; ++num_threads)
    for (const std::size_t count : {std::size_t{0},
                                    std::size_t{1},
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
}

TEST(SweepParallelFor, RunsEachItemOnceWithMoreThreadsThanItems)
{
  for (const std::size_t count : {1U, 3U, 5U})
  {
    std::vector<std::atomic<int>> calls(count);
    ParallelFor(count, max_test_threads, [&](std::size_t item) { ++calls[item]; });
    for (const auto& item_calls : calls)
      EXPECT_EQ(item_calls.load(), 1);
  }
}

TEST(SweepParallelFor, ZeroThreadsRunNoItems)
{
  int calls = 0;
  ParallelFor(5, 0, [&](std::size_t) { ++calls; });
  EXPECT_EQ(calls, 0);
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
}

TEST(SweepParallelFor, RepeatedCallsRunEachItemOnce)
{
  const std::size_t count = 97;
  for (int call = 0; call < 50; ++call)
  {
    const std::size_t num_threads = 1 + call % 8;
    std::vector<std::atomic<int>> calls(count);
    if (call % 2 == 0)
    {
      ParallelFor(count, num_threads, [&](std::size_t item) { ++calls[item]; });
      for (const auto& item_calls : calls)
        EXPECT_EQ(item_calls.load(), 1);
    }
    else
      EXPECT_EQ(RunWithFailures(count, num_threads, {13, 50}, calls), "item 13");
  }
}

TEST(SweepParallelFor, SetupThreadCountStaysInRange)
{
  EXPECT_EQ(SetupThreadCount(0, 5), 1U);
  EXPECT_EQ(SetupThreadCount(4, 5), 4U);
  EXPECT_EQ(SetupThreadCount(8, 5), 5U);
  EXPECT_EQ(SetupThreadCount(4, 0), 0U);
}
