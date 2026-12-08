// SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#include "external/caribou/caribou/device_memory_usage.hpp"
#include <gtest/gtest.h>
#include <array>
#include <barrier>
#include <cstdint>
#include <limits>
#include <thread>
#include <vector>

TEST(DeviceMemoryUsage, RetainsPeakAfterFree)
{
  caribou::impl::DeviceMemoryUsage usage;
  EXPECT_EQ(usage.peak_bytes(), 0);
  usage.commit(usage.reserve(128));
  usage.commit(usage.reserve(64));
  usage.release(128);
  usage.commit(usage.reserve(100));
  EXPECT_EQ(usage.peak_bytes(), 192);
  usage.release(164);
  usage.commit(usage.reserve(256));
  usage.release(256);
  EXPECT_EQ(usage.peak_bytes(), 256);
}

TEST(DeviceMemoryUsage, SuccessfulAllocationKeepsOverlapWithFree)
{
  caribou::impl::DeviceMemoryUsage usage;
  usage.commit(usage.reserve(128));

  const auto reserved_total = usage.reserve(64);
  // The 64-byte backend allocation succeeds, then the other thread frees 128 bytes
  // before the allocating thread records its peak.
  usage.release(128);
  usage.commit(reserved_total);
  EXPECT_EQ(usage.peak_bytes(), 192);
  usage.release(64);
}

TEST(DeviceMemoryUsage, FailedAllocationReleasesReservationWithoutRaisingPeak)
{
  caribou::impl::DeviceMemoryUsage usage;
  usage.commit(usage.reserve(128));

  const auto failed_total = usage.reserve(1024);
  EXPECT_EQ(failed_total, 1152);
  usage.release(1024);
  EXPECT_EQ(usage.peak_bytes(), 128);

  usage.commit(usage.reserve(64));
  EXPECT_EQ(usage.peak_bytes(), 192);
  usage.release(128 + 64);
}

TEST(DeviceMemoryUsage, CountsConcurrentAllocations)
{
  caribou::impl::DeviceMemoryUsage usage;
  constexpr int num_threads = 4;
  std::barrier allocated(num_threads);
  {
    std::array<std::jthread, num_threads> threads;
    for (auto& thread : threads)
    {
      thread = std::jthread(
        [&]
        {
          usage.commit(usage.reserve(64));
          allocated.arrive_and_wait();
          usage.release(64);
        });
    }
  }
  EXPECT_EQ(usage.peak_bytes(), num_threads * 64);
  usage.commit(usage.reserve(num_threads * 64 + 1));
  EXPECT_EQ(usage.peak_bytes(), num_threads * 64 + 1);
  usage.release(num_threads * 64 + 1);
  EXPECT_EQ(usage.live_bytes(), 0);
}

TEST(DeviceMemoryUsage, ConcurrentRoundsGiveExactPeak)
{
  // In each round, every thread allocates, all threads wait at a barrier, and then every thread
  // frees. The live count is then largest at the barrier of the round with the largest
  // allocations, and the peak is exact.
  caribou::impl::DeviceMemoryUsage usage;
  constexpr int num_threads = 8;
  constexpr int num_rounds = 500;
  constexpr int allocations_per_round = 3;
  const auto bytes_per_allocation = [](int round)
  { return static_cast<std::uint64_t>(round % 7 + 1) * 64; };
  std::barrier allocated(num_threads);
  std::barrier freed(num_threads);
  {
    std::vector<std::jthread> threads;
    threads.reserve(num_threads);
    for (int t = 0; t < num_threads; ++t)
    {
      threads.emplace_back(
        [&]
        {
          for (int round = 0; round < num_rounds; ++round)
          {
            const auto bytes = bytes_per_allocation(round);
            for (int a = 0; a < allocations_per_round; ++a)
              usage.commit(usage.reserve(bytes));
            allocated.arrive_and_wait();
            for (int a = 0; a < allocations_per_round; ++a)
              usage.release(bytes);
            freed.arrive_and_wait();
          }
        });
    }
  }
  const std::uint64_t expected_peak =
    static_cast<std::uint64_t>(num_threads) * allocations_per_round * bytes_per_allocation(6);
  EXPECT_EQ(usage.peak_bytes(), expected_peak);
  EXPECT_EQ(usage.live_bytes(), 0);
}

TEST(DeviceMemoryUsage, ReserveSaturatesWithoutThrowing)
{
  caribou::impl::DeviceMemoryUsage usage;
  constexpr auto max_bytes = std::numeric_limits<std::uint64_t>::max();
  usage.commit(usage.reserve(max_bytes - 1));
  std::uint64_t total = 0;
  EXPECT_NO_THROW(total = usage.reserve(2));
  EXPECT_EQ(total, max_bytes);
  usage.commit(total);
  EXPECT_EQ(usage.peak_bytes(), max_bytes);
  EXPECT_EQ(usage.live_bytes(), max_bytes);
  usage.release(max_bytes);
  EXPECT_EQ(usage.live_bytes(), 0);
}

TEST(DeviceMemoryUsage, UnmatchedReleaseClampsAtZero)
{
#ifndef NDEBUG
  GTEST_SKIP() << "Debug builds assert on an unmatched release.";
#else
  caribou::impl::DeviceMemoryUsage usage;
  usage.commit(usage.reserve(64));
  usage.release(64);
  usage.release(32);
  EXPECT_EQ(usage.live_bytes(), 0);
  // After the unmatched release, an allocation is still counted and does not throw.
  EXPECT_NO_THROW(usage.commit(usage.reserve(128)));
  EXPECT_EQ(usage.live_bytes(), 128);
  EXPECT_EQ(usage.peak_bytes(), 128);
  usage.release(128);
#endif
}
