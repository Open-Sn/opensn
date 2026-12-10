// SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#include "external/caribou/caribou/device_memory_usage.hpp"
#include <gtest/gtest.h>
#include <array>
#include <barrier>
#include <cstdint>
#include <limits>
#include <memory>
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

namespace
{

// The registry is per process, and other tests register the same names, so the tests use the
// identifiers they get and do not depend on their values.
std::array<caribou::MemoryCategory, 4>
TestCategories()
{
  return {caribou::register_memory_category("test a"),
          caribou::register_memory_category("test b"),
          caribou::register_memory_category("test c"),
          caribou::register_memory_category("test d")};
}

caribou::impl::TrackedMemory
Reserve(caribou::impl::MemoryAccounting& accounting, std::uint32_t device, std::uint64_t bytes)
{
  const auto memory =
    caribou::impl::make_tracked_memory(caribou::MemoryKind::device, device, bytes);
  accounting.commit(memory, accounting.reserve(memory));
  return memory;
}

} // namespace

TEST(MemoryCategory, RegistrationIsIdempotent)
{
  const auto categories = TestCategories();
  EXPECT_EQ(caribou::register_memory_category("test a"), categories[0]);
  EXPECT_NE(categories[0], categories[1]);
  EXPECT_NE(categories[0], caribou::other_memory_category);
  EXPECT_EQ(caribou::get_memory_category_name(categories[1]), "test b");
  EXPECT_EQ(caribou::get_memory_category_name(caribou::other_memory_category), "other");
}

TEST(MemoryCategory, ScopesNestAndRestore)
{
  const auto categories = TestCategories();
  EXPECT_EQ(caribou::get_current_memory_category(), caribou::other_memory_category);
  {
    const caribou::MemoryCategoryScope outer(categories[0]);
    EXPECT_EQ(caribou::get_current_memory_category(), categories[0]);
    {
      const caribou::MemoryCategoryScope inner(categories[1]);
      EXPECT_EQ(caribou::get_current_memory_category(), categories[1]);
    }
    EXPECT_EQ(caribou::get_current_memory_category(), categories[0]);
  }
  EXPECT_EQ(caribou::get_current_memory_category(), caribou::other_memory_category);
}

TEST(MemoryCategory, ScopeDoesNotReachOtherThreads)
{
  const auto categories = TestCategories();
  const caribou::MemoryCategoryScope scope(categories[0]);
  caribou::MemoryCategory worker_category = categories[0];
  std::thread([&] { worker_category = caribou::get_current_memory_category(); }).join();
  EXPECT_EQ(worker_category, caribou::other_memory_category);
}

TEST(MemoryAccounting, OutOfBoundsCategoryAndDeviceGoToOther)
{
  auto accounting = std::make_unique<caribou::impl::MemoryAccounting>();
  constexpr auto other_slot = caribou::max_memory_devices;
  {
    // An identifier that is not registered, also one past the array, counts as "other".
    const caribou::MemoryCategoryScope scope(
      caribou::MemoryCategory{static_cast<std::uint16_t>(caribou::max_memory_categories + 3)});
    const auto memory = Reserve(*accounting, caribou::max_memory_devices + 5, 64);
    EXPECT_EQ(memory.category, caribou::other_memory_category.id);
    EXPECT_EQ(memory.device_slot, other_slot);
    const auto unknown = Reserve(*accounting, caribou::unknown_memory_device, 32);
    EXPECT_EQ(unknown.device_slot, other_slot);
  }
  EXPECT_EQ(accounting->usage(caribou::MemoryKind::device, other_slot, 0).live_bytes, 96);
  EXPECT_EQ(accounting->usage(caribou::MemoryKind::device, other_slot).peak_bytes, 96);
  EXPECT_EQ(accounting->usage(caribou::MemoryKind::device, 0).peak_bytes, 0);
}

TEST(MemoryAccounting, SnapshotAtPeakEqualsCategorySum)
{
  const auto categories = TestCategories();
  auto accounting = std::make_unique<caribou::impl::MemoryAccounting>();
  const auto reserve_in = [&](caribou::MemoryCategory category, std::uint64_t bytes)
  {
    const caribou::MemoryCategoryScope scope(category);
    return Reserve(*accounting, 0, bytes);
  };
  const auto a = reserve_in(categories[0], 100);
  const auto b = reserve_in(categories[1], 300);
  accounting->release(a);
  const auto c = reserve_in(categories[2], 50);  // live 350: no new peak
  const auto d = reserve_in(categories[0], 200); // live 550: new peak
  accounting->release(b);
  const auto e = reserve_in(categories[3], 100); // live 350: no new peak

  const auto peak = accounting->usage(caribou::MemoryKind::device, 0).peak_bytes;
  EXPECT_EQ(peak, 550);
  std::uint64_t sum = 0;
  for (std::uint16_t id = 0; id < caribou::max_memory_categories; ++id)
    sum += accounting->live_bytes_at_peak(caribou::MemoryKind::device, 0, id);
  EXPECT_EQ(sum, peak);
  EXPECT_EQ(accounting->live_bytes_at_peak(caribou::MemoryKind::device, 0, categories[0].id), 200);
  EXPECT_EQ(accounting->live_bytes_at_peak(caribou::MemoryKind::device, 0, categories[1].id), 300);
  EXPECT_EQ(accounting->live_bytes_at_peak(caribou::MemoryKind::device, 0, categories[2].id), 50);
  EXPECT_EQ(accounting->live_bytes_at_peak(caribou::MemoryKind::device, 0, categories[3].id), 0);
  // The category peaks are their own high-water marks.
  EXPECT_EQ(accounting->usage(caribou::MemoryKind::device, 0, categories[0].id).peak_bytes, 200);
  EXPECT_EQ(accounting->usage(caribou::MemoryKind::device, 0, categories[3].id).peak_bytes, 100);
  for (const auto& memory : {c, d, e})
    accounting->release(memory);
  EXPECT_EQ(accounting->usage(caribou::MemoryKind::device, 0).live_bytes, 0);
}

TEST(MemoryAccounting, ConcurrentThreadsWithOwnScopes)
{
  const auto categories = TestCategories();
  auto accounting = std::make_unique<caribou::impl::MemoryAccounting>();
  constexpr int num_threads = 8;
  constexpr int num_rounds = 200;
  const auto bytes_of = [](int thread) { return static_cast<std::uint64_t>(thread + 1) * 64; };
  std::barrier allocated(num_threads);
  std::barrier freed(num_threads);
  {
    std::vector<std::jthread> threads;
    threads.reserve(num_threads);
    for (int t = 0; t < num_threads; ++t)
      threads.emplace_back(
        [&, t]
        {
          const caribou::MemoryCategoryScope scope(categories[t % categories.size()]);
          for (int round = 0; round < num_rounds; ++round)
          {
            const auto memory = Reserve(*accounting, 0, bytes_of(t));
            allocated.arrive_and_wait();
            accounting->release(memory);
            freed.arrive_and_wait();
          }
        });
  }
  std::uint64_t total = 0;
  for (std::size_t c = 0; c < categories.size(); ++c)
  {
    const auto id = categories[c].id;
    const auto expected = bytes_of(static_cast<int>(c)) + bytes_of(static_cast<int>(c) + 4);
    EXPECT_EQ(accounting->usage(caribou::MemoryKind::device, 0, id).peak_bytes, expected);
    EXPECT_EQ(accounting->usage(caribou::MemoryKind::device, 0, id).live_bytes, 0);
    total += expected;
  }
  EXPECT_EQ(accounting->usage(caribou::MemoryKind::device, 0).peak_bytes, total);
  EXPECT_EQ(accounting->usage(caribou::MemoryKind::device, 0, 0).peak_bytes, 0);
  EXPECT_EQ(accounting->usage(caribou::MemoryKind::device, 0).live_bytes, 0);
}
