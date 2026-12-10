// SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#include <gtest/gtest.h>
#include "caribou/main.hpp"
#include <cstdint>
#include <thread>
#include <utility>

namespace
{

// Other tests register the same names, so the tests use the identifiers they get.
caribou::MemoryCategory
CategoryA()
{
  return caribou::register_memory_category("test a");
}

caribou::MemoryCategory
CategoryB()
{
  return caribou::register_memory_category("test b");
}

std::uint64_t
DeviceLive(caribou::MemoryCategory category)
{
  return caribou::get_memory_usage(
           caribou::MemoryKind::device, caribou::get_current_device(), category)
    .live_bytes;
}

std::uint64_t
PinnedLive(caribou::MemoryCategory category)
{
  return caribou::get_memory_usage(
           caribou::MemoryKind::pinned_host, caribou::get_current_device(), category)
    .live_bytes;
}

} // namespace

TEST(CaribouMemory, DeviceMemoryKeepsCategoryAfterMoveAndReleasesOnReset)
{
  if (caribou::get_num_gpus() == 0)
    GTEST_SKIP() << "No GPU.";
  const auto a = CategoryA();
  const auto b = CategoryB();
  const auto a_before = DeviceLive(a);
  const auto b_before = DeviceLive(b);
  const auto process_before = caribou::get_device_memory_usage().live_bytes;

  caribou::DeviceMemory<double> moved;
  {
    const caribou::MemoryCategoryScope scope(a);
    caribou::DeviceMemory<double> memory(1000);
    EXPECT_EQ(DeviceLive(a), a_before + 8000);
    moved = std::move(memory);
  }
  // The memory keeps category a after the scope ends and after the move.
  EXPECT_EQ(DeviceLive(a), a_before + 8000);
  EXPECT_EQ(caribou::get_device_memory_usage().live_bytes, process_before + 8000);

  caribou::DeviceMemory<double> other;
  {
    const caribou::MemoryCategoryScope scope(b);
    other = caribou::DeviceMemory<double>(500);
  }
  EXPECT_EQ(DeviceLive(b), b_before + 4000);
  // A move assignment frees the old memory of the target to its own category.
  moved = std::move(other);
  EXPECT_EQ(DeviceLive(a), a_before);
  EXPECT_EQ(DeviceLive(b), b_before + 4000);
  moved.reset();
  EXPECT_EQ(DeviceLive(b), b_before);
  EXPECT_EQ(caribou::get_device_memory_usage().live_bytes, process_before);
}

TEST(CaribouMemory, ReleaseRemovesBytesFromCategory)
{
  if (caribou::get_num_gpus() == 0)
    GTEST_SKIP() << "No GPU.";
  const auto a = CategoryA();
  const auto a_before = DeviceLive(a);
  double* raw = nullptr;
  {
    const caribou::MemoryCategoryScope scope(a);
    caribou::DeviceMemory<double> memory(256);
    EXPECT_EQ(DeviceLive(a), a_before + 2048);
    raw = memory.release();
  }
  EXPECT_EQ(DeviceLive(a), a_before);
  // An adopted pointer is not counted, and its free removes nothing.
  {
    const caribou::DeviceMemory<double> adopted(raw, 256);
  }
  EXPECT_EQ(DeviceLive(a), a_before);
}

TEST(CaribouMemory, ThreadWithoutScopeCountsAsOther)
{
  if (caribou::get_num_gpus() == 0)
    GTEST_SKIP() << "No GPU.";
  const auto a = CategoryA();
  const auto device = caribou::get_current_device();
  const auto a_before = DeviceLive(a);
  const auto other_before = DeviceLive(caribou::other_memory_category);
  const caribou::MemoryCategoryScope scope(a);
  caribou::DeviceMemory<double> memory;
  std::thread(
    [&]
    {
      caribou::set_current_device(device);
      memory = caribou::DeviceMemory<double>(128);
    })
    .join();
  EXPECT_EQ(DeviceLive(a), a_before);
  EXPECT_EQ(DeviceLive(caribou::other_memory_category), other_before + 1024);
  memory.reset();
  EXPECT_EQ(DeviceLive(caribou::other_memory_category), other_before);
}

TEST(CaribouMemory, HostVectorGrowthReleasesOldBlock)
{
  if (caribou::get_num_gpus() == 0)
    GTEST_SKIP() << "No GPU.";
  const auto a = CategoryA();
  const auto device = caribou::get_current_device();
  const auto a_before = PinnedLive(a);
  {
    const caribou::MemoryCategoryScope scope(a);
    caribou::HostVector<double> values;
    values.reserve(100);
    EXPECT_EQ(PinnedLive(a), a_before + 800);
    // The reallocation allocates the new block before it frees the old one.
    values.reserve(1000);
    EXPECT_EQ(PinnedLive(a), a_before + 8000);
    EXPECT_GE(caribou::get_memory_usage(caribou::MemoryKind::pinned_host, device, a).peak_bytes,
              a_before + 8800);
  }
  EXPECT_EQ(PinnedLive(a), a_before);
}

TEST(CaribouMemory, SnapshotAtDevicePeakMatchesCategories)
{
  if (caribou::get_num_gpus() == 0)
    GTEST_SKIP() << "No GPU.";
  const auto a = CategoryA();
  const auto device = caribou::get_current_device();
  const auto usage = caribou::get_memory_usage(caribou::MemoryKind::device, device);
  // Allocate enough to make a new peak of the device total.
  const std::size_t count = (usage.peak_bytes - usage.live_bytes) / sizeof(double) + 1024;
  const caribou::MemoryCategoryScope scope(a);
  const caribou::DeviceMemory<double> memory(count);
  const auto peak = caribou::get_memory_usage(caribou::MemoryKind::device, device).peak_bytes;
  EXPECT_EQ(peak, caribou::get_memory_usage(caribou::MemoryKind::device, device).live_bytes);
  std::uint64_t sum = 0;
  for (std::size_t id = 0; id < caribou::get_num_memory_categories(); ++id)
    sum += caribou::get_live_bytes_at_peak(
      caribou::MemoryKind::device, device, caribou::MemoryCategory{static_cast<std::uint16_t>(id)});
  EXPECT_EQ(sum, peak);
  EXPECT_EQ(caribou::get_live_bytes_at_peak(caribou::MemoryKind::device, device, a), DeviceLive(a));
}

TEST(CaribouMemory, MemoryInfoGivesTotal)
{
  if (caribou::get_num_gpus() == 0)
    GTEST_SKIP() << "No GPU.";
  const auto info = caribou::get_memory_info(caribou::get_current_device());
  EXPECT_GT(info.total_bytes, 0);
  if (info.free_bytes)
    EXPECT_LE(*info.free_bytes, info.total_bytes);
}
