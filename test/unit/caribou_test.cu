// SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#include "framework/gpu/device_binding.h"
#include "caribou/main.hpp"
#include <gtest/gtest.h>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <memory>
#include <new>
#include <span>
#include <stdexcept>
#include <utility>

namespace opensn::test
{

TEST(CaribouMemoryUsage, TransfersAndReleasesTrackedDeviceAllocations)
{
  if (GetVisibleGPUIDs().empty())
    GTEST_SKIP() << "This test requires a GPU.";

  using Memory = caribou::DeviceMemory<int>;
  const auto live = [] { return caribou::get_device_memory_usage().live_bytes; };
  const auto baseline = live();

  Memory first(2);
  Memory second(3);
  EXPECT_EQ(live(), baseline + 5 * sizeof(int));
  EXPECT_GE(caribou::get_device_memory_usage().peak_bytes, live());

  Memory moved(std::move(first));
  EXPECT_EQ(moved.size(), 2);
  second = std::move(moved);
  EXPECT_EQ(live(), baseline + 2 * sizeof(int));

  std::shared_ptr<int> shared = std::move(second);
  EXPECT_EQ(live(), baseline + 2 * sizeof(int));
  shared.reset();
  EXPECT_EQ(live(), baseline);

  Memory original(2);
  Memory adopted(original.release(), 2);
  EXPECT_EQ(live(), baseline);
  adopted.reset();
  EXPECT_EQ(live(), baseline);
}

TEST(CaribouMemoryUsage, RejectsOverflowWithoutChangingUsage)
{
  const auto before = caribou::get_device_memory_usage();
  constexpr auto overflow = std::numeric_limits<std::size_t>::max() / sizeof(int) + 1;
  EXPECT_THROW((void)caribou::DeviceMemory<int>(overflow), std::bad_array_new_length);
  const auto after = caribou::get_device_memory_usage();
  EXPECT_EQ(after.live_bytes, before.live_bytes);
  EXPECT_EQ(after.peak_bytes, before.peak_bytes);
}

TEST(CaribouCopy, EmptySpans)
{
  EXPECT_NO_THROW(caribou::copy<int>(nullptr, std::span<const int>{}));
  EXPECT_NO_THROW(caribou::copy<int>(std::span<int>{}, nullptr));
}

} // namespace opensn::test
