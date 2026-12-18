// SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#include "framework/gpu/device_binding.h"
#include "caribou/main.hpp"
#include <gtest/gtest.h>
#include <algorithm>
#include <array>
#include <atomic>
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

TEST(CaribouEvent, WaitOnMovedFromEventAndOrderWork)
{
  if (GetVisibleGPUIDs().empty())
    GTEST_SKIP() << "This test requires a GPU.";

  caribou::Stream producer(caribou::StreamCreationFlag::NonBlocking);
  caribou::Stream consumer(caribou::StreamCreationFlag::NonBlocking);
  caribou::Event moved_from;
  caribou::Event event(std::move(moved_from));

  // The test checks a wait on a moved-from event, so it uses the event after the move.
  // NOLINTNEXTLINE(bugprone-use-after-move)
  ASSERT_NO_THROW(consumer.wait_event(moved_from));

  auto produced = std::make_shared<std::atomic<bool>>(false);
  auto observed = std::make_shared<std::atomic<bool>>(false);
  producer.add_callback([produced] { produced->store(true); });
  producer.record_event(event);
  consumer.wait_event(event);
  consumer.add_callback([produced, observed] { observed->store(produced->load()); });
  consumer.synchronize();

  EXPECT_TRUE(observed->load());
}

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

TEST(CaribouCopy, DeviceRange)
{
  if (GetVisibleGPUIDs().empty())
    GTEST_SKIP() << "This test requires a GPU.";

  constexpr auto overflow = std::numeric_limits<std::size_t>::max() / sizeof(int) + 1;
  caribou::Stream stream(caribou::StreamCreationFlag::NonBlocking);
  EXPECT_NO_THROW(caribou::copy<int>(nullptr, nullptr, 0, stream));
  EXPECT_THROW(caribou::copy<int>(nullptr, nullptr, overflow, stream), std::bad_array_new_length);
}

namespace
{

__CRB_GLOBAL_FUNC__ void
SetGridStride(caribou::Index index, int* values, std::uint32_t count)
{
  for (auto i = index.get_global_id<0>(); i < count; i += index.get_global_range<0>())
    values[i] = static_cast<int>(i);
}

#if defined(__NVCC__) || defined(__HIPCC__)
__CRB_GLOBAL_FUNC__ void
SetFirst(caribou::Index /*index*/, int* value)
{
  *value = 7;
}
#endif

} // namespace

TEST(CaribouKernel, CoversGridStrideWithACappedGrid)
{
  if (GetVisibleGPUIDs().empty())
    GTEST_SKIP() << "This test requires a GPU.";

  // A fixture whose work exceeds the chosen physical grid by one element.
  constexpr std::uint32_t grid_cap = 2;
  constexpr std::uint32_t block_threads = 4;
  constexpr std::uint32_t count = grid_cap * block_threads + 1;
  const auto grid = std::min(grid_cap, caribou::get_max_launch_blocks(block_threads));
  ASSERT_GT(grid, 0U);

  std::array<int, count> input{};
  input.fill(-1);
  caribou::DeviceMemory<int> device(count);
  caribou::copy(device.get(), input);

  caribou::Stream stream;
  caribou::KernelLauncher<SetGridStride>(grid, block_threads, 0, stream)(device.get(), count);
  stream.synchronize();
  std::array<int, count> result{};
  caribou::copy(result, device.get());
  for (std::size_t i = 0; i < result.size(); ++i)
    EXPECT_EQ(result[i], static_cast<int>(i));

  device.zero_fill();
  caribou::copy(result, device.get());
  EXPECT_EQ(result, (std::array<int, count>{}));
}

#if defined(__NVCC__) || defined(__HIPCC__)
TEST(CaribouKernel, LaunchesKernelOnCallerOwnedStream)
{
  if (GetVisibleGPUIDs().empty())
    GTEST_SKIP() << "This test requires a GPU.";

  // SetFirst writes one element using a single work item.
  constexpr unsigned int one_item = 1;
  caribou::DeviceMemory<int> device(one_item);
  caribou::Stream stream;
  caribou::KernelLauncher<SetFirst>(one_item, one_item, 0, stream).launch_checked(device.get());
  stream.synchronize();
  int result = 0;
  caribou::copy(std::span(&result, one_item), device.get());
  EXPECT_EQ(result, 7);
}
#endif

#if defined(SYCL_LANGUAGE_VERSION) && defined(__INTEL_LLVM_COMPILER)
TEST(CaribouStream, ReportsAsynchronousErrorsAtExplicitWaits)
{
  if (GetVisibleGPUIDs().empty())
    GTEST_SKIP() << "This test requires a GPU.";

  const auto Fail = [] { throw std::runtime_error("Caribou host task failed"); };
  caribou::Stream stream;
  stream.add_callback(Fail);
  EXPECT_FALSE(stream.try_synchronize());
  EXPECT_TRUE(stream.try_synchronize());

  caribou::Event event;
  stream.add_callback(Fail);
  stream.record_event(event);
  EXPECT_THROW(event.synchronize(), std::exception);

  // Wait for the task without consuming its error, then let the queue deliver it at destruction.
  {
    caribou::Stream unwaited;
    unwaited.add_callback(Fail);
    unwaited.wait();
  }
}

namespace
{

__CRB_GLOBAL_FUNC__ void
NoopKernel(caribou::Index)
{
}

} // namespace

TEST(CaribouKernel, RejectsUnrepresentableSharedMemorySize)
{
  if (GetVisibleGPUIDs().empty())
    GTEST_SKIP() << "This test requires a GPU.";

  caribou::Stream stream;
  const caribou::KernelLauncher<NoopKernel> launch(
    caribou::Dim3(1), caribou::Dim3(1), std::numeric_limits<std::size_t>::max(), stream);
  EXPECT_THROW(launch(), std::bad_array_new_length);
}
#endif

} // namespace opensn::test
