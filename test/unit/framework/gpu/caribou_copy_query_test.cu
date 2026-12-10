// SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#include <gtest/gtest.h>
#include "caribou/main.hpp"
#include <cstddef>
#include <cstdint>
#include <numeric>
#include <stdexcept>
#include <vector>

namespace
{

#if defined(__NVCC__) || defined(__HIPCC__)
__CRB_GLOBAL_FUNC__ void
StoreOne(caribou::Index /*unused*/, int* destination)
{
  *destination = 1;
}
#endif

std::vector<double>
MakeValues(std::size_t n)
{
  std::vector<double> values(n);
  std::iota(values.begin(), values.end(), 0.5);
  return values;
}

} // namespace

TEST(CaribouCopy, PointerRoundTripOnStream)
{
  if (caribou::get_num_gpus() == 0)
    GTEST_SKIP() << "No GPU device available";

  constexpr std::size_t n = 1000;
  const auto source = MakeValues(n);
  caribou::Stream stream(caribou::StreamCreationFlag::NonBlocking);
  caribou::DeviceMemory<double> first(n);
  caribou::DeviceMemory<double> second(n);
  std::vector<double> result(n, -1.0);
  caribou::copy_h2d(first.get(), source.data(), n, stream);
  caribou::copy_d2d(second.get(), first.get(), n, stream);
  caribou::copy_d2h(result.data(), second.get(), n, stream);
  stream.synchronize();
  EXPECT_EQ(result, source);
}

TEST(CaribouCopy, BlockingRoundTripAndZeroFill)
{
  if (caribou::get_num_gpus() == 0)
    GTEST_SKIP() << "No GPU device available";

  constexpr std::size_t n = 64;
  const auto source = MakeValues(n);
  caribou::DeviceMemory<double> device(n);
  std::vector<double> result(n, -1.0);
  caribou::copy_h2d(device.get(), source.data(), n);
  caribou::copy_d2h(result.data(), device.get(), n);
  EXPECT_EQ(result, source);

  // Clear the first half with the blocking call and the second half on a stream.
  caribou::zero_device_memory(device.get(), n / 2 * sizeof(double));
  caribou::Stream stream(caribou::StreamCreationFlag::NonBlocking);
  caribou::zero_device_memory(device.get() + n / 2, n / 2 * sizeof(double), stream);
  stream.synchronize();
  caribou::copy_d2h(result.data(), device.get(), n);
  EXPECT_EQ(result, std::vector<double>(n, 0.0));
}

TEST(CaribouCopy, EmptyCopiesDoNothing)
{
  if (caribou::get_num_gpus() == 0)
    GTEST_SKIP() << "No GPU device available";

  caribou::Stream stream(caribou::StreamCreationFlag::NonBlocking);
  double* const null_values = nullptr;
  EXPECT_NO_THROW(caribou::copy_h2d(null_values, null_values, 0, stream));
  EXPECT_NO_THROW(caribou::copy_d2h(null_values, null_values, 0, stream));
  EXPECT_NO_THROW(caribou::copy_d2d(null_values, null_values, 0, stream));
  EXPECT_NO_THROW(caribou::copy_h2d(null_values, null_values, 0));
  EXPECT_NO_THROW(caribou::copy_d2h(null_values, null_values, 0));
  EXPECT_NO_THROW(caribou::zero_device_memory(null_values, 0));
  EXPECT_NO_THROW(caribou::zero_device_memory(null_values, 0, stream));
  stream.synchronize();
}

TEST(CaribouDeviceQuery, ValuesAgreeWithLaunchLimits)
{
  if (caribou::get_num_gpus() == 0)
    GTEST_SKIP() << "No GPU device available";

  const auto device = caribou::get_current_device();
  caribou::Stream stream(caribou::StreamCreationFlag::NonBlocking);
  const auto limits = caribou::get_launch_limits(stream);
  const auto warp_size = caribou::get_warp_size();
  EXPECT_GT(warp_size, 0U);
  EXPECT_EQ(warp_size & (warp_size - 1), 0U) << "The warp size is not a power of 2";
  EXPECT_LE(warp_size, limits.max_block_threads);
  EXPECT_LE(warp_size, limits.max_block_x);

  EXPECT_GT(caribou::get_shared_memory_per_block(device), 0U);
  EXPECT_GT(caribou::get_grid_stride_blocks(stream, warp_size), 0U);
  EXPECT_THROW(caribou::get_grid_stride_blocks(stream, 0), std::invalid_argument);
  EXPECT_NO_THROW(static_cast<void>(caribou::is_integrated(device)));

  const auto pci_bus_id = caribou::try_get_pci_bus_id(device);
  const auto uuid = caribou::try_get_uuid(device);
  if (pci_bus_id)
    EXPECT_EQ(*pci_bus_id, caribou::get_pci_bus_id(device));
  if (uuid)
    EXPECT_EQ(*uuid, caribou::get_uuid(device));

#if defined(__NVCC__) || defined(__HIPCC__)
  EXPECT_TRUE(caribou::supports_device_atomic_add_f64(device));
  EXPECT_TRUE(pci_bus_id.has_value());
  EXPECT_TRUE(uuid.has_value());
  EXPECT_EQ(caribou::get_grid_stride_blocks(stream, warp_size),
            caribou::get_max_launch_blocks(warp_size));

  const auto max_threads = static_cast<unsigned int>(limits.max_block_threads);
  EXPECT_GE(caribou::get_resident_blocks<&StoreOne>(warp_size, 0), 1U);
  EXPECT_GE(caribou::get_resident_blocks<&StoreOne>(max_threads, 0), 1U);
  EXPECT_THROW(caribou::get_resident_blocks<&StoreOne>(0, 0), std::invalid_argument);
#else
  EXPECT_NO_THROW(static_cast<void>(caribou::supports_device_atomic_add_f64(device)));
#endif
}
