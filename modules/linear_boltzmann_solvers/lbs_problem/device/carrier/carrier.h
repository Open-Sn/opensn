// SPDX-FileCopyrightText: 2025 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#pragma once

#include "caribou/main.hpp"
#include <cstdint>
#include <utility>
namespace crb = caribou;

static_assert(sizeof(double) == sizeof(std::uint64_t),
              "Error: double and uint64_t must be the same size.");
static_assert(sizeof(double*) == 8, "Expected 64-bits pointer address.");

namespace opensn
{

/**
 * Object managing the lifetime of a contiguous block of GPU memory for computation.
 * The block is assembled in a host staging buffer that exists only while the carrier uploads it.
 */
class Carrier
{
public:
  Carrier() = default;

  Carrier(const Carrier& src) = delete;
  Carrier& operator=(const Carrier& src) = delete;
  Carrier(Carrier&& src) noexcept = default;
  Carrier& operator=(Carrier&& src) noexcept = default;

  char* GetDevicePtr() { return device_memory_.get(); }
  ~Carrier() = default;

protected:
  /**
   * Allocate `size` bytes on the device and fill them from a zero-initialized host buffer of the
   * same size that `assemble(char*)` writes. The host buffer exists only during this call.
   */
  template <typename AssembleFn>
  void Upload(std::uint64_t size, AssembleFn&& assemble)
  {
    crb::HostVector<char> staging(size);
    std::forward<AssembleFn>(assemble)(staging.data());
    crb::DeviceMemory<char> device(size);
    crb::copy(device, staging, size);
    device_memory_ = std::move(device);
  }

  crb::DeviceMemory<char> device_memory_;
};

} // namespace opensn
