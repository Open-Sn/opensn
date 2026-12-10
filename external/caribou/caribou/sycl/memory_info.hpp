// SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#pragma once

#include <cstdint>  // std::uint32_t

#include "caribou/backend.hpp"
#include "caribou/device_memory_usage.hpp"
#include "caribou/sycl/device.hpp"  // caribou::impl::get_current_device

namespace caribou::impl {

/// Current device of the calling thread for the memory counters, or caribou::unknown_memory_device on an error.
inline std::uint32_t get_allocation_device(void) noexcept {
    try {
        return get_current_device();
    } catch (...) {
        return unknown_memory_device;
    }
}

::caribou::MemoryInfo get_memory_info(std::uint32_t device_id);

}  // namespace caribou::impl
