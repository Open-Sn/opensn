// SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#pragma once

#include <cstddef>  // std::size_t
#include <cstdint>  // std::uint32_t

#include "caribou/backend.hpp"
#include "caribou/cuhip/api.hpp"        // GPU_API
#include "caribou/cuhip/exception.hpp"  // caribou::impl::check_error
#include "caribou/device_memory_usage.hpp"

namespace caribou::impl {

/// Current device of the calling thread for the memory counters, or caribou::unknown_memory_device on an error.
inline std::uint32_t get_allocation_device(void) noexcept {
    int device_id = 0;
    if (::GPU_API(GetDevice)(&device_id) != ::GPU_API(Success)) {
        static_cast<void>(::GPU_API(GetLastError)());
        return unknown_memory_device;
    }
    return static_cast<std::uint32_t>(device_id);
}

inline ::caribou::MemoryInfo get_memory_info(std::uint32_t device_id) {
    int current = 0;
    check_error(::GPU_API(GetDevice)(&current));
    const bool switch_device = static_cast<std::uint32_t>(current) != device_id;
    if (switch_device) {
        check_error(::GPU_API(SetDevice)(static_cast<int>(device_id)));
    }
    std::size_t free_bytes = 0;
    std::size_t total_bytes = 0;
    const auto status = ::GPU_API(MemGetInfo)(&free_bytes, &total_bytes);
    if (switch_device) {
        check_error(::GPU_API(SetDevice)(current));
    }
    check_error(status);
    return {free_bytes, total_bytes};
}

}  // namespace caribou::impl
