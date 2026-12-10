// SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#include "caribou/sycl/memory_info.hpp"

#include <stdexcept>  // std::out_of_range
#include <string>     // std::to_string

namespace caribou::impl {

::caribou::MemoryInfo get_memory_info(std::uint32_t device_id) {
    const auto & devices = get_gpu_devices();
    if (device_id >= devices.size()) {
        throw std::out_of_range("caribou: device index " + std::to_string(device_id) + " is out of range.");
    }
    const auto & device = devices[device_id];
    ::caribou::MemoryInfo info;
    info.total_bytes = device.get_info<::sycl::info::device::global_mem_size>();
    // SYCL 2020 has no free-memory query. The Intel extension gives one only on devices with this aspect.
    if (device.has(::sycl::aspect::ext_intel_free_memory)) {
        info.free_bytes = device.get_info<::sycl::ext::intel::info::device::free_memory>();
    }
    return info;
}

}  // namespace caribou::impl
