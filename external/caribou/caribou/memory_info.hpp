// SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#pragma once

#include <cstdint>  // std::uint32_t

#include "caribou/backend.hpp"
#include "caribou/device_memory_usage.hpp"  // caribou::MemoryInfo
#include BACKEND(memory_info.hpp)

namespace caribou {

/**
 * @brief Get the free and total memory of a GPU as the runtime reports them.
 * @details The free memory includes the memory of other processes on the same GPU, and the memory that the runtime
 * allocates for itself (contexts, kernel code, scratch memory). CUDA and HIP query the device with
 * ``cudaMemGetInfo`` and ``hipMemGetInfo``, which select the device for the call and select the previous device again
 * after it. SYCL gives the total from ``sycl::info::device::global_mem_size``, and the free memory only when the
 * device has the aspect ``ext_intel_free_memory``; else caribou::MemoryInfo::free_bytes has no value. Call it at
 * setup only: the CUDA query can create the device context, and the queries are not fast.
 * @param device_id Index of the device, in ``[0, caribou::get_num_gpus())``.
 */
inline MemoryInfo get_memory_info(std::uint32_t device_id) { return impl::get_memory_info(device_id); }

}  // namespace caribou
