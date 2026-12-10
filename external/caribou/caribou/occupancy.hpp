// SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT
#pragma once

#include <cstddef>  // std::size_t

#include "caribou/backend.hpp"

#if defined(__NVCC__) || defined(__HIPCC__)
    #include "caribou/cuhip/occupancy.hpp"  // caribou::impl::get_resident_blocks

namespace caribou {

/**
 * @brief Get the number of blocks of @p Kernel that one compute unit can hold at the same time.
 * @details The value comes from ``cudaOccupancyMaxActiveBlocksPerMultiprocessor`` or
 * ``hipOccupancyMaxActiveBlocksPerMultiprocessor`` for the calling thread's current device. It includes the limits
 * from registers, static and dynamic shared memory and threads. A zero result means that the kernel cannot run with
 * this configuration. Call it at setup, not for each launch.
 * @note This function is not available for SYCL implementation: SYCL 2020 has no occupancy query. Code that uses it
 * must be compiled only for CUDA and HIP.
 * @tparam Kernel Pointer to the kernel entry point.
 * @param block_threads Positive number of threads in a block.
 * @param dynamic_shared_bytes Dynamic shared memory of a block, in bytes.
 */
template <auto Kernel>
unsigned int get_resident_blocks(unsigned int block_threads, std::size_t dynamic_shared_bytes) {
    return impl::get_resident_blocks<Kernel>(block_threads, dynamic_shared_bytes);
}

}  // namespace caribou

#endif
