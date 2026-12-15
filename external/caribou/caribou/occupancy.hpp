/*
 * Created on Tue, December 15 2026
 *
 * Copyright (c) 2026 quocdang1998
 */
#pragma once

#include <cstddef>  // std::size_t

#include "caribou/backend.hpp"

#if defined(__NVCC__) || defined(__HIPCC__)
    #include "caribou/cuhip/occupancy.hpp"  // caribou::impl::get_resident_blocks

namespace caribou {

/**
 * @brief Get the number of blocks of @p Kernel that one compute unit can hold at the same time.
 * @details The value is for the calling thread's current device. A zero result means that the kernel cannot run with
 * this configuration. Call it at setup, not for each launch.
 * @note This function is not available for SYCL implementation.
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
