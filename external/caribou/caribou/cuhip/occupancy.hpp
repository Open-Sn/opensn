// SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT
#pragma once

#include <cstddef>    // std::size_t
#include <limits>     // std::numeric_limits
#include <stdexcept>  // std::invalid_argument

#include "caribou/backend.hpp"
#include "caribou/cuhip/api.hpp"        // GPU_API
#include "caribou/cuhip/exception.hpp"  // caribou::impl::check_error

namespace caribou::impl {

template <auto Kernel>
unsigned int get_resident_blocks(unsigned int block_threads, std::size_t dynamic_shared_bytes) {
    if (block_threads == 0 or block_threads > static_cast<unsigned int>(std::numeric_limits<int>::max())) {
        throw std::invalid_argument("caribou: occupancy query requires a positive block-thread count.");
    }
    int blocks = 0;
    check_error(::GPU_API(OccupancyMaxActiveBlocksPerMultiprocessor)(
        &blocks, reinterpret_cast<const void *>(Kernel), static_cast<int>(block_threads), dynamic_shared_bytes));
    return blocks > 0 ? static_cast<unsigned int>(blocks) : 0U;
}

}  // namespace caribou::impl
