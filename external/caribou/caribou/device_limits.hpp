/*
 * Created on Tue, December 15 2026
 *
 * Copyright (c) 2026 quocdang1998
 */
#pragma once

#include <algorithm>  // std::min
#include <cstddef>    // std::size_t
#include <cstdint>    // std::uint32_t
#include <limits>     // std::numeric_limits
#include <optional>   // std::optional

namespace caribou {

/** @brief Device-wide limits for one-dimensional blocks.*/
struct LaunchLimits {
    /** @brief Maximum threads in a block.*/
    std::size_t max_block_threads;
    /** @brief Maximum threads along logical block x (SYCL local dimension 2).*/
    std::size_t max_block_x;
    /** @brief Parameter capacity in bytes, or no value when the backend has no query (HIP).*/
    std::optional<std::size_t> max_parameter_bytes;
};

namespace impl {

/**
 * @brief Bound a physical grid so that its range fits in a 32-bit index.
 * @param max_grid_blocks Maximum number of blocks in the grid.
 * @param block_threads Positive number of threads in a block.
 * @return Number of blocks of the bounded grid.
 */
constexpr std::uint32_t grid_stride_block_limit(std::uint32_t max_grid_blocks, std::uint32_t block_threads) {
    return std::min(max_grid_blocks, std::numeric_limits<std::uint32_t>::max() / block_threads);
}

}  // namespace impl

}  // namespace caribou
