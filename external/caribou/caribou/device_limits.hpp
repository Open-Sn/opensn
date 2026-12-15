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

/** @brief CUDA kernel parameter limits before and after support for large arguments.
 * @details CUDA 12.1 supports the larger size on Volta and later with an R530 or newer driver.
 * @see https://developer.nvidia.com/blog/cuda-12-1-supports-large-kernel-parameters/
 * @see https://docs.nvidia.com/cuda/archive/12.1.0/cuda-c-programming-guide/index.html
 * @note HIP provides no corresponding limit query. It copies arguments into a kernarg buffer.
 * See HIP_FORCE_DEV_KERNARG in
 * https://rocm.docs.amd.com/projects/HIP/en/latest/reference/env_variables.html.
 */
inline constexpr std::size_t small_kernel_parameter_bytes = 4096;
inline constexpr std::size_t large_kernel_parameter_bytes = 32764;

/** @brief Whether the CUDA compiler and every target support large kernel parameters.
 * @param oldest_architecture Minimum target in __CUDA_ARCH__ units (700 for Volta).
 */
constexpr bool supports_large_kernel_parameters(int compiler_major, int compiler_minor, int oldest_architecture) {
    constexpr int volta_architecture = 700;
    constexpr int large_parameter_major = 12;
    constexpr int large_parameter_minor = 1;
    return oldest_architecture >= volta_architecture &&
           (compiler_major > large_parameter_major ||
            (compiler_major == large_parameter_major && compiler_minor >= large_parameter_minor));
}

/** @brief Device-wide limits for one-dimensional blocks.*/
struct LaunchLimits {
    /** @brief Maximum threads in a block.*/
    std::size_t max_block_threads;
    /** @brief Maximum threads along logical block x (SYCL local dimension 2).*/
    std::size_t max_block_x;
    /** @brief Parameter capacity in bytes, or no value when the backend has no query.*/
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
