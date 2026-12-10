/*
 * Created on Mon, November 16 2026
 *
 * Copyright (c) 2026 quocdang1998
 */
#pragma once

#include <cstdint>  // std::uint32_t

#include "caribou/backend.hpp"
#include BACKEND(index.hpp)  // caribou::impl::Index

namespace caribou {

/**
 * @brief Portable GPU execution index.
 * @details ``Index`` exposes a CUDA-style indexing API for CUDA, HIP and SYCL kernels. Across all backends, axis ``0``
 * is the fastest-varying dimension (CUDA ``x``), axis ``1`` is the middle dimension (CUDA ``y``), and axis ``2`` is the
 * slowest-varying dimension (CUDA ``z``).
 *
 * caribou::KernelLauncher passes an ``Index`` as the first argument of every kernel it launches.
 */
struct Index {
    /// @name Local (thread index in block)
    /// @{
    /**
     * @brief Get the thread index within the current block/work-group along axis ``a``.
     * @tparam a Axis selector: ``0`` fastest, ``1`` middle, ``2`` slowest.
     */
    template <std::uint32_t a>
    requires(a < 3)
    __CRB_DEVICE_FUNC__ std::uint32_t get_local_id(void) const {
        return impl::get_local_id<a>(this->value);
    }
    /**
     * @brief Get the flattened thread index within the current block/work-group.
     * @details The flattening order is CUDA-style, with axis ``0`` fastest and axis ``2`` slowest.
     */
    __CRB_DEVICE_FUNC__ std::uint32_t get_local_linear_id(void) const { return impl::get_local_linear_id(this->value); }
    /**
     * @brief Get the block/work-group extent along axis ``a``.
     * @tparam a Axis selector: ``0`` fastest, ``1`` middle, ``2`` slowest.
     */
    template <std::uint32_t a>
    requires(a < 3)
    __CRB_DEVICE_FUNC__ std::uint32_t get_local_range(void) const {
        return impl::get_local_range<a>(this->value);
    }
    /// @}

    /// @name Group (block index in grid)
    /// @{
    /**
     * @brief Get the block/work-group index within the launch grid along axis ``a``.
     * @tparam a Axis selector: ``0`` fastest, ``1`` middle, ``2`` slowest.
     */
    template <std::uint32_t a>
    requires(a < 3)
    __CRB_DEVICE_FUNC__ std::uint32_t get_group(void) const {
        return impl::get_group<a>(this->value);
    }
    /**
     * @brief Get the flattened block/work-group index within the launch grid.
     * @details The flattening order is CUDA-style, with axis ``0`` fastest and axis ``2`` slowest.
     */
    __CRB_DEVICE_FUNC__ std::uint32_t get_group_linear_id(void) const { return impl::get_group_linear_id(this->value); }
    /**
     * @brief Get the launch-grid extent in blocks/work-groups along axis ``a``.
     * @tparam a Axis selector: ``0`` fastest, ``1`` middle, ``2`` slowest.
     */
    template <std::uint32_t a>
    requires(a < 3)
    __CRB_DEVICE_FUNC__ std::uint32_t get_group_range(void) const {
        return impl::get_group_range<a>(this->value);
    }
    /// @}

    /// @name Global (thread index in grid)
    /// @{
    /**
     * @brief Get the global thread/work-item index along axis ``a``.
     * @tparam a Axis selector: ``0`` fastest, ``1`` middle, ``2`` slowest.
     */
    template <std::uint32_t a>
    requires(a < 3)
    __CRB_DEVICE_FUNC__ std::uint32_t get_global_id(void) const {
        return impl::get_global_id<a>(this->value);
    }
    /**
     * @brief Get the flattened global thread/work-item index.
     * @details The flattening order is CUDA-style, with axis ``0`` fastest and axis ``2`` slowest.
     */
    __CRB_DEVICE_FUNC__ std::uint32_t get_global_linear_id(void) const {
        return impl::get_global_linear_id(this->value);
    }
    /**
     * @brief Get the total launched extent along axis ``a`` (number of groups times the group extent).
     * @tparam a Axis selector: ``0`` fastest, ``1`` middle, ``2`` slowest.
     */
    template <std::uint32_t a>
    requires(a < 3)
    __CRB_DEVICE_FUNC__ std::uint32_t get_global_range(void) const {
        return impl::get_global_range<a>(this->value);
    }
    /// @}

    /// @name Barrier and shared memory
    /// @{
    /**
     * @brief Synchronize all threads of the block/work-group.
     * @tparam WithGlobalMemFence Also make global memory writes visible device-wide before the barrier.
     */
    template <bool WithGlobalMemFence = false>
    __CRB_DEVICE_FUNC__ void sync_block(void) const {
        impl::sync_block<WithGlobalMemFence>(this->value);
    }
    /**
     * @brief Synchronize the lanes ``first_lane`` to ``first_lane + width - 1`` of the calling thread's warp
     * (wavefront, sub-group). Their shared and global memory accesses before the call complete before their accesses
     * after the call.
     * @details CUDA: ``__syncwarp`` with the mask of these lanes. Only these lanes call it. HIP: ``__syncwarp()``.
     * The lanes of a wavefront run in lock step. SYCL: ``sycl::group_barrier`` on the sub-group. Every work-item of
     * the sub-group must call it (see caribou::sync_lanes_needs_sub_group).
     * @param first_lane Index of the first lane in the warp. It is a multiple of @p width.
     * @param width Number of lanes, a power of 2 from 1 to the warp size.
     * @see
     * https://docs.nvidia.com/cuda/cuda-programming-guide/05-appendices/cpp-language-extensions.html#warp-synchronization-function
     * @see
     * https://rocm.docs.amd.com/projects/HIP/en/latest/how-to/hip_cpp_language_extensions.html#warp-cross-lane-functions
     * @see https://registry.khronos.org/SYCL/specs/sycl-2020/html/sycl-2020.html#_group_barrier
     */
    __CRB_DEVICE_FUNC__ void sync_lanes(std::uint32_t first_lane, std::uint32_t width) const {
        impl::sync_lanes(this->value, first_lane, width);
    }
    /**
     * @brief Synchronize all lanes of the calling thread's warp (wavefront, sub-group).
     * @details CUDA and HIP: ``__syncwarp()``. SYCL: ``sycl::group_barrier`` on the sub-group. Every lane of the warp
     * must call it.
     */
    __CRB_DEVICE_FUNC__ void sync_sub_group(void) const { impl::sync_sub_group(this->value); }
    /** @brief Get pointer to the dynamic shared (local) memory configured by caribou::KernelLauncher, aligned to
     * caribou::shared_mem_alignment bytes.*/
    __CRB_DEVICE_FUNC__ char * get_shared_mem(void) const { return this->value.get_shared_mem(); }
    /// @}

    /** @brief Backend-native index payload.*/
    impl::Index value;
};

/**
 * @brief True if every lane of a sub-group must call caribou::Index::sync_lanes, also the lanes that it does not name.
 * @details SYCL: true, because ``sycl::group_barrier`` on a sub-group needs every work-item of the sub-group. CUDA
 * and HIP: false. When this value is true, every lane of the sub-group must reach the same barriers. Code that calls
 * caribou::Index::sync_lanes in divergent control flow must keep this condition.
 */
inline constexpr bool sync_lanes_needs_sub_group = impl::sync_lanes_needs_sub_group;

}  // namespace caribou
