/*
 * Created on Sat, April 25 2026
 *
 * Copyright (c) 2026 quocdang1998
 */
#pragma once

#include <cstddef>   // std::size_t
#include <cstdint>   // std::uint32_t
#include <optional>  // std::optional
#include <string>    // std::string

#include "caribou/backend.hpp"
#include "caribou/device_limits.hpp"
#include "caribou/stream.hpp"
#include BACKEND(device.hpp)

namespace caribou {

/**
 * @brief Get number of GPUs that the current process can use.
 * @note Returns 0 when the runtime finds no GPU or no usable driver.
 */
inline std::uint32_t get_num_gpus(void) { return impl::get_num_gpus(); }

/**
 * @brief Get the index of the GPU device on which subsequent operations of the calling thread are performed.
 * @return Index of the device in ``[0, caribou::get_num_gpus())``.
 */
inline std::uint32_t get_current_device(void) { return impl::get_current_device(); }

/**
 * @brief Set the GPU device on which subsequent operations of the calling thread are performed.
 * @details Memory allocations, synchronous copies, newly created streams and the null stream returned by
 * caribou::Stream::get_null_stream all target the selected device.
 * @note For SYCL implementation, there is no device binding in the backend. The current device is a per-thread index
 * tracked by this library, selecting the default queue and the target device of the operations submitted afterwards.
 * @param device_id Index of the device to switch to, in ``[0, caribou::get_num_gpus())``.
 */
inline void set_current_device(std::uint32_t device_id) { impl::set_current_device(device_id); }

/**
 * @brief Get the PCI bus ID of GPU @p device_id, which identifies the GPU on its node.
 * @details The ID is formatted as ``DDDD:BB:DD.F`` (domain, bus, device, function).
 * @note For SYCL implementation, the query relies on the ``sycl_ext_intel_device_info`` extension. A
 * ``sycl::exception`` with ``sycl::errc::feature_not_supported`` is thrown if the device does not support it.
 * @param device_id Index of the device, in ``[0, caribou::get_num_gpus())``.
 */
inline std::string get_pci_bus_id(std::uint32_t device_id) { return impl::get_pci_bus_id(device_id); }

/**
 * @brief Get the number of compute units of GPU @p device_id.
 * @details Streaming multiprocessors (SMs) for CUDA, compute units (CUs) for HIP, and
 * ``sycl::info::device::max_compute_units`` for SYCL (Xe cores or EUs on Intel GPUs, SMs on NVIDIA GPUs).
 * @param device_id Index of the device, in ``[0, caribou::get_num_gpus())``.
 */
inline std::uint32_t get_num_compute_units(std::uint32_t device_id) { return impl::get_num_compute_units(device_id); }

/**
 * @brief Get the UUID of GPU @p device_id as 32 lowercase hexadecimal digits.
 * @details A MIG instance has its own UUID, while it shares the PCI bus ID of its GPU.
 * @note For SYCL implementation, the query relies on the ``sycl_ext_intel_device_info`` extension. A
 * ``sycl::exception`` with ``sycl::errc::feature_not_supported`` is thrown if the device does not support it.
 * @param device_id Index of the device, in ``[0, caribou::get_num_gpus())``.
 */
inline std::string get_uuid(std::uint32_t device_id) { return impl::get_uuid(device_id); }

/**
 * @brief Get the PCI bus ID of GPU @p device_id, or no value when the backend cannot supply it.
 * @details CUDA and HIP always return a value. For SYCL implementation, no value is returned when the device does not
 * support the ``sycl_ext_intel_device_info`` PCI address query. Other errors are thrown as in caribou::get_pci_bus_id.
 * @param device_id Index of the device, in ``[0, caribou::get_num_gpus())``.
 */
inline std::optional<std::string> try_get_pci_bus_id(std::uint32_t device_id) {
    return impl::try_get_pci_bus_id(device_id);
}

/**
 * @brief Get the UUID of GPU @p device_id, or no value when the backend cannot supply it.
 * @details CUDA and HIP always return a value. For SYCL implementation, no value is returned when the device does not
 * support the ``sycl_ext_intel_device_info`` UUID query. Other errors are thrown as in caribou::get_uuid.
 * @param device_id Index of the device, in ``[0, caribou::get_num_gpus())``.
 */
inline std::optional<std::string> try_get_uuid(std::uint32_t device_id) { return impl::try_get_uuid(device_id); }

/**
 * @brief Get the warp (wavefront, sub-group) size of the calling thread's current device.
 * @details CUDA and HIP return the warp size attribute of the device.
 * @note For SYCL implementation, the value is the largest size in ``sycl::info::device::sub_group_sizes``. The
 * compiler can select a smaller sub-group size for a kernel that does not request one with ``reqd_sub_group_size``.
 * Use the value to round work-group sizes, not as the sub-group size of one kernel. caribou reads the sizes once for
 * each device and keeps them. The value is a run-time value on all backends; it is not a constant expression.
 */
inline std::uint32_t get_warp_size(void) { return impl::get_warp_size(); }

/**
 * @brief Check that a kernel can run with sub-groups (warps, wavefronts) of @p size lanes on GPU @p device_id.
 * @details CUDA and HIP: true if @p size equals the warp size attribute of the device. SYCL: true if @p size is in
 * ``sycl::info::device::sub_group_sizes``. A SYCL kernel then gets this size from ``reqd_sub_group_size`` (see the
 * @p SubGroupSize parameter of caribou::KernelLauncher). caribou reads the sizes once for each device and keeps them.
 * Call it at setup, not for each launch.
 * @param size Number of lanes in a sub-group.
 * @param device_id Index of the device, in ``[0, caribou::get_num_gpus())``.
 * @see https://registry.khronos.org/SYCL/specs/sycl-2020/html/sycl-2020.html#api:info-device-sub-group-sizes
 */
inline bool supports_sub_group_size(std::uint32_t size, std::uint32_t device_id = get_current_device()) {
    return impl::supports_sub_group_size(size, device_id);
}

/**
 * @brief Get the maximum shared (local) memory of one block on GPU @p device_id, in bytes.
 * @details CUDA and HIP return the device attribute ``MaxSharedMemoryPerBlock`` (the limit without opt-in). SYCL
 * returns ``sycl::info::device::local_mem_size``. Call it at setup, not for each launch.
 * @param device_id Index of the device, in ``[0, caribou::get_num_gpus())``.
 */
inline std::size_t get_shared_memory_per_block(std::uint32_t device_id) {
    return impl::get_shared_memory_per_block(device_id);
}

/**
 * @brief Get the shared (local) memory of one compute unit (CUDA SM, AMD CU) of GPU @p device_id, in bytes. The
 * blocks that are resident on the compute unit share it.
 * @details CUDA and HIP return the device attribute ``MaxSharedMemoryPerMultiprocessor``. SYCL has no query for one
 * compute unit and returns ``sycl::info::device::local_mem_size``, the limit of one work-group. Call it at setup, not
 * for each launch.
 * @param device_id Index of the device, in ``[0, caribou::get_num_gpus())``.
 */
inline std::size_t get_shared_memory_per_compute_unit(std::uint32_t device_id) {
    return impl::get_shared_memory_per_compute_unit(device_id);
}

/**
 * @brief Check that caribou::atomic_add for ``double`` can run on GPU @p device_id.
 * @details CUDA and HIP return true. For SYCL implementation, the device must have ``sycl::aspect::atomic64`` and
 * support the ``device`` memory scope, which caribou's SYCL ``atomic_add`` uses with the ``relaxed`` memory order.
 * Call it at setup, not for each launch.
 * @param device_id Index of the device, in ``[0, caribou::get_num_gpus())``.
 */
inline bool supports_device_atomic_add_f64(std::uint32_t device_id) {
    return impl::supports_device_atomic_add_f64(device_id);
}

/**
 * @brief Check if GPU @p device_id is an integrated GPU that shares physical memory with the host.
 * @details CUDA and HIP return the device attribute ``Integrated``.
 * @note For SYCL implementation, the result is always false: SYCL 2020 has no query for this property that is not
 * deprecated, and a USM device allocation is not accessible from the host also on an integrated GPU.
 * @param device_id Index of the device, in ``[0, caribou::get_num_gpus())``.
 */
inline bool is_integrated(std::uint32_t device_id) { return impl::is_integrated(device_id); }

/**
 * @brief Get the maximum logical grid length in blocks for the calling thread's current device.
 * @details HIP also bounds the grid-times-block product. SYCL returns the 32-bit logical index limit. A SYCL caller
 * must choose a legal physical grid and stride across the logical blocks.
 * @param block_threads Positive number of threads in a block.
 */
inline std::uint32_t get_max_launch_blocks(std::uint32_t block_threads) {
    return impl::get_max_launch_blocks(block_threads);
}

/**
 * @brief Get the number of blocks of a physical grid that strides across the logical blocks of a launch.
 * @details CUDA and HIP return the maximum grid length in blocks of the stream's device (HIP also bounds the
 * grid-times-block product), so that one physical block runs for each logical block. SYCL returns the number of
 * compute units, bounded by the 32-bit index limit and, when the oneAPI work-group query is available, by the
 * work-group limit of the device. Call it at setup, not for each launch.
 * @param stream Stream associated with a GPU. The CUDA/HIP null stream uses the calling thread's current device.
 * @param block_threads Positive number of threads in a block.
 */
inline std::uint32_t get_grid_stride_blocks(const Stream & stream, std::uint32_t block_threads) {
    return impl::get_grid_stride_blocks(stream.get_device(), block_threads);
}

/**
 * @brief Get the one-dimensional launch limits of the GPU associated with a stream.
 * @param stream Stream associated with a GPU. The CUDA/HIP null stream uses the calling thread's current device.
 * @return Block limits and, when available, the kernel parameter capacity in bytes.
 */
inline LaunchLimits get_launch_limits(const Stream & stream) { return impl::get_launch_limits(stream.get_device()); }

}  // namespace caribou
