/*
 * Created on Sat, April 25 2026
 *
 * Copyright (c) 2026 quocdang1998
 */
#pragma once

#include <algorithm>  // std::min
#include <cstddef>    // std::size_t
#include <cstdint>    // std::uint32_t
#include <limits>     // std::numeric_limits
#include <optional>   // std::optional
#include <stdexcept>  // std::runtime_error, std::invalid_argument
#include <string>     // std::string

#include "caribou/backend.hpp"
#include "caribou/cuhip/api.hpp"        // GPU_API, CUDA_OR_HIP
#include "caribou/cuhip/exception.hpp"  // caribou::impl::check_error
#include "caribou/device_limits.hpp"

namespace caribou::impl {

// Device
// ------

inline std::uint32_t get_num_gpus(void) {
    int count = 0;
    const ::GPU_API(Error_t) status = ::GPU_API(GetDeviceCount)(&count);
    if (status == ::CUDA_OR_HIP(ErrorNoDevice, ErrorNoDevice) ||
        status == ::CUDA_OR_HIP(ErrorInsufficientDriver, ErrorInsufficientDriver)) {
        // No usable GPU: clear the error so that later runtime calls are unaffected.
        static_cast<void>(::GPU_API(GetLastError)());
        return 0;
    }
    check_error(status);
    return static_cast<std::uint32_t>(count);
}

inline std::string get_uuid(std::uint32_t device_id) {
#if defined(__NVCC__)
    ::cudaDeviceProp properties{};
    check_error(::cudaGetDeviceProperties(&properties, static_cast<int>(device_id)));
    const ::cudaUUID_t id = properties.uuid;
#else
    // hipDeviceProp_t has a uuid member only from HIP 6.0, while hipDeviceGetUuid exists in earlier versions too.
    ::hipDevice_t device;
    check_error(::hipDeviceGet(&device, static_cast<int>(device_id)));
    ::hipUUID id;
    check_error(::hipDeviceGetUuid(&id, device));
#endif
    constexpr char hex_digits[] = "0123456789abcdef";
    std::string uuid;
    uuid.reserve(2 * sizeof(id.bytes));
    for (std::size_t i = 0; i < sizeof(id.bytes); ++i) {
        const auto byte = static_cast<unsigned char>(id.bytes[i]);
        uuid += hex_digits[byte >> 4];
        uuid += hex_digits[byte & 0xF];
    }
    return uuid;
}

inline std::uint32_t get_current_device(void) {
    int device_id;
    check_error(::GPU_API(GetDevice)(&device_id));
    return static_cast<std::uint32_t>(device_id);
}

inline void set_current_device(std::uint32_t device_id) {
    check_error(::GPU_API(SetDevice)(static_cast<int>(device_id)));
}

inline std::string get_pci_bus_id(std::uint32_t device_id) {
    char bus_id[64] = {};
    check_error(::GPU_API(DeviceGetPCIBusId)(bus_id, sizeof(bus_id), static_cast<int>(device_id)));
    return bus_id;
}

inline int get_device_attribute(std::uint32_t device_id, ::CUDA_OR_HIP(DeviceAttr, DeviceAttribute_t) attribute) {
    int value;
    check_error(::GPU_API(DeviceGetAttribute)(&value, attribute, static_cast<int>(device_id)));
    return value;
}

inline std::uint32_t get_num_compute_units(std::uint32_t device_id) {
    return static_cast<std::uint32_t>(get_device_attribute(
        device_id, ::CUDA_OR_HIP(DevAttrMultiProcessorCount, DeviceAttributeMultiprocessorCount)));
}

inline std::uint32_t get_warp_size(std::uint32_t device_id = get_current_device()) {
    return static_cast<std::uint32_t>(
        get_device_attribute(device_id, ::CUDA_OR_HIP(DevAttrWarpSize, DeviceAttributeWarpSize)));
}

inline bool supports_sub_group_size(std::uint32_t size, std::uint32_t device_id) {
    return get_warp_size(device_id) == size;
}

inline std::uint32_t get_grid_stride_blocks(std::uint32_t device_id, std::uint32_t block_threads) {
    if (block_threads == 0) {
        throw std::invalid_argument("caribou: grid query requires a positive block-thread count.");
    }
    const auto max_grid_x = get_device_attribute(device_id,
                                                 ::CUDA_OR_HIP(DevAttrMaxGridDimX, DeviceAttributeMaxGridDimX));
    if (max_grid_x <= 0) {
        throw std::runtime_error("caribou: device reports no grid blocks.");
    }
    const auto max_blocks = static_cast<std::uint32_t>(max_grid_x);
#if defined(__HIPCC__)
    // HIP's launch API requires gridDim * blockDim below 2^32 in each dimension.
    return std::min(max_blocks, std::numeric_limits<std::uint32_t>::max() / block_threads);
#else
    return max_blocks;
#endif
}

inline std::uint32_t get_max_launch_blocks(std::uint32_t block_threads) {
    return get_grid_stride_blocks(get_current_device(), block_threads);
}

inline std::size_t get_shared_memory_per_block(std::uint32_t device_id) {
    const auto bytes = get_device_attribute(
        device_id, ::CUDA_OR_HIP(DevAttrMaxSharedMemoryPerBlock, DeviceAttributeMaxSharedMemoryPerBlock));
    if (bytes <= 0) {
        throw std::runtime_error("caribou: device reports no shared memory per block.");
    }
    return static_cast<std::size_t>(bytes);
}

inline std::size_t get_shared_memory_per_compute_unit(std::uint32_t device_id) {
    const auto bytes = get_device_attribute(device_id, ::CUDA_OR_HIP(DevAttrMaxSharedMemoryPerMultiprocessor,
                                                                     DeviceAttributeMaxSharedMemoryPerMultiprocessor));
    if (bytes <= 0) {
        throw std::runtime_error("caribou: device reports no shared memory per compute unit.");
    }
    return static_cast<std::size_t>(bytes);
}

// CUDA (compute capability 6.0 and later) and HIP supply a double-precision atomicAdd on all supported devices.
inline bool supports_device_atomic_add_f64(std::uint32_t /*device_id*/) { return true; }

inline bool is_integrated(std::uint32_t device_id) {
    return get_device_attribute(device_id, ::CUDA_OR_HIP(DevAttrIntegrated, DeviceAttributeIntegrated)) != 0;
}

inline std::optional<std::string> try_get_pci_bus_id(std::uint32_t device_id) { return get_pci_bus_id(device_id); }

inline std::optional<std::string> try_get_uuid(std::uint32_t device_id) { return get_uuid(device_id); }

inline ::caribou::LaunchLimits get_launch_limits(std::uint32_t device_id) {
    const auto max_threads = get_device_attribute(
        device_id, ::CUDA_OR_HIP(DevAttrMaxThreadsPerBlock, DeviceAttributeMaxThreadsPerBlock));
    const auto max_x = get_device_attribute(device_id, ::CUDA_OR_HIP(DevAttrMaxBlockDimX, DeviceAttributeMaxBlockDimX));
    if (max_threads <= 0 or max_x <= 0) {
        throw std::runtime_error("caribou: device reports invalid block-thread limits.");
    }
    return {static_cast<std::size_t>(max_threads), static_cast<std::size_t>(max_x), std::nullopt};
}

}  // namespace caribou::impl
