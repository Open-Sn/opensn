/*
 * Created on Sat, April 25 2026
 *
 * Copyright (c) 2026 quocdang1998
 */
#include "caribou/sycl/device.hpp"

#include <algorithm>  // std::find, std::max_element, std::min
#include <limits>     // std::numeric_limits
#include <sstream>    // std::ostringstream
#include <stdexcept>  // std::invalid_argument, std::runtime_error
#include <utility>    // std::move

#if defined(SYCL_EXT_ONEAPI_MAX_WORK_GROUP_QUERY)
    #include <sycl/ext/oneapi/experimental/max_work_groups.hpp>
#endif

namespace caribou::impl {

namespace {

/** @brief Device index selected by the current thread.*/
thread_local std::uint32_t current_device = 0;

}  // namespace

const std::vector<::sycl::device> & get_gpu_devices(void) {
    static const std::vector<::sycl::device> gpus(::sycl::device::get_devices(::sycl::info::device_type::gpu));
    return gpus;
}

std::uint32_t get_num_gpus(void) { return static_cast<std::uint32_t>(get_gpu_devices().size()); }

std::uint32_t get_current_device(void) { return current_device; }

namespace {

/** @brief Throw if @p device_id is not the index of a GPU device.*/
void check_device_id(std::uint32_t device_id) {
    std::uint32_t num_gpus = get_num_gpus();
    if (device_id >= num_gpus) {
        std::ostringstream message;
        message << "Invalid GPU device index " << device_id << " (host has " << num_gpus << " GPU device(s)).";
        throw ::sycl::exception(::sycl::make_error_code(::sycl::errc::invalid), message.str());
    }
}

}  // namespace

void set_current_device(std::uint32_t device_id) {
    check_device_id(device_id);
    current_device = device_id;
}

std::optional<std::string> try_get_pci_bus_id(std::uint32_t device_id) {
    check_device_id(device_id);
#if defined(SYCL_EXT_INTEL_DEVICE_INFO) && (SYCL_EXT_INTEL_DEVICE_INFO >= 2)
    const ::sycl::device & gpu_device = get_gpu_devices()[device_id];
    if (gpu_device.has(::sycl::aspect::ext_intel_pci_address)) {
        return gpu_device.get_info<::sycl::ext::intel::info::device::pci_address>();
    }
#endif
    return std::nullopt;
}

std::string get_pci_bus_id(std::uint32_t device_id) {
    if (auto pci_bus_id = try_get_pci_bus_id(device_id)) {
        return *std::move(pci_bus_id);
    }
    const ::sycl::device & gpu_device = get_gpu_devices()[device_id];
    std::ostringstream message;
    message << "PCI address query is not supported by GPU device " << device_id << " (\""
            << gpu_device.get_info<::sycl::info::device::name>() << "\").";
    throw ::sycl::exception(::sycl::make_error_code(::sycl::errc::feature_not_supported), message.str());
}

std::optional<std::string> try_get_uuid(std::uint32_t device_id) {
    check_device_id(device_id);
#if defined(SYCL_EXT_INTEL_DEVICE_INFO) && (SYCL_EXT_INTEL_DEVICE_INFO >= 2)
    const ::sycl::device & gpu_device = get_gpu_devices()[device_id];
    if (gpu_device.has(::sycl::aspect::ext_intel_device_info_uuid)) {
        constexpr char hex_digits[] = "0123456789abcdef";
        const auto bytes = gpu_device.get_info<::sycl::ext::intel::info::device::uuid>();
        std::string uuid;
        uuid.reserve(2 * bytes.size());
        for (const unsigned char byte : bytes) {
            uuid += hex_digits[byte >> 4];
            uuid += hex_digits[byte & 0xF];
        }
        return uuid;
    }
#endif
    return std::nullopt;
}

std::string get_uuid(std::uint32_t device_id) {
    if (auto uuid = try_get_uuid(device_id)) {
        return *std::move(uuid);
    }
    const ::sycl::device & gpu_device = get_gpu_devices()[device_id];
    std::ostringstream message;
    message << "UUID query is not supported by GPU device " << device_id << " (\""
            << gpu_device.get_info<::sycl::info::device::name>() << "\").";
    throw ::sycl::exception(::sycl::make_error_code(::sycl::errc::feature_not_supported), message.str());
}

std::uint32_t get_num_compute_units(std::uint32_t device_id) {
    check_device_id(device_id);
    return static_cast<std::uint32_t>(get_gpu_devices()[device_id].get_info<::sycl::info::device::max_compute_units>());
}

namespace {

const std::vector<std::vector<std::size_t>> & get_sub_group_sizes(void) {
    static const std::vector<std::vector<std::size_t>> sub_group_sizes = []() {
        std::vector<std::vector<std::size_t>> sizes;
        for (const ::sycl::device & gpu_device : get_gpu_devices()) {
            sizes.push_back(gpu_device.get_info<::sycl::info::device::sub_group_sizes>());
        }
        return sizes;
    }();
    return sub_group_sizes;
}

}  // namespace

std::uint32_t get_warp_size(std::uint32_t device_id) {
    static const std::vector<std::uint32_t> warp_sizes = []() {
        std::vector<std::uint32_t> sizes;
        for (const auto & sub_group_sizes : get_sub_group_sizes()) {
            const auto largest = std::max_element(sub_group_sizes.begin(), sub_group_sizes.end());
            sizes.push_back(largest == sub_group_sizes.end() ? 1U : static_cast<std::uint32_t>(*largest));
        }
        return sizes;
    }();
    check_device_id(device_id);
    return warp_sizes[device_id];
}

bool supports_sub_group_size(std::uint32_t size, std::uint32_t device_id) {
    check_device_id(device_id);
    const auto & sizes = get_sub_group_sizes()[device_id];
    return std::find(sizes.begin(), sizes.end(), std::size_t{size}) != sizes.end();
}

std::size_t get_shared_memory_per_block(std::uint32_t device_id) {
    check_device_id(device_id);
    return static_cast<std::size_t>(get_gpu_devices()[device_id].get_info<::sycl::info::device::local_mem_size>());
}

std::size_t get_shared_memory_per_compute_unit(std::uint32_t device_id) {
    return get_shared_memory_per_block(device_id);
}

bool supports_device_atomic_add_f64(std::uint32_t device_id) {
    check_device_id(device_id);
    const ::sycl::device & gpu_device = get_gpu_devices()[device_id];
    if (not gpu_device.has(::sycl::aspect::fp64) || not gpu_device.has(::sycl::aspect::atomic64)) {
        return false;
    }
    const auto scopes = gpu_device.get_info<::sycl::info::device::atomic_memory_scope_capabilities>();
    return std::find(scopes.begin(), scopes.end(), ::sycl::memory_scope::device) != scopes.end();
}

bool is_integrated(std::uint32_t device_id) {
    check_device_id(device_id);
    return false;
}

const ::sycl::device & get_current_gpu_device(void) {
    const std::vector<::sycl::device> & gpus = get_gpu_devices();
    if (current_device >= gpus.size()) {
        throw ::sycl::exception(::sycl::make_error_code(::sycl::errc::runtime), "No GPU device found.");
    }
    return gpus[current_device];
}

std::uint32_t get_max_launch_blocks(std::uint32_t block_threads) {
    if (block_threads == 0) {
        throw std::invalid_argument("caribou: grid query requires a positive block-thread count.");
    }
    constexpr auto index_limit = std::numeric_limits<std::uint32_t>::max();
#if defined(SYCL_EXT_ONEAPI_MAX_WORK_GROUP_QUERY)
    static const auto grid_limits = []() {
        std::vector<std::uint32_t> limits;
        for (const auto & device : get_gpu_devices()) {
            const auto groups = device.get_info<::sycl::ext::oneapi::experimental::info::device::max_work_groups<3>>();
            limits.push_back(static_cast<std::uint32_t>(std::min<std::size_t>(groups[2], index_limit)));
        }
        return limits;
    }();
    check_device_id(current_device);
    const auto grid_limit = grid_limits[current_device];
    if (grid_limit == 0) {
        throw std::runtime_error("caribou: device reports no launch work groups.");
    }
#else
    constexpr auto grid_limit = index_limit;
#endif
    return grid_stride_block_limit(grid_limit, block_threads);
}

std::uint32_t get_grid_stride_blocks(std::uint32_t device_id, std::uint32_t block_threads) {
    if (block_threads == 0) {
        throw std::invalid_argument("caribou: grid query requires a positive block-thread count.");
    }
    const auto units = get_num_compute_units(device_id);
    auto blocks = std::min(units, std::numeric_limits<std::uint32_t>::max() / block_threads);
#if defined(SYCL_EXT_ONEAPI_MAX_WORK_GROUP_QUERY)
    const auto max_groups =
        get_gpu_devices()[device_id].get_info<::sycl::ext::oneapi::experimental::info::device::max_work_groups<3>>();
    blocks = static_cast<std::uint32_t>(std::min<std::size_t>(blocks, max_groups[2]));
#endif
    if (blocks == 0) {
        throw std::runtime_error("caribou: device reports no grid-stride work groups.");
    }
    return blocks;
}

::caribou::LaunchLimits get_launch_limits(std::uint32_t device_id) {
    check_device_id(device_id);
    const auto & device = get_gpu_devices()[device_id];
    return {device.get_info<::sycl::info::device::max_work_group_size>(),
            device.get_info<::sycl::info::device::max_work_item_sizes<3>>()[2],
            device.get_info<::sycl::info::device::max_parameter_size>()};
}

}  // namespace caribou::impl
