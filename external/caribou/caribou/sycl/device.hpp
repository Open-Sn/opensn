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
#include <vector>    // std::vector

#include "caribou/backend.hpp"
#include "caribou/device_limits.hpp"

namespace caribou::impl {

// Device
// ------

const std::vector<::sycl::device> & get_gpu_devices(void);

std::uint32_t get_num_gpus(void);

std::string get_pci_bus_id(std::uint32_t device_id);

std::string get_uuid(std::uint32_t device_id);

std::optional<std::string> try_get_pci_bus_id(std::uint32_t device_id);

std::optional<std::string> try_get_uuid(std::uint32_t device_id);

std::uint32_t get_num_compute_units(std::uint32_t device_id);

std::uint32_t get_current_device(void);

/** @brief Largest sub-group size of a GPU. The value is read once for each GPU and kept.*/
std::uint32_t get_warp_size(std::uint32_t device_id = get_current_device());

/**
 * @brief Check that @p size is one of the sub-group sizes of a GPU.
 * @details The function reads the sizes once for each GPU and keeps them.
 */
bool supports_sub_group_size(std::uint32_t size, std::uint32_t device_id);

std::size_t get_shared_memory_per_block(std::uint32_t device_id);

std::size_t get_shared_memory_per_compute_unit(std::uint32_t device_id);

/** @brief Check fp64, atomic64, and device memory scope for double-precision atomic addition.*/
bool supports_device_atomic_add_f64(std::uint32_t device_id);

bool is_integrated(std::uint32_t device_id);

void set_current_device(std::uint32_t device_id);

const ::sycl::device & get_current_gpu_device(void);

std::uint32_t get_max_launch_blocks(std::uint32_t block_threads);

/** @brief Bound a physical grid by compute units and the work-group limit when available.*/
std::uint32_t get_grid_stride_blocks(std::uint32_t device_id, std::uint32_t block_threads);

::caribou::LaunchLimits get_launch_limits(std::uint32_t device_id);

}  // namespace caribou::impl
