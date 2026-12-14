// SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#include "framework/gpu/device_binding.h"
#include "caribou/main.hpp"
#include <cstdint>
#include <optional>
#include <string>
#include <utility>
#include <vector>

namespace crb = caribou;

namespace opensn
{

namespace
{

// MIG instances of one GPU share its PCI bus ID but have their own UUIDs. No value is returned when
// the backend cannot supply the IDs of a GPU.
std::optional<std::vector<std::string>>
GetGPUHardwareIDs(std::uint32_t num_gpus)
{
  std::vector<std::string> ids;
  ids.reserve(num_gpus);
  for (std::uint32_t device = 0; device < num_gpus; ++device)
  {
    const auto pci_bus_id = crb::try_get_pci_bus_id(device);
    const auto uuid = crb::try_get_uuid(device);
    if (not pci_bus_id or not uuid)
      return std::nullopt;
    ids.push_back(*pci_bus_id + '/' + *uuid);
  }
  return ids;
}

} // namespace

std::vector<std::string>
GetVisibleGPUIDs()
{
  const std::uint32_t num_gpus = crb::get_num_gpus();
  if (auto ids = GetGPUHardwareIDs(num_gpus))
    return *std::move(ids);
  // CUDA and HIP always supply the IDs. The PCI bus ID and UUID queries of SYCL are extensions that
  // a device may not support. Device indices then stand in for them. They identify the GPUs
  // correctly when every rank lists all the GPUs of its node once and in the same order, or when
  // each rank sees only its own.
  std::vector<std::string> ids;
  ids.reserve(num_gpus);
  for (std::uint32_t device = 0; device < num_gpus; ++device)
    ids.push_back(std::string(GPU_INDEX_ID_PREFIX) + std::to_string(device));
  return ids;
}

void
SetCurrentGPU(int device)
{
  crb::set_current_device(static_cast<std::uint32_t>(device));
}

bool
GPUBackendIsCUDAOrHIP()
{
#if defined(__NVCC__) || defined(__HIPCC__)
  return true;
#else
  return false;
#endif
}

} // namespace opensn
