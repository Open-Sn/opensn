// SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#include "framework/gpu/device_memory.h"
#include "framework/logging/log.h"
#include "caribou/main.hpp"
#include <cstdint>
#include <exception>

namespace crb = caribou;

namespace opensn
{

void
LogDeviceMemoryCheck(const std::string& point, bool gpu_in_use)
{
  if (log.GetVerbosity() < 1)
    return;
  if (not gpu_in_use and crb::get_device_memory_usage().peak_bytes == 0)
    return;
  const auto gigabytes = [](double bytes) { return bytes / 1.0e9; };
  try
  {
    const auto device = crb::get_current_device();
    const auto info = crb::get_memory_info(device);
    const auto tracked = crb::get_memory_usage(crb::MemoryKind::device, device).live_bytes;
    auto stream = log.LogAllVerbose1();
    stream << "Device memory " << point << ": device " << device << ", OpenSn live "
           << gigabytes(static_cast<double>(tracked)) << " GB";
    if (info.free_bytes)
    {
      const auto used = info.total_bytes - *info.free_bytes;
      stream << ", runtime in use " << gigabytes(static_cast<double>(used))
             << " GB, not tracked by OpenSn "
             << gigabytes(static_cast<double>(used) - static_cast<double>(tracked)) << " GB";
    }
    else
      stream << ", runtime in use unknown";
    stream << ", device total " << gigabytes(static_cast<double>(info.total_bytes)) << " GB";
  }
  catch (const std::exception& error)
  {
    log.LogAllVerbose1() << "Device memory " << point << ": the query failed: " << error.what();
  }
}

} // namespace opensn
