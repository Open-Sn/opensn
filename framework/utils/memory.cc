// SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#include "framework/utils/memory.h"
#include "framework/gpu/device_memory.h"
#include "framework/logging/log.h"
#include "framework/runtime.h"
#include <sys/resource.h>
#include <algorithm>
#include <array>
#include <cstddef>
#include <iomanip>
#include <sstream>
#include <string>
#include <utility>
#include <vector>

#ifdef __OPENSN_WITH_GPU__
#include "external/caribou/caribou/device_memory_usage.hpp"
#endif

namespace opensn
{

std::optional<std::uint64_t>
GetPeakMemoryUsageBytes()
{
  struct rusage usage{};
  if (getrusage(RUSAGE_SELF, &usage) != 0)
    return std::nullopt;
  // ru_maxrss is glibc's normal POSIX-mandated way to read this field, but some libc
  // implementations define it via an anonymous union which can trip clang-tidy
  const long max_rss = usage.ru_maxrss; // NOLINT(cppcoreguidelines-pro-type-union-access)
  // A successful call with max_rss == 0 means the platform doesn't actually fill in this
  // field rather than genuine zero peak usage
  if (max_rss <= 0)
    return std::nullopt;
  // ru_maxrss is in bytes on macOS/Darwin, but kilobytes on Linux
#ifdef __APPLE__
  return static_cast<std::uint64_t>(max_rss);
#else
  return static_cast<std::uint64_t>(max_rss) * 1024;
#endif
}

std::optional<std::uint64_t>
GetTotalPeakMemoryUsageBytes()
{
  const auto local_peak = GetPeakMemoryUsageBytes();
  const std::uint64_t local_peak_bytes = local_peak.value_or(0);
  const int local_available = local_peak.has_value() ? 1 : 0;

  std::uint64_t total_peak_bytes = 0;
  int all_available = 0;
  mpi_comm.all_reduce(local_peak_bytes, total_peak_bytes, mpi::op::sum<std::uint64_t>());
  mpi_comm.all_reduce(local_available, all_available, mpi::op::min<int>());

  if (!all_available)
    return std::nullopt;
  return total_peak_bytes;
}

std::optional<std::uint64_t>
GetPeakDeviceMemoryUsageBytes()
{
#ifdef __OPENSN_WITH_GPU__
  return caribou::get_device_memory_usage().peak_bytes;
#else
  return std::nullopt;
#endif
}

std::optional<std::uint64_t>
GetTotalPeakDeviceMemoryUsageBytes()
{
#ifdef __OPENSN_WITH_GPU__
  // A rank without a device allocation has a peak of 0, so it does not hide the other ranks.
  const std::uint64_t local_peak_bytes = GetPeakDeviceMemoryUsageBytes().value_or(0);
  std::uint64_t total_peak_bytes = 0;
  mpi_comm.all_reduce(local_peak_bytes, total_peak_bytes, mpi::op::sum<std::uint64_t>());
  if (total_peak_bytes == 0)
    return std::nullopt;
  return total_peak_bytes;
#else
  return std::nullopt;
#endif
}

void
LogDeviceMemoryCategoryReport()
{
#ifdef __OPENSN_WITH_GPU__
  // Every rank registers the categories in the same order, so an index names the same category on
  // every rank.
  RegisterDeviceMemoryCategories();
  LogDeviceMemoryCheck("at the end");

  // Per category: live device bytes at the device peak, device peak of the category, pinned host
  // peak, registered host peak. Each value is the sum over the device slots of this rank.
  constexpr std::size_t num_values = 4;
  constexpr std::size_t num_categories = caribou::max_memory_categories;
  const std::size_t num_registered = caribou::get_num_memory_categories();
  std::vector<std::uint64_t> local(num_categories * num_values, 0);
  for (std::size_t c = 0; c < num_registered; ++c)
  {
    const caribou::MemoryCategory category{static_cast<std::uint16_t>(c)};
    for (std::uint32_t device = 0; device <= caribou::max_memory_devices; ++device)
    {
      auto* values = local.data() + c * num_values;
      values[0] += caribou::get_live_bytes_at_peak(caribou::MemoryKind::device, device, category);
      values[1] +=
        caribou::get_memory_usage(caribou::MemoryKind::device, device, category).peak_bytes;
      values[2] +=
        caribou::get_memory_usage(caribou::MemoryKind::pinned_host, device, category).peak_bytes;
      values[3] += caribou::get_memory_usage(caribou::MemoryKind::registered_host, device, category)
                     .peak_bytes;
    }
  }

  const auto gigabytes = [](std::uint64_t bytes) { return static_cast<double>(bytes) / 1.0e9; };
  const auto has_values = [](const std::uint64_t* values)
  { return std::any_of(values, values + num_values, [](std::uint64_t v) { return v != 0; }); };
  for (std::size_t c = 0; c < num_registered; ++c)
  {
    const auto* values = local.data() + c * num_values;
    if (not has_values(values))
      continue;
    log.LogAllVerbose1() << "GPU memory of "
                         << caribou::get_memory_category_name({static_cast<std::uint16_t>(c)})
                         << ": " << gigabytes(values[0]) << " GB live at the device peak, "
                         << gigabytes(values[1]) << " GB device peak, " << gigabytes(values[2])
                         << " GB pinned host peak, " << gigabytes(values[3])
                         << " GB registered host peak";
  }

  // All ranks take part, also ranks without GPU memory.
  std::vector<std::uint64_t> max_values;
  std::vector<std::uint64_t> sum_values;
  mpi_comm.reduce(local, max_values, mpi::op::max<std::uint64_t>(), 0);
  mpi_comm.reduce(local, sum_values, mpi::op::sum<std::uint64_t>(), 0);
  if (mpi_comm.rank() != 0)
    return;
  const auto num_ranks = mpi_comm.size();
  for (std::size_t c = 0; c < num_registered; ++c)
  {
    const auto* max = max_values.data() + c * num_values;
    const auto* sum = sum_values.data() + c * num_values;
    if (not has_values(sum))
      continue;
    log.Log() << "GPU memory of "
              << caribou::get_memory_category_name({static_cast<std::uint16_t>(c)})
              << ", max and sum over " << num_ranks << (num_ranks == 1 ? " rank" : " ranks")
              << ": live at the device peak " << gigabytes(max[0]) << " and " << gigabytes(sum[0])
              << " GB, device peak " << gigabytes(max[1]) << " and " << gigabytes(sum[1])
              << " GB, pinned host peak " << gigabytes(max[2]) << " and " << gigabytes(sum[2])
              << " GB, registered host peak " << gigabytes(max[3]) << " and " << gigabytes(sum[3])
              << " GB";
  }
#endif
}

std::string
GetPeakMemoryUsageReport(const std::vector<std::pair<std::string, std::string>>& other_lines)
{
  // Every rank calls both functions in this order, so the reductions match on all ranks.
  const auto host_bytes = GetTotalPeakMemoryUsageBytes();
  const auto device_bytes = GetTotalPeakDeviceMemoryUsageBytes();

  struct Row
  {
    std::string label;
    std::string value;
    std::string note;
  };
  // Six significant digits, as the default stream format gives.
  const auto gigabytes = [](std::uint64_t bytes)
  {
    std::ostringstream value;
    value << static_cast<double>(bytes) / 1.0e9;
    return value.str();
  };
  std::vector<Row> rows;
  if (host_bytes)
    rows.push_back({"Total peak host memory usage:", gigabytes(*host_bytes), ""});
  if (device_bytes)
  {
    const auto num_ranks = mpi_comm.size();
    rows.push_back({"Total peak device memory usage:",
                    gigabytes(*device_bytes),
                    " (OpenSn allocations, " + std::to_string(num_ranks) +
                      (num_ranks == 1 ? " rank)" : " ranks)")});
  }
  if (host_bytes and device_bytes)
    rows.push_back({"Total peak host + device memory usage:",
                    gigabytes(*host_bytes + *device_bytes),
                    " (upper bound)"});

  // Align the labels of all lines. Align the decimal points of the memory values, and pad after
  // the values so that the units line up. The other values start in the same column as the memory
  // values.
  const auto integer_digits = [](const std::string& value)
  { return std::min(value.find('.'), value.size()); };
  std::size_t label_width = 0;
  std::size_t integer_width = 0;
  std::size_t fraction_width = 0;
  for (const auto& row : rows)
  {
    label_width = std::max(label_width, row.label.size());
    integer_width = std::max(integer_width, integer_digits(row.value));
    fraction_width = std::max(fraction_width, row.value.size() - integer_digits(row.value));
  }
  for (const auto& [label, value] : other_lines)
    label_width = std::max(label_width, label.size());
  std::ostringstream report;
  for (const auto& row : rows)
  {
    const auto integer_part = integer_digits(row.value);
    const auto fraction_part = row.value.size() - integer_part;
    report << std::left << std::setw(static_cast<int>(label_width)) << row.label << " "
           << std::string(integer_width - integer_part, ' ') << row.value
           << std::string(fraction_width - fraction_part, ' ') << " GB" << row.note << "\n";
  }
  for (const auto& [label, value] : other_lines)
    report << std::left << std::setw(static_cast<int>(label_width)) << label << " " << value
           << "\n";
  return report.str();
}

} // namespace opensn
