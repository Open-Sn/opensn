// SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#include "framework/utils/memory.h"
#include "framework/runtime.h"
#include <sys/resource.h>
#include <algorithm>
#include <cstddef>
#include <iomanip>
#include <sstream>
#include <string>
#include <utility>
#include <vector>

#ifdef __OPENSN_WITH_GPU__
#include "external/caribou/caribou/device_memory.hpp"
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
  // Default stream precision gives up to six significant digits.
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
