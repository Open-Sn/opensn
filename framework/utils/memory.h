// SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#pragma once

#include <cstdint>
#include <optional>
#include <string>
#include <utility>
#include <vector>

namespace opensn
{

/// Returns this process's peak (high-water-mark) resident set size, in bytes.
std::optional<std::uint64_t> GetPeakMemoryUsageBytes();

/**
 * Sum the peak resident set sizes of all MPI ranks.
 * Collective over all ranks.
 *
 * \return Sum in bytes, or no value if a rank cannot read its peak.
 */
std::optional<std::uint64_t> GetTotalPeakMemoryUsageBytes();

/**
 * Get an upper bound on this rank's peak requested device bytes tracked by Caribou.
 * Read after all allocating or freeing host threads synchronize with the caller.
 *
 * \return Peak in bytes. It is 0 in GPU builds when this rank made no nonempty device allocation.
 * CPU-only builds return no value.
 */
std::optional<std::uint64_t> GetPeakDeviceMemoryUsageBytes();

/**
 * Sum the per-rank device allocation peaks over all MPI ranks.
 * Collective over all ranks in GPU builds. CPU-only builds make no MPI call.
 *
 * \return Sum in bytes, or no value when no rank made a nonempty device allocation. CPU-only builds
 * return no value.
 */
std::optional<std::uint64_t> GetTotalPeakDeviceMemoryUsageBytes();

/**
 * Format the end-of-run lines that report the total peak host and device memory usage.
 * Collective over all ranks. Every rank does the same reductions in the same order.
 *
 * The host line reports GetTotalPeakMemoryUsageBytes() when it has a value. The device line reports
 * GetTotalPeakDeviceMemoryUsageBytes() when it has a value, and the number of MPI ranks in the sum.
 * When both lines are present, a third line reports their sum, which is an upper bound on the peak
 * of host RSS plus tracked requested device bytes. The values are in decimal GB (10^9 bytes)
 * with up to six significant digits. All labels have the same width.
 *
 * \param other_lines Pairs of a label and a value to print after the memory lines.
 * \return Report lines. Each line ends with a newline.
 */
std::string
GetPeakMemoryUsageReport(const std::vector<std::pair<std::string, std::string>>& other_lines = {});

} // namespace opensn
