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

/// Collectively sums the peak host RSS over all MPI ranks with a value on every rank.
std::optional<std::uint64_t> GetTotalPeakMemoryUsageBytes();

/**
 * Returns the peak live bytes that this rank requested through OpenSn device allocations.
 *
 * Returns 0 in GPU builds when this rank made no nonempty device allocation. Returns no value in
 * CPU-only builds. The value is an upper bound on the live requested bytes only after every
 * allocating thread has a happens-before link to the calling thread. A thread join or a stream
 * synchronization makes such a link.
 */
std::optional<std::uint64_t> GetPeakDeviceMemoryUsageBytes();

/**
 * Returns the sum of the per-rank device allocation peaks over all MPI ranks.
 *
 * Collective over all ranks in GPU builds. Returns no value when no rank made a nonempty device
 * allocation. In CPU-only builds, returns no value without an MPI collective.
 */
std::optional<std::uint64_t> GetTotalPeakDeviceMemoryUsageBytes();

/**
 * Returns the end-of-run lines that report the total peak host and device memory usage, followed
 * by other aligned lines.
 *
 * The host line reports GetTotalPeakMemoryUsageBytes() when it has a value. The device line
 * reports GetTotalPeakDeviceMemoryUsageBytes() when it has a value, and the number of MPI ranks
 * in the sum. When both lines are present, a
 * third line reports their sum. The sum is an upper bound on the peak of host RSS plus OpenSn
 * device bytes. Each line ends with a newline. The values are in decimal GB (10^9 bytes) with
 * six significant digits. The lines in other_lines follow the
 * memory lines. All labels have the same width. The decimal points and the units of the memory
 * values line up, and the other values start in the same column.
 *
 * \param other_lines Pairs of a label and a value to print after the memory lines.
 *
 * Collective over all ranks. Every rank does the same reductions in the same order.
 */
std::string
GetPeakMemoryUsageReport(const std::vector<std::pair<std::string, std::string>>& other_lines = {});

} // namespace opensn
