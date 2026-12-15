// SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#pragma once

#include <cstddef>
#include <cstdint>

namespace opensn::gpu_kernel
{

/// Estimate the per-group solve work shared by the fixed and row kernels.
constexpr unsigned int
GetRowSolveWork(unsigned int ndofs)
{
  // ComputeGMS counts one material term and one source term per matrix entry.
  constexpr unsigned int assembly_per_entry = 2;
  // One pivot reciprocal and one right-hand-side scaling per row in GaussianElimination.
  constexpr unsigned int rhs_scaling_per_row = 2;
  // One pivot-column update, one RHS update, and one back substitution per trailing row.
  constexpr unsigned int extra_per_trailing_row = 3;

  auto work = assembly_per_entry * (ndofs * ndofs) + rhs_scaling_per_row * ndofs;
  for (unsigned int r = 1; r < ndofs; ++r)
    work += r * (r + extra_per_trailing_row);
  return work;
}

/**
 * Select the tile width with the least estimated work per resident thread, or zero for fixed DOF.
 * The fixed kernel assembles geometry for each group. A row tile shares that work among its lanes
 * and charges solve work for its padded group count. Each estimate uses the kernel's own residency
 * at its launch geometry. This is a work and occupancy heuristic. It does not model a partially
 * filled GPU, instruction latency, or memory throughput.
 */
template <class ResidentThreads>
unsigned int
EstimateRowTileWidth(unsigned int groups,
                     unsigned int ndofs,
                     unsigned int wave_size,
                     unsigned int block_size,
                     std::size_t max_tiles,
                     unsigned int solve_work,
                     const ResidentThreads& resident_threads)
{
  // Streaming assembly uses one term for each of the three direction components.
  constexpr unsigned int geometry_per_entry = 3;
  const auto entries = ndofs * ndofs;
  auto best_work = std::uint64_t{groups} * (solve_work + geometry_per_entry * entries);
  unsigned int best_width = 0;
  auto best_threads = std::uint64_t{resident_threads(false, false, 0U)};
  for (auto width = wave_size; width > 1; width /= 2)
  {
    if (block_size / width > max_tiles)
      break;
    const auto tiles = 1 + (groups - 1) / width;
    const auto padded_groups = std::uint64_t{tiles} * width;
    const auto geometry_work = geometry_per_entry * (1 + (entries - 1) / width);
    const auto work = padded_groups * (solve_work + geometry_work);
    const auto packed = groups % width != 0 or width != wave_size;
    const auto row_threads = std::uint64_t{resident_threads(true, packed, width)};
    if (work * best_threads < best_work * row_threads)
    {
      best_work = work;
      best_threads = row_threads;
      best_width = width;
    }
  }
  return best_width;
}

} // namespace opensn::gpu_kernel
