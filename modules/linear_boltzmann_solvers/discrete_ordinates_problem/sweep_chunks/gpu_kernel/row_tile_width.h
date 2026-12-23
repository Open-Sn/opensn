// SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#pragma once

#include <algorithm>
#include <cassert>
#include <cstdint>
#include <limits>
#include <span>

namespace opensn::gpu_kernel
{

/// Row tile width that a row kernel can use on the device.
struct RowTileWidth
{
  /// Lanes in one tile.
  unsigned int lanes = 0;
  /**
   * Blocks of tiles with this width that one launch can have on the device at the same time. If
   * several launches share the device, this is the launch's share of it.
   */
  std::uint64_t resident_blocks = 0;
};

/**
 * Choose the tile width of one launch.
 * With fewer groups than lanes in a wave, a tile of one wave has idle lanes. Narrow tiles put
 * several directions or cells in one wave, so the launch has fewer blocks and fewer idle lanes.
 * That helps only if the launch has more blocks than the device can hold at the same time. A
 * launch that fits the device runs all its tiles at once, and wide tiles spread them over more
 * compute units. The ratio of the blocks in the launch to the resident blocks, but at least one,
 * is the number of times that the launch fills the device. Choose the width with the smallest
 * number, and the widest of equal ones. Narrow tiles need more shared memory for each block, which
 * can lower the resident blocks. All widths give the same result.
 *
 * \param widths Usable widths, widest first (one or more).
 * \param block_threads Threads in one block.
 * \param get_blocks Function that returns the blocks of the launch for a number of lanes.
 * \return Lanes in one tile.
 */
template <typename GetBlocks>
unsigned int
SelectRowTileWidth(std::span<const RowTileWidth> widths,
                   unsigned int block_threads,
                   const GetBlocks& get_blocks)
{
  assert(not widths.empty());
  auto best = widths.front();
  if (widths.size() == 1)
    return best.lanes;
  std::uint64_t best_blocks = get_blocks(best.lanes);
  if (best_blocks <= best.resident_blocks)
    return best.lanes;
  for (const auto& width : widths.subspan(1))
  {
    const std::uint64_t launch_blocks = get_blocks(width.lanes);
    // The kernels index tiles with 32-bit integers.
    if (launch_blocks > std::numeric_limits<std::uint32_t>::max() / (block_threads / width.lanes))
      continue;
    const auto blocks = std::max(launch_blocks, width.resident_blocks);
    // Compare blocks / resident_blocks without a division.
    if (blocks * best.resident_blocks < best_blocks * width.resident_blocks)
    {
      best = width;
      best_blocks = blocks;
    }
  }
  return best.lanes;
}

} // namespace opensn::gpu_kernel
