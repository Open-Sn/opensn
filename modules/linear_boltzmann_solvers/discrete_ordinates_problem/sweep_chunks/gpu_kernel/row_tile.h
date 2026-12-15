// SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#pragma once

#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep_chunks/gpu_kernel/round_up.h"
#include "caribou/main.hpp"
#include <cstdint>

namespace opensn::gpu_kernel
{

/// Cell, direction, and group of one lane of a row tile.
struct RowTileLane
{
  /// Cell index in the launch (or in the slot of a fused launch).
  unsigned int cell;
  /// Direction index in the angle set.
  unsigned int angle;
  /**
   * Group index in the groupset.
   * A padding lane has a value equal to or larger than the number of groups.
   */
  unsigned int group;

  /// Keep padding lanes at sub-group barriers by giving them a valid cell and an inactive group.
  /// CBC keeps padding for every scheduled row tile. AAH keeps it for nonempty packed rows.
  __CRB_DEVICE_FUNC__ bool
  SelectCell(unsigned int num_cells, unsigned int inactive_group, bool keep_padding)
  {
    if (cell < num_cells)
      return true;
    if (not keep_padding or not caribou::sync_lanes_needs_sub_group)
      return false;
    cell = num_cells - 1;
    group = inactive_group;
    return true;
  }
};

/// Number of tiles for one direction of a cell. Both arguments must be positive.
CRB_HOST_DEVICE constexpr unsigned int
GetRowTilesPerAngle(unsigned int groups, unsigned int tile_width)
{
  return 1 + (groups - 1) / tile_width;
}

/**
 * Get the cell, direction, and group of a lane in the row kernels (AAH and CBC).
 * A tile has tile_width lanes and holds consecutive groups of one cell and one direction. A block
 * of threshold lanes holds threshold / tile_width tiles. Tiles go in cell order, then in direction
 * order, then in group order. If tile_width does not divide the number of groups, the last tile of
 * each direction has padding lanes.
 *
 * \param block Block index in the launch (or in the slot of a fused launch).
 * \param thread Thread index in the block.
 * \param tile_width Lanes in one tile: a power of 2 that divides threshold.
 * \param groups Number of groups in the groupset (one or more).
 * \param angles Number of directions of each cell.
 * \return Cell, direction, and group of the lane.
 */
__CRB_DEVICE_FUNC__ RowTileLane
GetRowTileLane(unsigned int block,
               unsigned int thread,
               unsigned int tile_width,
               unsigned int groups,
               unsigned int angles)
{
  const auto tiles_per_angle = GetRowTilesPerAngle(groups, tile_width);
  const auto tiles_per_cell = angles * tiles_per_angle;
  const auto tile = block * (threshold / tile_width) + thread / tile_width;
  const auto cell_tile = tile % tiles_per_cell;
  return {tile / tiles_per_cell,
          cell_tile / tiles_per_angle,
          (cell_tile % tiles_per_angle) * tile_width + (thread & (tile_width - 1))};
}

/**
 * Get the number of blocks that the row tiles of some cells use.
 *
 * \param cells Number of cells (one or more).
 * \param tiles_per_cell Row tiles of each cell.
 * \param tiles_per_block Row tiles in one block.
 * \return Number of blocks.
 */
inline std::uint32_t
GetRowBlocks(std::uint32_t cells, unsigned int tiles_per_cell, unsigned int tiles_per_block)
{
  const auto tiles = std::uint64_t{cells} * tiles_per_cell;
  return static_cast<std::uint32_t>(1 + (tiles - 1) / tiles_per_block);
}

} // namespace opensn::gpu_kernel
