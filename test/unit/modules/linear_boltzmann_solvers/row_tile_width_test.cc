// SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep_chunks/gpu_kernel/row_tile_width.h"
#include "gtest/gtest.h"
#include <array>
#include <cstdint>
#include <limits>
#include <map>
#include <span>

using opensn::gpu_kernel::RowTileWidth;
using opensn::gpu_kernel::SelectRowTileWidth;

namespace
{

constexpr unsigned int block_threads = 128;

/// Blocks of a launch by tile width.
using LaunchBlocks = std::map<unsigned int, std::uint64_t>;

unsigned int
Select(std::span<const RowTileWidth> widths, const LaunchBlocks& blocks)
{
  return SelectRowTileWidth(
    widths, block_threads, [&](unsigned int lanes) { return blocks.at(lanes); });
}

} // namespace

// Each launch has 7 groups. A direction then needs one tile of 32, 16 or 8 lanes, or two tiles of
// 4 lanes, and a block of 128 threads holds 4, 8, 16 or 16 directions.

TEST(RowTileWidth, KeepsWideTilesIfTheLaunchFitsTheDevice)
{
  constexpr std::array<RowTileWidth, 4> widths{{{32, 1000}, {16, 1000}, {8, 1000}, {4, 1000}}};
  EXPECT_EQ(Select(widths, {{32, 1}, {16, 1}, {8, 1}, {4, 1}}), 32U);
  EXPECT_EQ(Select(widths, {{32, 1000}, {16, 500}, {8, 250}, {4, 250}}), 32U);
}

TEST(RowTileWidth, NarrowsOnlyUntilTheLaunchFitsTheDevice)
{
  constexpr std::array<RowTileWidth, 4> widths{{{32, 1000}, {16, 1000}, {8, 1000}, {4, 1000}}};
  EXPECT_EQ(Select(widths, {{32, 1200}, {16, 600}, {8, 300}, {4, 300}}), 16U);
  EXPECT_EQ(Select(widths, {{32, 4000}, {16, 2000}, {8, 1000}, {4, 1000}}), 8U);
}

TEST(RowTileWidth, UsesTheFewestBlocksOnAFullDevice)
{
  constexpr std::array<RowTileWidth, 4> widths{{{32, 1000}, {16, 1000}, {8, 1000}, {4, 1000}}};
  EXPECT_EQ(Select(widths, {{32, 16000}, {16, 8000}, {8, 4000}, {4, 4000}}), 8U);
}

TEST(RowTileWidth, CountsTheResidentBlocksLostToSharedMemory)
{
  constexpr std::array<RowTileWidth, 3> widths{{{32, 1000}, {16, 900}, {8, 400}}};
  EXPECT_EQ(Select(widths, {{32, 16000}, {16, 8000}, {8, 4000}}), 16U);
}

TEST(RowTileWidth, KeepsTheOnlyWidth)
{
  constexpr std::array<RowTileWidth, 1> widths{{{32, 0}}};
  EXPECT_EQ(Select(widths, {{32, 16000}}), 32U);
}

TEST(RowTileWidth, RejectsTileCountsAbove32Bits)
{
  constexpr std::array<RowTileWidth, 2> widths{{{32, 1000}, {2, 1000}}};
  constexpr std::uint64_t limit = std::numeric_limits<std::uint32_t>::max() / 64;
  EXPECT_EQ(Select(widths, {{32, 16 * limit}, {2, limit}}), 2U);
  EXPECT_EQ(Select(widths, {{32, 16 * limit}, {2, limit + 1}}), 32U);
}
