// SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep_chunks/gpu_kernel/cbcd_batch_slot.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep_chunks/gpu_kernel/row_tile.h"
#include "gtest/gtest.h"
#include <array>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <vector>

using namespace opensn::gpu_kernel;

// Every cell, direction, and group has exactly one lane, and each block has work.
TEST(RowTile, EachGroupHasOneLane)
{
  for (unsigned int width = ROW_WAVE_SIZE; width != 0; width /= 2)
    for (const auto groups : {1U, 7U, 14U, 31U, 32U, 33U, 63U, 64U, 65U, threshold + 1})
      for (const auto angles : {1U, 3U})
        for (const auto cells : {1U, 2U, threshold + 1})
        {
          SCOPED_TRACE(::testing::Message() << "width=" << width << " groups=" << groups
                                            << " angles=" << angles << " cells=" << cells);
          std::vector<unsigned int> lanes(std::size_t{cells} * angles * groups);
          const auto blocks = CountRowBlocks(cells, angles, groups, width);
          for (unsigned int block = 0; block < blocks; ++block)
          {
            unsigned int active = 0;
            for (unsigned int thread = 0; thread < threshold; ++thread)
            {
              const auto lane = GetRowTileLane(block, thread, width, groups, angles);
              if (lane.cell >= cells or lane.group >= groups)
                continue;
              ASSERT_LT(lane.angle, angles);
              ++lanes[(std::size_t{lane.cell} * angles + lane.angle) * groups + lane.group];
              ++active;
            }
            EXPECT_GT(active, 0U);
          }
          for (const auto count : lanes)
            ASSERT_EQ(count, 1U);
        }
}

// A launch can hold angle sets with a different number of directions and groups.
TEST(RowTile, SlotsWithDifferentStrides)
{
  constexpr unsigned int cells = threshold + 1;
  constexpr std::array<unsigned int, 2> strides{7, threshold + 1};
  for (unsigned int width = ROW_WAVE_SIZE; width != 0; width /= 2)
  {
    CBCD_LaunchOf<CBCD_SMALL_LAUNCH_BYTES> launch{};
    launch.num_slots = 2;
    std::uint32_t block_end = 0;
    for (std::uint32_t j = 0; j < 2; ++j)
    {
      block_end += static_cast<std::uint32_t>(CountRowBlocks(cells, 1, strides.at(j), width));
      launch.SetSlot(j, {block_end, 0, cells, CBCD_LOCAL_ONLY, j, width});
    }
    std::array<std::vector<unsigned int>, 2> lanes;
    for (std::size_t j = 0; j < lanes.size(); ++j)
      lanes.at(j).resize(std::size_t{cells} * strides.at(j));
    for (std::uint32_t b = 0; b < block_end; ++b)
    {
      const auto [j, block] = GetCBCDSlotBlock(launch, b);
      ASSERT_LT(j, 2U);
      for (unsigned int thread = 0; thread < threshold; ++thread)
      {
        const auto lane = GetRowTileLane(
          static_cast<unsigned int>(block), thread, launch.GetSlot(j).tile_width, strides.at(j), 1);
        if (lane.cell < cells and lane.group < strides.at(j))
          ++lanes.at(j).at(std::size_t{lane.cell} * strides.at(j) + lane.group);
      }
    }
    for (const auto& slot : lanes)
      for (const auto count : slot)
        ASSERT_EQ(count, 1U);
  }
}

TEST(RowTile, BlockCountsDoNotWrap)
{
  constexpr auto u32 = std::numeric_limits<std::uint32_t>::max();
  constexpr std::uint64_t tiles_per_block = threshold / ROW_WAVE_SIZE;
  EXPECT_EQ(CountRowBlocks(1, 1, 1, ROW_WAVE_SIZE), 1U);
  EXPECT_EQ(CountRowBlocks(1, 1, threshold, ROW_WAVE_SIZE), 1U);
  EXPECT_EQ(CountRowBlocks(1, 1, threshold + 1, ROW_WAVE_SIZE), 2U);
  EXPECT_EQ(CountRowBlocks(u32, 1, 1, ROW_WAVE_SIZE),
            1 + (std::uint64_t{u32} - 1) / tiles_per_block);
  EXPECT_EQ(CountRowBlocks(u32, 1, threshold, ROW_WAVE_SIZE), u32);
  EXPECT_EQ(CountRowBlocks(u32, 1, 2 * threshold, ROW_WAVE_SIZE), 2 * std::uint64_t{u32});
}
