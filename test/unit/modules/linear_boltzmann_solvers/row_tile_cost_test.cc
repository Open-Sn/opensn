// SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep_chunks/gpu_kernel/row_tile_cost.h"
#include <gtest/gtest.h>
#include <algorithm>
#include <array>

namespace opensn::gpu_kernel
{
namespace
{

template <class ResidentThreads>
unsigned int
OriginalTileWidth(unsigned int groups,
                  unsigned int ndofs,
                  unsigned int wave_size,
                  unsigned int block_size,
                  unsigned int max_tiles,
                  const ResidentThreads& resident_threads)
{
  const auto entries = ndofs * ndofs;
  auto solve_work = 2 * entries + 2 * ndofs;
  for (unsigned int r = 1; r < ndofs; ++r)
    solve_work += r * (r + 3);

  auto best_work = std::uint64_t{groups} * (solve_work + 3 * entries);
  unsigned int best_width = 0;
  const std::uint64_t fixed_threads = resident_threads(false, false, 0U);
  auto best_threads = fixed_threads;
  for (auto width = wave_size; width > 1; width /= 2)
  {
    if (block_size / width > max_tiles)
      break;
    const auto tiles = 1 + (groups - 1) / width;
    const auto padded_groups = std::uint64_t{tiles} * width;
    const auto geometry_work = 3 * (1 + (entries - 1) / width);
    const auto work = padded_groups * (solve_work + geometry_work);
    const auto packed = groups % width != 0 or width != wave_size;
    const auto resident =
      std::min<std::uint64_t>(fixed_threads, resident_threads(true, packed, width));
    if (work * best_threads < best_work * resident)
    {
      best_work = work;
      best_threads = resident;
      best_width = width;
    }
  }
  return best_width;
}

TEST(RowTileCost, CompareWithCappedResidency)
{
  struct Shape
  {
    const char* name;
    unsigned int nodes;
  };

  // Quadrilaterals and tetrahedra share a DOF count. Test both shape cases.
  constexpr std::array shapes{Shape{"triangle", 3},
                              Shape{"quadrilateral", 4},
                              Shape{"tetrahedron", 4},
                              Shape{"pyramid", 5},
                              Shape{"wedge", 6},
                              Shape{"hexahedron", 8}};
  for (const auto [name, nodes] : shapes)
    for (const unsigned int wave_size : {32U, 64U})
    {
      constexpr unsigned int block_size = 128;
      // Step through the shared-memory limits that admit each power-of-two tile width in turn.
      for (unsigned int max_tiles = block_size / wave_size; max_tiles <= block_size / 2;
           max_tiles *= 2)
        for (unsigned int profile = 0; profile < 3; ++profile)
        {
          const auto resident_threads = [profile](bool rows, bool packed, unsigned int width)
          {
            constexpr unsigned int fixed = 1024;
            if (not rows or profile == 0)
              return fixed;
            if (profile == 1)
              // Synthetic register pressure in the packed specialization.
              return packed ? 896U : fixed;
            // Synthetic shared-memory pressure increasing as more tiles fill a block.
            return width >= 16 ? fixed : width >= 4 ? 768U : 512U;
          };

          for (unsigned int groups = 2; groups <= 512; ++groups)
          {
            const auto old_width =
              OriginalTileWidth(groups, nodes, wave_size, block_size, max_tiles, resident_threads);
            const auto work = GetRowSolveWork(nodes);
            const auto width = EstimateRowTileWidth(
              groups, nodes, wave_size, block_size, max_tiles, work, resident_threads);
            EXPECT_EQ(width, old_width) << name << " groups=" << groups << " wave=" << wave_size
                                        << " max_tiles=" << max_tiles << " profile=" << profile;
          }
        }
    }
}

TEST(RowTileCost, UsesHigherRowResidency)
{
  const auto resident_threads = [](bool rows, bool, unsigned int) { return rows ? 2048U : 1024U; };
  // Permit only width 32. For 12 groups with four DOFs, fixed work is 1440 and row work is 2400.
  // 2400 / 2048 < 1440 / 1024, whereas capping row residency at 1024 favors fixed.
  const auto work = GetRowSolveWork(4);
  EXPECT_EQ(32U, EstimateRowTileWidth(12, 4, 32, 128, 4, work, resident_threads));
  EXPECT_EQ(0U, OriginalTileWidth(12, 4, 32, 128, 4, resident_threads));
}

} // namespace
} // namespace opensn::gpu_kernel
