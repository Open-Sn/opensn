// SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#pragma once

// Row kernel selection for device AAH and device CBC sweeps.

#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep_chunks/gpu_kernel/cbcd_sweep_rows.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/discrete_ordinates_problem.h"
#include "framework/mesh/mesh/mesh.h"
#include "caribou/main.hpp"
#include <algorithm>
#include <cstdint>
#include <ranges>

namespace opensn::gpu_kernel
{

/// Row kernel of one groupset on this rank.
struct RowKernelSelection
{
  /// Lanes in one tile. Zero if the groupset does not use a row kernel.
  unsigned int tile_width = 0;
  /// True for tiles in dynamic shared memory with possible padding lanes (see SweepRows).
  bool packed = false;
  /// True for quadrilateral cells.
  bool quad = false;
  /// True for tetrahedral cells.
  bool tet = false;
};

/**
 * Get whether every local cell has the given row shape. A tetrahedron has four faces with three
 * mapped nodes each. A hexahedron has six faces with four mapped nodes each. A quadrilateral has
 * four edges with two mapped nodes each.
 */
inline bool
HasRowShape(const DiscreteOrdinatesProblem& problem, CellType subtype)
{
  const auto& cells = problem.GetGrid()->GetLocalCells();
  const auto& discretization = problem.GetSpatialDiscretization();
  const auto hex = subtype == CellType::HEXAHEDRON;
  const auto num_faces = hex ? 6U : 4U;
  const auto nodes_per_face = hex                                ? HEX_FACE_NODES
                              : subtype == CellType::TETRAHEDRON ? TET_FACE_NODES
                                                                 : QUAD_FACE_NODES;
  return not cells.empty() and
         std::ranges::all_of(
           cells,
           [&](const auto& cell)
           {
             if (cell->GetSubType() != subtype or cell->faces.size() != num_faces)
               return false;
             const auto& faces = discretization.GetCellMapping(*cell).GetFaceNodeMappings();
             return std::ranges::all_of(faces,
                                        [nodes_per_face](const auto& nodes)
                                        { return nodes.size() == nodes_per_face; });
           });
}

/**
 * Get the tile width of the row kernel with the smallest estimated time, or zero if the fixed-DOF
 * kernel has a smaller estimate. The estimate is the operation count of all lanes, including
 * padding lanes, divided by the resident threads of the kernel that runs.
 *
 * \param groups Number of groups in the groupset.
 * \param ndofs Cell DOF count: 4 or 8.
 * \param quad True for quadrilateral cells.
 * \param resident_threads Callable (bool rows, bool packed, unsigned int tile_width, bool quad).
 *        It gives the resident threads of a kernel on one compute unit. With rows equal to false,
 *        it gives the value for the fixed-DOF kernel.
 * \return Tile width, or zero for the fixed-DOF kernel.
 */
template <class ResidentThreads>
unsigned int
GetRowTileWidth(unsigned int groups,
                unsigned int ndofs,
                bool quad,
                const ResidentThreads& resident_threads)
{
  const auto shared_bytes = crb::get_shared_memory_per_block(crb::get_current_device());
  const auto bytes = ndofs == HEX_NODES ? sizeof(WaveMatrices<HEX_NODES>)
                     : quad             ? sizeof(WaveMatrices<TET_NODES, true>)
                                        : sizeof(WaveMatrices<TET_NODES>);
  const auto max_tiles = shared_bytes / bytes;
  const auto entries = ndofs * ndofs;

  // Count matrix assembly, source assembly, and elimination operations.
  auto solve_work = 2 * entries + 2 * ndofs;
  for (unsigned int r = 1; r < ndofs; ++r)
    solve_work += r * (r + 3);
  // The fixed kernel packs every group and assembles geometry in each lane.
  auto best_work = std::uint64_t{groups} * (solve_work + 3 * entries);
  unsigned int best_width = 0;
  const std::uint64_t fixed_threads = resident_threads(false, false, 0U, quad);
  auto best_threads = fixed_threads;
  for (auto width = ROW_WAVE_SIZE; width > 1; width /= 2)
  {
    if (threshold / width > max_tiles)
      break;
    const auto tiles = 1 + (groups - 1) / width;
    const auto padded_groups = std::uint64_t{tiles} * width;
    const auto geometry_work = 3 * (1 + (entries - 1) / width);
    const auto work = padded_groups * (solve_work + geometry_work);
    const auto packed = groups % width != 0 or width != ROW_WAVE_SIZE;
    const auto resident =
      std::min<std::uint64_t>(fixed_threads, resident_threads(true, packed, width, quad));
    // Account for a decrease in resident threads due to registers or shared memory.
    if (work * best_threads < best_work * resident)
    {
      best_work = work;
      best_threads = resident;
      best_width = width;
    }
  }
  return best_width;
}

/**
 * Select the row kernel for one groupset on this rank. AAH and CBC use the same rules. A row
 * kernel needs a CUDA warp, a HIP wavefront, or a SYCL sub-group of ROW_WAVE_SIZE lanes and more
 * than one group. Every local cell must have the same row shape: 8-DOF hexahedra, 4-DOF
 * quadrilaterals, or 4-DOF tetrahedra. With deterministic_sweeps, tetrahedra do not use rows. The
 * sweep chunks select tet rows only for narrow launches, and the order of the ready work can change
 * the launch widths.
 *
 * \param problem Problem.
 * \param groups Number of groups in the groupset.
 * \param ndofs DOF count of every local cell, or zero if the local cells have different counts.
 * \param resident_threads See GetRowTileWidth.
 * \return Selection. The tile width is zero if the groupset does not use a row kernel.
 */
template <class ResidentThreads>
RowKernelSelection
SelectRowKernel(const DiscreteOrdinatesProblem& problem,
                unsigned int groups,
                std::uint32_t ndofs,
                const ResidentThreads& resident_threads)
{
  RowKernelSelection selection;
  const auto& cells = problem.GetGrid()->GetLocalCells();
  const auto subtype = cells.empty() ? CellType::GHOST : cells.front()->GetSubType();
  const auto tet = subtype == CellType::TETRAHEDRON;
  const auto quad = subtype == CellType::QUADRILATERAL;
  const auto hex = subtype == CellType::HEXAHEDRON;
  const bool eligible =
    (hex and ndofs == HEX_NODES) or
    (ndofs == TET_NODES and (quad or (tet and not problem.GetOptions().deterministic_sweeps)));
  if (eligible and groups > 1 and crb::supports_sub_group_size(ROW_WAVE_SIZE) and
      HasRowShape(problem, subtype))
  {
    const auto width = GetRowTileWidth(groups, ndofs, quad, resident_threads);
    if (width != 0)
      selection = {width, groups % width != 0 or width != ROW_WAVE_SIZE, quad, tet};
  }
  return selection;
}

} // namespace opensn::gpu_kernel
