// SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#pragma once

#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep_chunks/gpu_kernel/row_tile_cost.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep_chunks/gpu_kernel/sweep_rows.h"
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
  /**
   * Lanes in one tile.
   * Zero if the groupset does not use a row kernel.
   */
  unsigned int tile_width = 0;
  /// True for tiles in dynamic shared memory with possible padding lanes (see SweepRows).
  bool packed = false;
  /// Cell subtype shared by all local cells.
  CellType shape = CellType::GHOST;
  /// Diagnostic for the selected shape.
  const char* name = nullptr;
};

/// Check the face layout before using a row kernel's fixed cell shape.
inline bool
HasRowShape(const DiscreteOrdinatesProblem& problem, const RowShapeTraits& shape)
{
  const auto& cells = problem.GetGrid()->GetLocalCells();
  const auto& discretization = problem.GetSpatialDiscretization();
  return std::ranges::all_of(
    cells,
    [&](const auto& cell)
    {
      if (cell->GetSubType() != shape.type or cell->faces.size() != shape.faces)
        return false;
      const auto& faces = discretization.GetCellMapping(*cell).GetFaceNodeMappings();
      if (not shape.HasMixedFaces())
        return std::ranges::all_of(
          faces, [&](const auto& nodes) { return nodes.size() == shape.face_nodes; });

      unsigned int triangles = 0;
      for (const auto& nodes : faces)
      {
        if (nodes.size() == 3)
          ++triangles;
        else if (nodes.size() != shape.face_nodes)
          return false;
      }
      return triangles == shape.triangle_faces;
    });
}

/**
 * Get the tile width of the row kernel with the smallest estimated time, or zero if the fixed-DOF
 * kernel has a smaller estimate. The estimate is the operation count of all lanes, including
 * padding lanes, divided by the resident threads of the kernel that runs.
 *
 * \param groups Number of groups in the groupset.
 * \param shape Traits of the common local cell shape.
 * \param resident_threads Callable (bool rows, bool packed, unsigned int tile_width, CellType
 * shape). It gives the resident threads of a kernel on one compute unit. With rows equal to false,
 *        it gives the value for the fixed-DOF kernel.
 * \return Tile width, or zero for the fixed-DOF kernel.
 */
template <class ResidentThreads>
unsigned int
GetRowTileWidth(unsigned int groups,
                const RowShapeTraits& shape,
                const ResidentThreads& resident_threads)
{
  const auto shared_bytes = crb::get_shared_memory_per_block(crb::get_current_device());
  const auto bytes = DispatchRowShape(
    shape.type, []<unsigned int n, bool is_quad>() { return sizeof(WaveMatrices<n, is_quad>); });
  const auto max_tiles = shared_bytes / bytes;
  return EstimateRowTileWidth(
    groups,
    shape.nodes,
    ROW_WAVE_SIZE,
    threshold,
    max_tiles,
    GetRowSolveWork(shape.nodes),
    [&](bool row_streamed, bool packed_rows, unsigned int width)
    { return resident_threads(row_streamed, packed_rows, width, shape.type); });
}

/**
 * Select the CBC row kernel for one groupset on this rank in steady or transient mode. A row
 * kernel needs a CUDA warp, a HIP wavefront, or a SYCL sub-group of ROW_WAVE_SIZE lanes and more
 * than one group. Each rank needs a uniform mesh of triangles, quadrilaterals, tetrahedra,
 * pyramids, wedges, or hexahedra. Deterministic sweeps use the same kernels: they sum the flux
 * moments and outflows on the host from the stored angular flux.
 * Device CBC uses rows for every launch that fits the device launch limit.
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
  const auto& cells = problem.GetGrid()->GetLocalCells();
  if (cells.empty() or groups <= 1)
    return {};

  const auto subtype = cells.front()->GetSubType();
  const auto* const end = row_shapes.data() + row_shapes.size();
  const auto* const shape =
    std::ranges::find(row_shapes.data(), end, subtype, &RowShapeTraits::type);
  if (shape == end or shape->nodes != ndofs or not crb::supports_sub_group_size(ROW_WAVE_SIZE))
    return {};

  if (not HasRowShape(problem, *shape))
    return {};

  const auto width = GetRowTileWidth(groups, *shape, resident_threads);
  if (width == 0)
    return {};

  return {width, groups % width != 0, subtype, shape->name};
}

} // namespace opensn::gpu_kernel
