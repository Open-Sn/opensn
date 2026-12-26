// SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#pragma once

#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep_chunks/gpu_kernel/row_tile_width.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep_chunks/gpu_kernel/sweep_rows.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/discrete_ordinates_problem.h"
#include "framework/mesh/mesh/mesh.h"
#include "caribou/main.hpp"
#include <algorithm>
#include <cstdint>
#include <ranges>
#include <vector>

namespace opensn::gpu_kernel
{

/// Row kernel of one groupset on this rank.
struct RowKernelSelection
{
  /**
   * Lanes in the widest tile, which spans one wave.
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

/**
 * Check the face layout before using a row kernel's fixed cell shape.
 * \param problem Problem.
 * \param shape Traits of the cell shape.
 * \return True if every local cell has the shape and the face node counts of the traits.
 */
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
 * Get the size in bytes of the geometry table that a row tile keeps in shared memory.
 * \param shape Cell shape.
 * \return Size in bytes.
 * \throw std::logic_error If the shape has no row kernel.
 */
inline std::size_t
GetRowTileBytes(CellType shape)
{
  return DispatchRowShape(shape,
                          []<CellType type>(RowShape<type>) { return sizeof(WaveMatrices<type>); });
}

/**
 * Get the width of the widest row tile, one wave. Return zero, for the fixed-DOF kernel, if the
 * shared memory of a block cannot hold its tiles.
 *
 * \param shape Traits of the common local cell shape.
 * \return ROW_WAVE_SIZE, or zero for the fixed-DOF kernel.
 */
inline unsigned int
GetRowTileWidth(const RowShapeTraits& shape)
{
  const auto shared_bytes = crb::get_shared_memory_per_block(crb::get_current_device());
  return threshold / ROW_WAVE_SIZE <= shared_bytes / GetRowTileBytes(shape.type) ? ROW_WAVE_SIZE
                                                                                 : 0U;
}

/**
 * Get the tile widths that SelectRowTileWidth can choose from for each launch, widest first.
 * Narrow tiles are possible if the groups do not fill the last wave of a direction and the shared
 * memory of a block can hold the tiles. SYCL has no query for the resident blocks of a kernel, so
 * its tiles always span one sub-group.
 *
 * \param rows Selection with a row kernel.
 * \param get_resident_blocks Function that returns the resident blocks per compute unit of the
 *        kernel for a tile width. Zero means that the kernel cannot run with that width.
 * \return Usable tile widths (one or more).
 */
template <typename GetResidentBlocks>
std::vector<RowTileWidth>
GetRowTileWidths(const RowKernelSelection& rows, const GetResidentBlocks& get_resident_blocks)
{
  std::vector<RowTileWidth> widths{{rows.tile_width, 0}};
  if (not rows.packed)
    return widths;
  const std::uint64_t resident = get_resident_blocks(rows.tile_width);
  if (resident == 0)
    return widths;
  const auto device = crb::get_current_device();
  const std::uint64_t units = crb::get_num_compute_units(device);
  const auto max_tiles = crb::get_shared_memory_per_block(device) / GetRowTileBytes(rows.shape);
  widths.front().resident_blocks = units * resident;
  for (auto lanes = rows.tile_width / 2; lanes > 1 and threshold / lanes <= max_tiles; lanes /= 2)
    if (const auto blocks = get_resident_blocks(lanes); blocks != 0)
      widths.push_back({lanes, units * blocks});
  return widths;
}

/**
 * Select the row kernel for one groupset on this rank in steady or transient mode.
 * AAH and CBC use the same rules. A row kernel needs a group of ROW_WAVE_SIZE lanes that
 * execute together, and more than one energy group. Each rank needs a uniform mesh of triangles,
 * quadrilaterals, tetrahedra, pyramids, wedges, or hexahedra. Deterministic sweeps use the same
 * kernels. They sum the flux moments and outflows on the host from the stored angular flux.
 * Device AAH uses the fixed kernel for a launch that exceeds the device launch limit. Device CBC
 * puts fewer cells in each launch instead. Both choose the tile width of each launch with
 * SelectRowTileWidth.
 *
 * \param problem Problem.
 * \param groups Number of groups in the groupset.
 * \param ndofs DOF count of every local cell, or zero if the local cells have different counts.
 * \return Selection. The tile width is zero if the groupset does not use a row kernel.
 */
inline RowKernelSelection
SelectRowKernel(const DiscreteOrdinatesProblem& problem, unsigned int groups, std::uint32_t ndofs)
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

  const auto width = GetRowTileWidth(*shape);
  if (width == 0)
    return {};

  return {width, groups % width != 0, subtype, shape->name};
}

} // namespace opensn::gpu_kernel
