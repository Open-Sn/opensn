// SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#pragma once

#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep_chunks/gpu_kernel/round_up.h"
#include "framework/utils/error.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep_chunks/gpu_kernel/row_tile.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep_chunks/gpu_kernel/solver.h"
#include "framework/mesh/mesh/cell.h"
#include <array>
#include <cstddef>
#include <type_traits>

namespace opensn::gpu_kernel
{

/// Fixed node and face counts of a cell shape with a row kernel.
struct RowShapeTraits
{
  /// Cell shape.
  CellType type;
  /// Number of nodes in the cell.
  unsigned int nodes;
  /// Number of faces of the cell.
  unsigned int faces;
  /// Number of nodes on the largest face.
  unsigned int face_nodes;
  /// Number of three-node faces, or zero if no face has three nodes.
  unsigned int triangle_faces;
  /// Description of the row kernel for log messages.
  const char* name;

  /**
   * Check whether the shape has three-node faces and larger faces.
   * \return True if the faces have different node counts.
   */
  constexpr bool HasMixedFaces() const { return triangle_faces != 0 and triangle_faces < faces; }
};

/// Traits of every cell shape with a row kernel.
inline constexpr std::array row_shapes{
  RowShapeTraits{CellType::TRIANGLE, 3, 3, 2, 0, "row-streamed triangle kernel for 3-DOF cells"},
  RowShapeTraits{CellType::QUADRILATERAL, 4, 4, 2, 0, "row-streamed quad kernel for 4-DOF cells"},
  RowShapeTraits{CellType::TETRAHEDRON, 4, 4, 3, 4, "row-streamed tet kernel for 4-DOF cells"},
  RowShapeTraits{CellType::PYRAMID, 5, 5, 4, 4, "row-streamed pyramid kernel for 5-DOF cells"},
  RowShapeTraits{CellType::WEDGE, 6, 5, 4, 2, "row-streamed wedge kernel for 6-DOF cells"},
  RowShapeTraits{CellType::HEXAHEDRON, 8, 6, 4, 0, "row-streamed hex kernel for 8-DOF cells"},
};

/**
 * Get the traits of a cell shape with a row kernel.
 * \tparam shape Cell shape from row_shapes.
 * \return Traits of the shape.
 */
template <CellType shape>
constexpr RowShapeTraits
GetRowShapeTraits()
{
  constexpr auto index = []
  {
    for (std::size_t i = 0; i < row_shapes.size(); ++i)
      if (row_shapes[i].type == shape)
        return i;
    return row_shapes.size();
  }();
  static_assert(index < row_shapes.size(), "The cell shape has no row kernel");
  return row_shapes[index];
}

/// Cell shape that DispatchRowShape and DispatchPackedRow pass as a compile-time constant.
template <CellType shape>
using RowShape = std::integral_constant<CellType, shape>;

/**
 * Call select with the cell shape as a compile-time constant.
 *
 * \tparam shape_index First entry of row_shapes to compare with the shape.
 * \param type Cell shape.
 * \param select Callable object that takes the shape as a RowShape.
 * \return Result of select.
 * \throw std::logic_error If the shape has no row kernel.
 */
template <std::size_t shape_index = 0, class Select>
auto
DispatchRowShape(CellType type, const Select& select)
{
  constexpr auto shape = row_shapes[shape_index];
  if (type == shape.type)
    return select(RowShape<shape.type>{});
  if constexpr (shape_index + 1 < row_shapes.size())
    return DispatchRowShape<shape_index + 1>(type, select);
  else
    OpenSnLogicalError("Invalid row kernel cell type");
}

/**
 * Dispatch the selected shape and packing mode to the row launch builder.
 *
 * \param shape Cell shape.
 * \param packed True for packed rows (see SweepRows).
 * \param select Callable object that takes the shape as a RowShape and the packing mode as a
 *               std::bool_constant.
 * \return Result of select.
 * \throw std::logic_error If the shape has no row kernel.
 */
template <typename Select>
auto
DispatchPackedRow(CellType shape, bool packed, Select select)
{
  return DispatchRowShape(
    shape,
    [&](auto type)
    { return packed ? select(type, std::true_type{}) : select(type, std::false_type{}); });
}

/**
 * Geometry for one cell and direction.
 * Each active lane owns one group.
 *
 * \tparam shape Cell shape from row_shapes.
 */
template <CellType shape>
struct WaveMatrices
{
  /// Number of DOFs in the cell.
  static constexpr unsigned int ndofs = GetRowShapeTraits<shape>().nodes;
  /// Number of nodes on the largest face.
  static constexpr unsigned int face_nodes = GetRowShapeTraits<shape>().face_nodes;

  /// Streaming matrix with the coupling of the incoming faces.
  double streaming[ndofs][ndofs];
  /// Mass matrix.
  double mass[ndofs][ndofs];
  /// Surface mass matrix of the current incoming face, multiplied by minus the direction cosine.
  double face_weight[face_nodes][face_nodes];
};

/**
 * Assemble and eliminate one row at a time.
 * Only entries strictly above each completed pivot survive. All factors are private to this group
 * and sweep.
 *
 * \tparam shape Cell shape from row_shapes.
 * \tparam ndofs Number of DOFs in the cell.
 * \param matrices Completed streaming and mass matrices of the cell.
 * \param sigma Coefficient of the mass matrix: total cross section plus time absorption.
 * \param psi Right-hand side on entry and angular flux on return.
 */
template <CellType shape, unsigned int ndofs>
__CRB_DEVICE_FUNC__ void
SolveRows(const WaveMatrices<shape>& matrices, double sigma, double (&psi)[ndofs])
{
  double upper[ndofs][ndofs];
  StaticFor<0, ndofs>(
    [&](auto row_index)
    {
      constexpr auto i = decltype(row_index)::value;
      double row[ndofs];
      StaticFor<0, ndofs>(
        [&](auto col_index)
        {
          constexpr auto j = decltype(col_index)::value;
          row[j] = fma(sigma, matrices.mass[i][j], matrices.streaming[i][j]);
        });
      StaticFor<0, i>(
        [&](auto pivot_index)
        {
          constexpr auto p = decltype(pivot_index)::value;
          const double factor = -row[p];
          StaticFor<p + 1, ndofs>(
            [&](auto col_index)
            {
              constexpr auto j = decltype(col_index)::value;
              row[j] = fma(factor, upper[p][j], row[j]);
            });
          psi[i] = fma(factor, psi[p], psi[i]);
        });
      const double inv_diag = 1.0 / row[i];
      psi[i] *= inv_diag;
      StaticFor<i + 1, ndofs>(
        [&](auto col_index)
        {
          constexpr auto j = decltype(col_index)::value;
          upper[i][j] = row[j] * inv_diag;
        });
    });
  StaticFor<0, ndofs - 1>(
    [&](auto reverse_index)
    {
      constexpr auto i = ndofs - 2 - decltype(reverse_index)::value;
      StaticFor<i + 1, ndofs>(
        [&](auto col_index)
        {
          constexpr auto j = decltype(col_index)::value;
          psi[i] = fma(-upper[i][j], psi[j], psi[i]);
        });
    });
}

/**
 * Order access to the geometry table within a tile. When caribou::sync_lanes_needs_sub_group
 * is true, every lane of the sub-group must call this function.
 *
 * \tparam packed_rows See SweepRows.
 * \param index Kernel index of the lane.
 * \param tile_width Lanes in one tile, used only with packed rows.
 */
template <bool packed_rows>
__CRB_DEVICE_FUNC__ void
SyncRowTile(const crb::Index& index, unsigned int tile_width)
{
  if constexpr (packed_rows)
    index.sync_lanes((index.get_local_id<0>() % ROW_WAVE_SIZE) & ~(tile_width - 1), tile_width);
  else
    index.sync_sub_group();
}

/**
 * Get the dynamic shared memory for one row kernel block, in bytes. A block needs one
 * geometry table per tile. Return zero when the kernel uses static storage for unpacked rows.
 *
 * \tparam shape Cell shape from row_shapes.
 * \tparam packed_rows See SweepRows.
 * \param tile_width Lanes in one tile (ROW_WAVE_SIZE without packed rows).
 * \return Bytes of dynamic shared memory for one block of threshold threads.
 */
template <CellType shape, bool packed_rows>
inline std::size_t
GetRowSharedBytes(unsigned int tile_width)
{
#if defined(__NVCC__) || defined(__HIPCC__)
  if constexpr (not packed_rows)
    return 0;
#endif
  return sizeof(WaveMatrices<shape>) * (threshold / tile_width);
}

/**
 * Sweep one cell, direction, and group with the geometry of the tile in shared memory (AAH and
 * CBC). The lanes of a tile have the same cell and direction. They assemble the geometry together
 * and then each lane solves the system of its group. Only the face direction test and the upwind
 * read are different for AAH and CBC.
 *
 * When a barrier spans the sub-group, every lane must reach each barrier. Tiles without
 * a cell use a valid cell for padding so that their lanes take part too.
 *
 * \tparam shape Cell shape from row_shapes.
 * \tparam k Sweep kind.
 * \tparam packed_rows If true, a tile has tile_width lanes and its geometry is in dynamic shared
 *         memory. Lanes with a group past the last group are padding. If false, a tile is one
 *         wave of ROW_WAVE_SIZE lanes with no padding.
 * \tparam time_dependent If true, add the time absorption and the previous angular flux.
 * \param index Kernel index of the lane.
 * \param args Kernel arguments of the angle set.
 * \param cell Cell of the tile.
 * \param direction Direction of the tile.
 * \param cell_edge_data Face flux entries of the cell.
 * \param angle_group_idx Index of the direction and group pair in the angle set.
 * \param group_idx Group index in the groupset. A padding lane has a value past the last group.
 * \param num_moments Number of flux moments.
 * \param tile_width Lanes in one tile, used only with packed rows.
 */
template <CellType shape, SweepKind k, bool packed_rows, bool time_dependent>
__CRB_DEVICE_FUNC__ void
SweepRows(const crb::Index& index,
          const Arguments<k>& args,
          CellView& cell,
          DirectionView& direction,
          const std::uint64_t* cell_edge_data,
          unsigned int angle_group_idx,
          unsigned int group_idx,
          std::uint32_t num_moments,
          unsigned int tile_width)
{
  static_assert(threshold % ROW_WAVE_SIZE == 0);
  constexpr auto ndofs = WaveMatrices<shape>::ndofs;
  constexpr auto face_nodes = WaveMatrices<shape>::face_nodes;
  constexpr bool mixed_face_widths = GetRowShapeTraits<shape>().HasMixedFaces();
  auto& matrices = [&]() -> WaveMatrices<shape>&
  {
#if defined(__NVCC__) || defined(__HIPCC__)
    if constexpr (packed_rows)
    {
      extern __shared__ double shared_rows[];
      void* storage = shared_rows;
      return static_cast<WaveMatrices<shape>*>(storage)[index.get_local_id<0>() / tile_width];
    }
    else
    {
      __shared__ WaveMatrices<shape> wave_matrices[threshold / ROW_WAVE_SIZE];
      return wave_matrices[index.get_local_id<0>() / ROW_WAVE_SIZE];
    }
#else
    void* storage = index.get_shared_mem();
    return static_cast<WaveMatrices<shape>*>(
      storage)[index.get_local_id<0>() / (packed_rows ? tile_width : ROW_WAVE_SIZE)];
#endif
  }();
  if constexpr (not packed_rows)
    tile_width = ROW_WAVE_SIZE;
  const auto lane = index.get_local_id<0>() & (tile_width - 1);
  const bool active_group = not packed_rows or group_idx < args.groupset_size;
  for (unsigned int entry = lane; entry < ndofs * ndofs; entry += tile_width)
  {
    const double* gm = cell.GM_data + 4 * static_cast<std::size_t>(entry);
    matrices.mass[entry / ndofs][entry % ndofs] = gm[3];
    matrices.streaming[entry / ndofs][entry % ndofs] =
      direction.omega[0] * gm[0] + direction.omega[1] * gm[1] + direction.omega[2] * gm[2];
  }
  SyncRowTile<packed_rows>(index, tile_width);

  double psi[ndofs]{};
  double tau = 0.0;
  if (active_group)
  {
    auto source = LoadCellSource<ndofs>(args, cell, direction, group_idx, num_moments);
    if constexpr (time_dependent)
    {
      tau = TimeAbsorption(cell, group_idx, args);
      AddTimeSource(source, cell, angle_group_idx, tau, args);
    }

    _Pragma("unroll") for (unsigned int i = 0; i < ndofs; ++i)
      _Pragma("unroll") for (unsigned int j = 0; j < ndofs; ++j) psi[i] =
        fma(matrices.mass[i][j], source[j], psi[i]);
  }

  // All tiles in a sub-group must reach the same barriers even on different inflow faces.
  constexpr bool all_faces = crb::sync_lanes_needs_sub_group;
  std::uint32_t face_node_offset = 0;
  for (std::uint32_t f = 0; f < cell.num_faces; ++f)
  {
    FaceView face;
    cell.GetFaceView(face, f);
    const auto width = mixed_face_widths ? face.num_face_nodes : face_nodes;
    const auto face_index =
      GetFaceFluxIndex<k>(cell_edge_data, f, mixed_face_widths ? face_node_offset : f * face_nodes);
    if constexpr (mixed_face_widths and k == SweepKind::AAH)
      face_node_offset += width;
    const bool incoming = MatchesFaceDirection<false, k>(face_index);
    if (not all_faces and not incoming)
      continue;
    double mu;
    if constexpr (ndofs > max_register_resident_dofs)
      mu = CosineRoundingSecondProduct(direction, face);
    else
      mu = DirectionCosine(direction, face);
    if (not all_faces or incoming)
      for (auto entry = lane; entry < width * width; entry += tile_width)
      {
        const auto fi = entry / width;
        const auto fj = entry % width;
        const auto i = face.cell_mapping_data[fi];
        const auto j = face.cell_mapping_data[fj];
        const double surface_mass = face.M_surf_data[entry];
        const double weight = -mu * surface_mass;
        matrices.face_weight[fi][fj] = weight;
        matrices.streaming[i][j] =
          AddFaceCouplingToEntry(matrices.streaming[i][j], mu, surface_mass, weight);
      }
    SyncRowTile<packed_rows>(index, tile_width);
    if (active_group and (not all_faces or incoming))
    {
      const auto upwind =
        ReadIncomingFace<face_nodes>(args, face_index, f, width, angle_group_idx, group_idx);
      _Pragma("unroll") for (unsigned int fi = 0; fi < face_nodes; ++fi)
      {
        if constexpr (mixed_face_widths)
          if (fi >= width)
            break;
        const auto i = face.cell_mapping_data[fi];
        double value = ValueAtIndex<ndofs, true>(psi, i);
        _Pragma("unroll") for (unsigned int fj = 0; fj < face_nodes; ++fj)
        {
          if constexpr (mixed_face_widths)
            if (fj >= width)
              break;
          value = fma(upwind[fj], matrices.face_weight[fi][fj], value);
        }
        _Pragma("unroll") for (unsigned int r = 0; r < ndofs; ++r) if (r == i) psi[r] = value;
      }
    }
    // Wait for all lanes to finish reading the weights before any lane writes the next face.
    SyncRowTile<packed_rows>(index, tile_width);
  }

  if (not active_group)
    return;
  double sigma_t = cell.total_xs[args.groupset_start + group_idx];
  if constexpr (time_dependent)
    sigma_t += tau;
  SolveRows(matrices, sigma_t, psi);
  WritePsiToFludsAndOutflow<ndofs, k, true>(
    psi, cell, direction, cell_edge_data, angle_group_idx, group_idx, args);
  ComputePhi<ndofs, k>(psi, cell, direction, group_idx, num_moments, args);
  if (args.saved_psi != nullptr)
    SaveAngularFlux<ndofs, k, time_dependent>(psi, cell, angle_group_idx, args);
}

} // namespace opensn::gpu_kernel
