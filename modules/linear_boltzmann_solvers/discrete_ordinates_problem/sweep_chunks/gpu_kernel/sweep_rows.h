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

namespace opensn::gpu_kernel
{

struct RowShapeTraits
{
  CellType type;
  unsigned int nodes;
  unsigned int faces;
  unsigned int face_nodes;
  unsigned int triangle_faces;
  const char* name;

  constexpr bool HasMixedFaces() const { return triangle_faces != 0 and triangle_faces < faces; }
};

inline constexpr std::array row_shapes{
  RowShapeTraits{CellType::TRIANGLE, 3, 3, 2, 0, "row-streamed triangle kernel for 3-DOF cells"},
  RowShapeTraits{CellType::QUADRILATERAL, 4, 4, 2, 0, "row-streamed quad kernel for 4-DOF cells"},
  RowShapeTraits{CellType::TETRAHEDRON, 4, 4, 3, 4, "row-streamed tet kernel for 4-DOF cells"},
  RowShapeTraits{CellType::PYRAMID, 5, 5, 4, 4, "row-streamed pyramid kernel for 5-DOF cells"},
  RowShapeTraits{CellType::WEDGE, 6, 5, 4, 2, "row-streamed wedge kernel for 6-DOF cells"},
  RowShapeTraits{CellType::HEXAHEDRON, 8, 6, 4, 0, "row-streamed hex kernel for 8-DOF cells"},
};

/// Recover traits for the existing device kernel template arguments.
template <unsigned int ndofs, bool quad>
constexpr RowShapeTraits
GetRowKernelTraits()
{
  constexpr auto index = []
  {
    for (std::size_t i = 0; i < row_shapes.size(); ++i)
      if (row_shapes[i].nodes == ndofs and (row_shapes[i].type == CellType::QUADRILATERAL) == quad)
        return i;
    return row_shapes.size();
  }();
  static_assert(index < row_shapes.size(), "Invalid row kernel template arguments");
  return row_shapes[index];
}

template <std::size_t shape_index = 0, class Select>
auto
DispatchRowShape(CellType type, const Select& select)
{
  constexpr auto shape = row_shapes[shape_index];
  if (type == shape.type)
    return select.template operator()<shape.nodes, shape.type == CellType::QUADRILATERAL>();
  if constexpr (shape_index + 1 < row_shapes.size())
    return DispatchRowShape<shape_index + 1>(type, select);
  else
    OpenSnLogicalError("Invalid row kernel cell type");
}

/// Dispatch the selected shape and packing mode to the row launch builder.
template <typename Select>
auto
DispatchPackedRow(CellType shape, bool packed, Select select)
{
  return DispatchRowShape(shape,
                          [&]<std::uint32_t n, bool quad>()
                          {
                            return packed ? select.template operator()<n, true, quad>()
                                          : select.template operator()<n, false, quad>();
                          });
}

/**
 * Lanes per row tile. The sweep chunk selects row kernels only when
 * caribou::supports_sub_group_size accepts this width.
 */
inline constexpr unsigned int ROW_WAVE_SIZE = crb::wave_size;

/**
 * Geometry for one cell and direction.
 * Each active lane owns one group.
 */
template <unsigned int ndofs, bool quad = false>
struct WaveMatrices
{
  static constexpr unsigned int face_nodes = GetRowKernelTraits<ndofs, quad>().face_nodes;

  double streaming[ndofs][ndofs];
  double mass[ndofs][ndofs];
  double face_weight[face_nodes][face_nodes];
};

/**
 * Assemble and eliminate one row at a time.
 * Only entries strictly above each completed pivot survive. All factors are private to this group
 * and sweep.
 */
template <unsigned int ndofs, bool quad>
__CRB_DEVICE_FUNC__ void
SolveRows(const WaveMatrices<ndofs, quad>& matrices, double sigma, double (&psi)[ndofs])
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
 * \tparam ndofs Cell DOF count from row_shapes (3, 4, 5, 6 or 8).
 * \tparam packed_rows See SweepRows.
 * \tparam quad For four DOFs, true for quadrilaterals and false for tetrahedra. False otherwise.
 * \param tile_width Lanes in one tile (ROW_WAVE_SIZE without packed rows).
 * \return Bytes of dynamic shared memory for one block of threshold threads.
 */
template <unsigned int ndofs, bool packed_rows, bool quad>
inline std::size_t
GetRowSharedBytes(unsigned int tile_width)
{
#if defined(__NVCC__) || defined(__HIPCC__)
  if constexpr (not packed_rows)
    return 0;
#endif
  return sizeof(WaveMatrices<ndofs, quad>) * (threshold / tile_width);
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
 * \tparam ndofs Cell DOF count of a supported row shape.
 * \tparam k Sweep kind.
 * \tparam packed_rows If true, a tile has tile_width lanes and its geometry is in dynamic shared
 *         memory. Lanes with a group past the last group are padding. If false, a tile is one
 *         wave of ROW_WAVE_SIZE lanes with no padding.
 * \tparam quad If true, the cell is a quadrilateral.
 */
template <unsigned int ndofs, SweepKind k, bool packed_rows, bool quad, bool time_dependent>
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
  constexpr auto face_nodes = WaveMatrices<ndofs, quad>::face_nodes;
  constexpr bool mixed_face_widths = GetRowKernelTraits<ndofs, quad>().HasMixedFaces();
  auto& matrices = [&]() -> WaveMatrices<ndofs, quad>&
  {
#if defined(__NVCC__) || defined(__HIPCC__)
    if constexpr (packed_rows)
    {
      extern __shared__ double shared_rows[];
      void* storage = shared_rows;
      return static_cast<WaveMatrices<ndofs, quad>*>(storage)[index.get_local_id<0>() / tile_width];
    }
    else
    {
      __shared__ WaveMatrices<ndofs, quad> wave_matrices[threshold / ROW_WAVE_SIZE];
      return wave_matrices[index.get_local_id<0>() / ROW_WAVE_SIZE];
    }
#else
    void* storage = index.get_shared_mem();
    return static_cast<WaveMatrices<ndofs, quad>*>(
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
