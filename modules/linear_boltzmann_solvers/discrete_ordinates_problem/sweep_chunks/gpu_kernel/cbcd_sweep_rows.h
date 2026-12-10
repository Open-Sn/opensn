// SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#pragma once

#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep_chunks/gpu_kernel/round_up.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep_chunks/gpu_kernel/row_tile.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep_chunks/gpu_kernel/solver.h"

#include <array>
#include <cstddef>

namespace opensn::gpu_kernel
{

inline constexpr unsigned int TET_NODES = 4;
inline constexpr unsigned int TET_FACE_NODES = 3;
inline constexpr unsigned int QUAD_FACE_NODES = 2;
inline constexpr unsigned int HEX_NODES = 8;
inline constexpr unsigned int HEX_FACE_NODES = 4;
/**
 * Lanes that run one row tile in lock step. This is one wavefront of an AMD gfx9 GPU (64), one
 * NVIDIA warp (32), or one SYCL sub-group of 32 work-items.
 * The sweep chunk selects the row kernels only if caribou::supports_sub_group_size accepts this
 * value. Thus gfx10 and later AMD GPUs (wave32 in HIP) and SYCL devices without sub-groups of 32
 * work-items use the fixed-DOF kernels. The SYCL row kernels require this sub-group size. See
 * "warpSize" in
 * https://rocm.docs.amd.com/projects/HIP/en/latest/how-to/hip_cpp_language_extensions.html, table
 * 33 (warp size) in
 * https://docs.nvidia.com/cuda/cuda-programming-guide/05-appendices/compute-capabilities.html and
 * "reqd_sub_group_size" in
 * https://registry.khronos.org/SYCL/specs/sycl-2020/html/sycl-2020.html#table.kernel.attributes
 */
#ifdef __HIPCC__
inline constexpr unsigned int ROW_WAVE_SIZE = 64;
#else
inline constexpr unsigned int ROW_WAVE_SIZE = 32;
#endif

/// Geometry for one cell and direction. Each active lane owns one group.
template <unsigned int ndofs, bool quad = false>
struct WaveMatrices
{
  static_assert(ndofs == TET_NODES or (not quad and ndofs == HEX_NODES));
  static constexpr unsigned int face_nodes =
    quad ? QUAD_FACE_NODES : (ndofs == TET_NODES ? TET_FACE_NODES : HEX_FACE_NODES);

  double streaming[ndofs][ndofs];
  double mass[ndofs][ndofs];
  double face_weight[face_nodes][face_nodes];
};

/// Assemble and eliminate one row at a time. Only entries strictly above each
/// completed pivot survive. All factors are private to this group and sweep.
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
 * Order access to the geometry table between lanes in the same tile. On SYCL, every lane of the
 * sub-group must call it (caribou::sync_lanes_needs_sub_group).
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

/// Get the first edge-data word of face f of a row cell. Each face has face_nodes nodes.
template <SweepKind k, unsigned int face_nodes>
__CRB_DEVICE_FUNC__ std::uint64_t
GetRowFaceWord(const std::uint64_t* cell_edge_data, std::uint32_t f)
{
  if constexpr (k == SweepKind::AAH)
    return cell_edge_data[static_cast<std::size_t>(f * face_nodes)];
  else
    return cell_edge_data[f];
}

/// Get whether a row face is incoming, from the first edge-data word of the face.
template <SweepKind k>
__CRB_DEVICE_FUNC__ bool
IsRowFaceIncoming(std::uint64_t face_word)
{
  if constexpr (k == SweepKind::AAH)
  {
    const AAHD_NodeIndex idx(face_word);
    return not idx.IsUndefined() and not idx.IsOutgoing();
  }
  else
    return cbcd_rows::MatchesDirection<false>(face_word);
}

/// Get the upwind flux of each node of incoming face f of a row cell, in face-node order.
template <unsigned int face_nodes, SweepKind k>
__CRB_DEVICE_FUNC__ std::array<double, face_nodes>
ReadRowFace(const Arguments<k>& args,
            const CellView& cell,
            const std::uint64_t* cell_edge_data,
            std::uint32_t f,
            std::uint64_t face_word,
            unsigned int angle_group_idx,
            unsigned int group_idx)
{
  if constexpr (k == SweepKind::AAH)
    return ReadAAHFace<face_nodes>(args,
                                   cell_edge_data + static_cast<std::size_t>(f * face_nodes),
                                   face_nodes,
                                   angle_group_idx,
                                   group_idx);
  else
  {
    const auto resolved = cbcd_rows::Resolve<false>(face_word,
                                                    args.flud_data,
                                                    face_nodes,
                                                    angle_group_idx,
                                                    group_idx,
                                                    args.GetChainAddresses(),
                                                    args.boundary,
                                                    args.is_surface_source_active);
    return ReadPackedCBCFace<face_nodes>(
      resolved, cell_edge_data + cell.num_faces, f * face_nodes, face_nodes);
  }
}

/**
 * Get the dynamic shared memory of a row kernel launch, in bytes. CUDA and HIP keep the geometry of
 * a kernel without packed rows in static shared memory. SYCL keeps the geometry of every row kernel
 * in dynamic local memory.
 *
 * \tparam ndofs Cell DOF count: 4 or 8.
 * \tparam packed_rows See SweepRows.
 * \tparam quad True for quadrilateral cells.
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
 * On SYCL, every lane of a sub-group must call this function, also the lanes of a tile without a
 * cell. Such a tile sweeps a valid cell as padding lanes. All lanes then reach the same sub-group
 * barriers.
 *
 * \tparam ndofs Cell DOF count: 4 (tetrahedron or quadrilateral) or 8 (hexahedron).
 * \tparam k Sweep kind.
 * \tparam packed_rows If true, a tile has tile_width lanes and its geometry is in dynamic shared
 *         memory. Lanes with a group past the last group are padding. If false, a tile is one
 *         wave of ROW_WAVE_SIZE lanes with no padding.
 * \tparam quad If true, the cell is a quadrilateral.
 */
template <unsigned int ndofs, SweepKind k, bool packed_rows, bool quad>
__CRB_DEVICE_FUNC__ void
SweepRows(const crb::Index& index,
          const Arguments<k>& args,
          CellView& cell,
          DirectionView& direction,
          const std::uint64_t* cell_edge_data,
          unsigned int angle_group_idx,
          unsigned int group_idx,
          std::uint32_t num_moments,
          double* saved_psi,
          unsigned int tile_width)
{
  static_assert(threshold % ROW_WAVE_SIZE == 0);
  constexpr auto face_nodes = WaveMatrices<ndofs, quad>::face_nodes;
  // Each tile has its own shared table. Padded lanes also supply geometry.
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
    // SYCL has no static local memory in a device function (see GetRowSharedBytes).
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
  if (active_group)
  {
    const auto source = LoadCellSource<ndofs>(args, cell, direction, group_idx, num_moments);

    _Pragma("unroll") for (unsigned int i = 0; i < ndofs; ++i)
      _Pragma("unroll") for (unsigned int j = 0; j < ndofs; ++j) psi[i] =
        fma(matrices.mass[i][j], source[j], psi[i]);
  }

  // On SYCL, the tiles of a sub-group can have different incoming faces. All lanes then visit every
  // face, because a sub-group barrier needs all lanes. Each row cell has the same number of faces.
  constexpr bool all_faces = crb::sync_lanes_needs_sub_group;
  for (std::uint32_t f = 0; f < cell.num_faces; ++f)
  {
    FaceView face;
    cell.GetFaceView(face, f);
    // Read the face word one time. The upwind read after the tile barrier uses it again. A second
    // load there made the packed 8-node CBC row kernel spill on sm_120.
    const auto face_word = GetRowFaceWord<k, face_nodes>(cell_edge_data, f);
    const bool incoming = IsRowFaceIncoming<k>(face_word);
    if (not all_faces and not incoming)
      continue;
    // Match the direction cosine used by the existing fixed kernel for each shape.
    double mu;
    if constexpr (ndofs == HEX_NODES)
      mu = CosineRoundingSecondProduct(direction, face);
    else
      mu = DirectionCosine(direction, face);
    if (not all_faces or incoming)
      for (auto entry = lane; entry < face_nodes * face_nodes; entry += tile_width)
      {
        const auto fi = entry / face_nodes;
        const auto fj = entry % face_nodes;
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
      const auto upwind = ReadRowFace<face_nodes>(
        args, cell, cell_edge_data, f, face_word, angle_group_idx, group_idx);
      _Pragma("unroll") for (unsigned int fi = 0; fi < face_nodes; ++fi)
      {
        const auto i = face.cell_mapping_data[fi];
        double value = ValueAtIndex<ndofs, true>(psi, i);
        _Pragma("unroll") for (unsigned int fj = 0; fj < face_nodes; ++fj) value =
          fma(upwind[fj], matrices.face_weight[fi][fj], value);
        _Pragma("unroll") for (unsigned int r = 0; r < ndofs; ++r) if (r == i) psi[r] = value;
      }
    }
    // Wait for all lanes to finish reading the weights before any lane writes the next face.
    SyncRowTile<packed_rows>(index, tile_width);
  }

  if (not active_group)
    return;
  SolveRows(matrices, cell.total_xs[args.groupset_start + group_idx], psi);
  WritePsiToFludsAndOutflow<ndofs, k, true>(
    psi, cell, direction, cell_edge_data, angle_group_idx, group_idx, args);
  ComputePhi<ndofs, k>(psi, cell, direction, group_idx, num_moments, args);
  if (saved_psi != nullptr)
    SaveAngularFlux<ndofs>(psi, saved_psi, cell, angle_group_idx, args.flud_data.stride_size);
}

} // namespace opensn::gpu_kernel
