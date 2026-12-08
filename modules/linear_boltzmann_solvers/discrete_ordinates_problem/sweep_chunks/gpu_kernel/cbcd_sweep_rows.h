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

} // namespace opensn::gpu_kernel
