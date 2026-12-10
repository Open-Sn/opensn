// SPDX-FileCopyrightText: 2025 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#pragma once

#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep_chunks/gpu_kernel/arguments.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep_chunks/gpu_kernel/buffer.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep_chunks/gpu_kernel/round_up.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep_chunks/gpu_kernel/solver.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep_chunks/gpu_kernel/cbcd_sweep_rows.h"
#include "modules/linear_boltzmann_solvers/lbs_problem/lbs_problem.h"
#include "caribou/main.hpp"
#include <utility>
#include <type_traits>

namespace crb = caribou;

namespace opensn::gpu_kernel
{

template <std::uint32_t... I, class F>
__CRB_DEVICE_FUNC__ void
ForDOFs1ToN(std::integer_sequence<std::uint32_t, I...> sequence, F& f)
{
  static_cast<void>(sequence);
  (f(std::integral_constant<std::uint32_t, I + 1>{}), ...);
}

/**
 * Call a function with the cell DOF count as a compile-time constant.
 * With `fixed_ndofs > 0` only that count is compiled. This keeps register and stack use at what
 * that cell type needs. The caller guarantees that every cell has that count. With
 * `fixed_ndofs == 0` every count up to max_ndofs is compiled and selected at run time.
 *
 * \tparam fixed_ndofs Single compiled cell DOF count, or 0 to compile all counts.
 * \tparam max_ndofs Largest compiled DOF count when the cell count can vary.
 * \tparam F Type of the function.
 * \param num_nodes Number of nodes (DOFs) of the cell.
 * \param f Function called with a `std::integral_constant` of the DOF count.
 */
template <std::uint32_t fixed_ndofs, std::uint32_t max_ndofs = LBSProblem::max_dofs_gpu, class F>
__CRB_DEVICE_FUNC__ void
DispatchCellDOFs(std::uint32_t num_nodes, F& f)
{
  if constexpr (fixed_ndofs > 0)
  {
    if (num_nodes == fixed_ndofs)
      f(std::integral_constant<std::uint32_t, fixed_ndofs>{});
  }
  else
  {
    bool done = false;
    auto dispatch = [&](auto dof_c)
    {
      if (!done && num_nodes == decltype(dof_c)::value)
      {
        f(dof_c);
        done = true;
      }
    };
    ForDOFs1ToN(std::make_integer_sequence<std::uint32_t, max_ndofs>{}, dispatch);
  }
}

/// Sweep one cell with the sweep body of its DOF count.
template <SweepKind k, std::uint32_t max_ndofs = LBSProblem::max_dofs_gpu, class... Args>
__CRB_DEVICE_FUNC__ void
SweepDispatch(std::uint32_t n, Args&... args)
{
  auto sweep = [&](auto dof_c) { gpu_kernel::Sweep<decltype(dof_c)::value, k>(args...); };
  DispatchCellDOFs<0, max_ndofs>(n, sweep);
}

/// Every launch uses at most threshold threads per block. The bound gives HIP Clang the register
/// budget of that block size; without it, HIP Clang assumes 1024 threads per block.
template <SweepKind k>
__CRB_GLOBAL_FUNC__ void
CRB_LAUNCH_BOUNDS(threshold) SweepKernel(crb::Index index,
                                         Arguments<k> args,
                                         const std::uint32_t* cells_to_sweep,
                                         unsigned int num_cells,
                                         double* saved_psi)
{
  unsigned int cell_idx = index.get_global_id<1>();
  unsigned int angle_group_idx = index.get_global_id<0>();
  if (cell_idx >= num_cells || angle_group_idx >= args.flud_data.stride_size)
    return;
  unsigned int angle_idx = angle_group_idx / args.groupset_size;
  unsigned int group_idx = angle_group_idx - angle_idx * args.groupset_size;
  const std::uint32_t cell_local_idx = cells_to_sweep[cell_idx];
  CellView cell;
  MeshView(args.mesh_data).GetCellView(cell, cell_local_idx);
  if (cell.num_nodes == 0)
    return;
  auto [cell_edge_data, _] = GetCellDataIndex(args.flud_index, cell_local_idx);
  std::uint32_t num_moments;
  std::uint32_t direction_num = args.directions[angle_idx];
  DirectionView direction;
  {
    QuadratureView quadrature(args.quad_data);
    num_moments = quadrature.num_moments;
    quadrature.GetDirectionView(direction, direction_num);
  }
  opensn::gpu_kernel::SweepDispatch<k>(cell.num_nodes,
                                       args,
                                       cell,
                                       direction,
                                       cell_edge_data,
                                       angle_group_idx,
                                       group_idx,
                                       num_moments,
                                       saved_psi);
}

/**
 * Sweep the row-tile lane of one thread in one AAH level (see GetRowTileLane and SweepRows).
 * The fused and the non-fused AAH row kernels use this function.
 *
 * \tparam ndofs Cell DOF count of every local cell: 4 or 8.
 * \tparam packed_rows See SweepRows. If false, tile_width must be ROW_WAVE_SIZE.
 * \tparam quad If true, the cells are quadrilaterals.
 * \param index Execution index of the thread.
 * \param args Arguments of the angle set.
 * \param cells_to_sweep Local cell indices of the level.
 * \param num_cells Number of cells in the level.
 * \param saved_psi Saved angular flux of the angle set, or nullptr.
 * \param block Block index along x.
 * \param thread Thread index in the block.
 * \param tile_width Lanes in one tile.
 */
template <std::uint32_t ndofs, bool packed_rows, bool quad>
__CRB_DEVICE_FUNC__ void
SweepAAHRowLane(const crb::Index& index,
                const Arguments<SweepKind::AAH>& args,
                const std::uint32_t* cells_to_sweep,
                unsigned int num_cells,
                double* saved_psi,
                unsigned int block,
                unsigned int thread,
                unsigned int tile_width)
{
  auto lane = GetRowTileLane(block, thread, tile_width, args.groupset_size, args.angleset_size);
  // All lanes of a tile have the same cell, so they leave together.
  if (lane.cell >= num_cells)
  {
    // Every lane of a SYCL sub-group must reach the tile barriers of SweepRows. A packed tile past
    // the last cell sweeps the last cell as padding lanes. A sub-group without packed rows is one
    // tile, and a level without cells has no lanes with work: these lanes leave together.
    if (not crb::sync_lanes_needs_sub_group or not packed_rows or num_cells == 0)
      return;
    lane.cell = num_cells - 1;
    lane.group = args.groupset_size;
  }
  const std::uint32_t cell_local_idx = cells_to_sweep[lane.cell];
  CellView cell;
  MeshView(args.mesh_data).GetCellView(cell, cell_local_idx);
  if (cell.num_nodes != ndofs)
    return;
  auto [cell_edge_data, _] = GetCellDataIndex(args.flud_index, cell_local_idx);
  std::uint32_t num_moments;
  DirectionView direction;
  {
    QuadratureView quadrature(args.quad_data);
    num_moments = quadrature.num_moments;
    quadrature.GetDirectionView(direction, args.directions[lane.angle]);
  }
  SweepRows<ndofs, SweepKind::AAH, packed_rows, quad>(index,
                                                      args,
                                                      cell,
                                                      direction,
                                                      cell_edge_data,
                                                      lane.angle * args.groupset_size + lane.group,
                                                      lane.group,
                                                      num_moments,
                                                      saved_psi,
                                                      tile_width);
}

/**
 * Sweep one level of one AAH angle set with the row kernel. x enumerates row tiles (see
 * GetRowTileLane). Every block has threshold threads.
 */
template <std::uint32_t ndofs, bool packed_rows, bool quad>
__CRB_GLOBAL_FUNC__ void
CRB_LAUNCH_BOUNDS(threshold) RowSweepKernel(crb::Index index,
                                            Arguments<SweepKind::AAH> args,
                                            const std::uint32_t* cells_to_sweep,
                                            unsigned int num_cells,
                                            double* saved_psi,
                                            unsigned int tile_width)
{
  CRB_INLINE_CALL
  SweepAAHRowLane<ndofs, packed_rows, quad>(index,
                                            args,
                                            cells_to_sweep,
                                            num_cells,
                                            saved_psi,
                                            index.get_group<0>(),
                                            index.get_local_id<0>(),
                                            tile_width);
}

} // namespace opensn::gpu_kernel
