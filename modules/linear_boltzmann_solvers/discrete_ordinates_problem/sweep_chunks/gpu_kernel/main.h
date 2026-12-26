// SPDX-FileCopyrightText: 2025 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#pragma once

#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep_chunks/gpu_kernel/arguments.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep_chunks/gpu_kernel/buffer.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep_chunks/gpu_kernel/round_up.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep_chunks/gpu_kernel/solver.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep_chunks/gpu_kernel/sweep_rows.h"
#include "modules/linear_boltzmann_solvers/lbs_problem/lbs_problem.h"
#include "caribou/main.hpp"
#include <utility>
#include <type_traits>

namespace crb = caribou;

namespace opensn::gpu_kernel
{

/// Cell DOF count that DispatchFixedDOFs passes as a compile-time constant.
template <std::uint32_t ndofs>
using DOFCount = std::integral_constant<std::uint32_t, ndofs>;

/**
 * Select a compiled fixed-count specialization or return an empty result.
 * The counts are those of the standard linear cells: slab (2), triangle (3), quadrilateral and
 * tetrahedron (4), pyramid (5), wedge (6), and hexahedron (8). Cells with any other count use the
 * kernels for a range of counts.
 *
 * \param ndofs Cell DOF count.
 * \param select Callable object that takes the count as a DOFCount.
 * \return Result of select, or a value-initialized result if the count has no specialization.
 */
template <typename Select>
auto
DispatchFixedDOFs(std::uint32_t ndofs, Select select) -> decltype(select(DOFCount<2>{}))
{
  switch (ndofs)
  {
    case 2:
      return select(DOFCount<2>{});
    case 3:
      return select(DOFCount<3>{});
    case 4:
      return select(DOFCount<4>{});
    case 5:
      return select(DOFCount<5>{});
    case 6:
      return select(DOFCount<6>{});
    case 8:
      return select(DOFCount<8>{});
    default:
      return {};
  }
}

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
    auto Dispatch = [&](auto dof_c)
    {
      if (not done and num_nodes == decltype(dof_c)::value)
      {
        f(dof_c);
        done = true;
      }
    };
    ForDOFs1ToN(std::make_integer_sequence<std::uint32_t, max_ndofs>{}, Dispatch);
  }
}

/**
 * Sweep one cell with the sweep body of its DOF count.
 *
 * \tparam k Sweep kind.
 * \tparam max_ndofs Largest compiled DOF count when the cell count can vary.
 * \tparam time_dependent Whether to solve a theta stage of a time step.
 * \tparam fixed_ndofs Single compiled cell DOF count, or 0 to compile all counts.
 * \param n Cell DOF count.
 * \param args Arguments of Sweep.
 */
template <SweepKind k,
          std::uint32_t max_ndofs = LBSProblem::max_dofs_gpu,
          bool time_dependent = false,
          std::uint32_t fixed_ndofs = 0,
          class... Args>
__CRB_DEVICE_FUNC__ void
SweepDispatch(std::uint32_t n, Args&... args)
{
  auto SweepCell = [&](auto dof_c)
  {
    if constexpr (fixed_ndofs > 0)
    {
      CRB_INLINE_CALL
      gpu_kernel::Sweep<decltype(dof_c)::value, k, time_dependent, true>(args...);
    }
    else
      gpu_kernel::Sweep<decltype(dof_c)::value, k, time_dependent>(args...);
  };
  DispatchCellDOFs<fixed_ndofs, max_ndofs>(n, SweepCell);
}

/**
 * Sweep a list of cells for one angle set, with one thread per cell and angle-group.
 * x is the angle-group and y is the cell. Every launch uses at most threshold threads per block.
 *
 * \tparam k Sweep kind.
 * \tparam time_dependent Whether to solve a theta stage of a time step.
 * \tparam fixed_ndofs Single compiled cell DOF count, or 0 for all counts (see DispatchCellDOFs).
 * \param index Execution index of the thread.
 * \param args Arguments of the angle set.
 * \param cells_to_sweep Local cell indices.
 * \param num_cells Number of cells to sweep.
 */
template <SweepKind k, bool time_dependent = false, std::uint32_t fixed_ndofs = 0>
__CRB_GLOBAL_FUNC__ void
CRB_LAUNCH_BOUNDS(threshold) SweepKernel(crb::Index index,
                                         Arguments<k> args,
                                         const std::uint32_t* cells_to_sweep,
                                         unsigned int num_cells)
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
  opensn::gpu_kernel::SweepDispatch<k, LBSProblem::max_dofs_gpu, time_dependent, fixed_ndofs>(
    cell.num_nodes, args, cell, direction, cell_edge_data, angle_group_idx, group_idx, num_moments);
}

/**
 * Sweep the row-tile lane of one thread in one AAH level (see GetRowTileLane and SweepRows).
 * The fused and the non-fused AAH row kernels use this function.
 *
 * \tparam shape Cell shape from row_shapes.
 * \tparam packed_rows See SweepRows. If false, tile_width must be ROW_WAVE_SIZE.
 * \tparam time_dependent Whether to solve a theta stage of a time step.
 * \param index Execution index of the thread.
 * \param args Arguments of the angle set.
 * \param cells_to_sweep Local cell indices of the level.
 * \param num_cells Number of cells in the level.
 * \param block Block index along x.
 * \param thread Thread index in the block.
 * \param tile_width Lanes in one tile.
 */
template <CellType shape, bool packed_rows, bool time_dependent>
__CRB_DEVICE_FUNC__ void
SweepAAHRowLane(const crb::Index& index,
                const Arguments<SweepKind::AAH>& args,
                const std::uint32_t* cells_to_sweep,
                unsigned int num_cells,
                unsigned int block,
                unsigned int thread,
                unsigned int tile_width)
{
  RowTileLane lane =
    GetRowTileLane(block, thread, tile_width, args.groupset_size, args.angleset_size);
  if (not lane.SelectCell(num_cells, args.groupset_size, packed_rows and num_cells != 0))
    return;
  const std::uint32_t cell_local_idx = cells_to_sweep[lane.cell];
  CellView cell;
  MeshView(args.mesh_data).GetCellView(cell, cell_local_idx);
  constexpr auto ndofs = GetRowShapeTraits<shape>().nodes;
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
  SweepRows<shape, SweepKind::AAH, packed_rows, time_dependent>(index,
                                                                args,
                                                                cell,
                                                                direction,
                                                                cell_edge_data,
                                                                lane.angle * args.groupset_size +
                                                                  lane.group,
                                                                lane.group,
                                                                num_moments,
                                                                tile_width);
}

/**
 * Sweep one level of one AAH angle set with the row kernel. x enumerates row tiles (see
 * GetRowTileLane). Every block has threshold threads.
 *
 * \tparam shape Cell shape from row_shapes.
 * \tparam packed_rows See SweepRows.
 * \tparam time_dependent Whether to solve a theta stage of a time step.
 * \param index Execution index of the thread.
 * \param args Arguments of the angle set.
 * \param cells_to_sweep Local cell indices of the level.
 * \param num_cells Number of cells in the level.
 * \param tile_width Lanes in one tile.
 */
template <CellType shape, bool packed_rows, bool time_dependent>
__CRB_GLOBAL_FUNC__ void
CRB_LAUNCH_BOUNDS(threshold) RowSweepKernel(crb::Index index,
                                            Arguments<SweepKind::AAH> args,
                                            const std::uint32_t* cells_to_sweep,
                                            unsigned int num_cells,
                                            unsigned int tile_width)
{
  CRB_INLINE_CALL
  SweepAAHRowLane<shape, packed_rows, time_dependent>(index,
                                                      args,
                                                      cells_to_sweep,
                                                      num_cells,
                                                      index.get_group<0>(),
                                                      index.get_local_id<0>(),
                                                      tile_width);
}

} // namespace opensn::gpu_kernel
