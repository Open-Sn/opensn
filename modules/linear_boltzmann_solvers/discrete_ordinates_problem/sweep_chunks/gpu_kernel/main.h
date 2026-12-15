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

/**
 * Select a compiled fixed-count specialization or return an empty result.
 * The counts are those of the standard linear cells: slab (2), triangle (3), quadrilateral and
 * tetrahedron (4), pyramid (5), wedge (6), and hexahedron (8). Cells with any other count use the
 * kernels for a range of counts.
 *
 * \param ndofs Cell DOF count.
 * \param select Callable object with a DOF count template parameter.
 * \return Result of select, or a value-initialized result if the count has no specialization.
 */
template <typename Select>
auto
DispatchFixedDOFs(std::uint32_t ndofs, Select select) -> decltype(select.template operator()<2>())
{
  switch (ndofs)
  {
    case 2:
      return select.template operator()<2>();
    case 3:
      return select.template operator()<3>();
    case 4:
      return select.template operator()<4>();
    case 5:
      return select.template operator()<5>();
    case 6:
      return select.template operator()<6>();
    case 8:
      return select.template operator()<8>();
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
          class... Args>
__CRB_DEVICE_FUNC__ void
SweepDispatch(std::uint32_t n, Args&... args)
{
  auto SweepCell = [&](auto dof_c)
  { gpu_kernel::Sweep<decltype(dof_c)::value, k, time_dependent>(args...); };
  DispatchCellDOFs<0, max_ndofs>(n, SweepCell);
}

/// Every launch uses at most threshold threads per block. The bound gives HIP Clang the register
/// budget of that block size; without it, HIP Clang assumes 1024 threads per block.
template <SweepKind k, bool time_dependent = false>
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
  opensn::gpu_kernel::SweepDispatch<k, LBSProblem::max_dofs_gpu, time_dependent>(
    cell.num_nodes, args, cell, direction, cell_edge_data, angle_group_idx, group_idx, num_moments);
}

} // namespace opensn::gpu_kernel
