// SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#pragma once

#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep_chunks/gpu_kernel/aahd_batch_slot.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep_chunks/gpu_kernel/arguments.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep_chunks/gpu_kernel/main.h"
#include "caribou/main.hpp"

namespace crb = caribou;

namespace opensn::gpu_kernel
{

/**
 * Call a function with the cell DOF count as a compile-time constant.
 * With `fixed_ndofs > 0` only that count is compiled. This keeps register and stack use at what
 * that cell type needs. The caller guarantees that every cell has that count. With
 * `fixed_ndofs == 0` every count up to LBSProblem::max_dofs_gpu is compiled and selected at run
 * time.
 *
 * \tparam fixed_ndofs Single compiled cell DOF count, or 0 to compile all counts.
 * \tparam F Type of the function.
 * \param num_nodes Number of nodes (DOFs) of the cell.
 * \param f Function called with a `std::integral_constant` of the DOF count.
 */
template <std::uint32_t fixed_ndofs, class F>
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
    ForDOFs1ToMax(dispatch);
  }
}

/**
 * Assemble a thread's sweep arguments from the shared launch data and its batch slot.
 *
 * \param shared_args Launch data shared by every angle set of the launch.
 * \param slot Batch slot of the thread's angle set.
 * \return Arguments of the thread's angle set.
 */
__CRB_DEVICE_FUNC__ Arguments<SweepKind::AAH>
SlotArguments(const Arguments<SweepKind::AAH>& shared_args, const AAHD_BatchSlot& slot)
{
  Arguments<SweepKind::AAH> args = shared_args;
  args.directions = slot.directions;
  args.boundary_offset = slot.boundary_offset;
  args.boundary_slope_offset = slot.boundary_slope_offset;
  args.angleset_size = slot.angleset_size;
  args.flud_index = slot.flud_index;
  args.flud_data = slot.flud_data;
  args.psi_angleset_offset = slot.psi_angleset_offset;
  return args;
}

/// Reuse each source load and reduce moment updates across up to four ready directions.
/// Neighboring threads work on consecutive groups. The scratch buffer holds [angle][node][group].
inline constexpr unsigned int moment_batch_width = 4;

template <bool to_moments>
__CRB_GLOBAL_FUNC__ void
BatchedMomentKernel(crb::Index index,
                    Arguments<SweepKind::AAH> args,
                    const AAHD_BatchSlot* slots,
                    unsigned int members,
                    std::size_t entries,
                    double* angular)
{
  const auto x = index.get_global_id<0>();
  if (x >= entries)
    return;
  const auto first = index.get_group<1>() * moment_batch_width;
  const auto count = members - first < moment_batch_width ? members - first : moment_batch_width;
  const auto node = x / args.groupset_size;
  const auto group = x % args.groupset_size;
  QuadratureView quad(args.quad_data);
  const auto offset = args.phi_groupset_base +
                      static_cast<std::size_t>(node) * quad.num_moments * args.phi_moment_stride +
                      group;
  double psi[moment_batch_width] = {};
  const double* weights[moment_batch_width] = {};
  _Pragma("unroll") for (unsigned int j = 0; j < moment_batch_width; ++j)
  {
    if (j >= count)
      continue;
    DirectionView dir;
    quad.GetDirectionView(dir, slots[first + j].directions[0]);
    weights[j] = to_moments ? dir.d2m : dir.m2d;
    if constexpr (to_moments)
      psi[j] = angular[(first + j) * entries + x];
  }
  for (std::uint32_t m = 0; m < quad.num_moments; ++m)
  {
    const auto pos = offset + static_cast<std::size_t>(m) * args.phi_moment_stride;
    if constexpr (to_moments)
    {
      double sum = 0.0;
      _Pragma("unroll") for (unsigned int j = 0; j < moment_batch_width; ++j)
      {
        if (j < count)
          sum += weights[j][m] * psi[j];
      }
      crb::atomic_add(args.phi + pos, sum);
    }
    else
    {
      const double source = args.src_moment[pos];
      _Pragma("unroll") for (unsigned int j = 0; j < moment_batch_width; ++j)
      {
        if (j < count)
          psi[j] += weights[j][m] * source;
      }
    }
  }
  if constexpr (not to_moments)
  {
    _Pragma("unroll") for (unsigned int j = 0; j < moment_batch_width; ++j)
    {
      if (j < count)
        angular[(first + j) * entries + x] = psi[j];
    }
  }
}

/**
 * Sweep the current level of every batch slot, with one thread per cell and angle-group.
 * Each grid-z slice (block index along axis 2) is a different angle set's current level.
 * One launch therefore covers many angle sets instead of one. The per-thread work is the same
 * solver.h Sweep as `SweepKernel` in main.h. Its arguments are assembled from the shared launch
 * data and the thread's batch slot.
 *
 * \tparam fixed_ndofs Single compiled cell DOF count, or 0 for all counts (see DispatchCellDOFs).
 * \tparam time_dependent Whether the sweep solves a step of the theta scheme.
 * \tparam batched Each slot has one direction and a separate moment transform.
 * \param angular Directional sources and solutions, or null for inline transforms.
 * \param entries Number of local node-group pairs per direction.
 * \param shared_args Launch data shared by every angle set of the launch.
 * \param batch_slots Batch slots of the launch, one per grid-z slice.
 * \param linear_mapping If true, x enumerates the slot's (cell, angle-group) pairs cell by cell,
 *        so a warp covers consecutive cells' angle-groups with no idle lanes. If false, x is the
 *        angle-group and y is the cell, which spreads a small level over more warps.
 */
template <std::uint32_t fixed_ndofs, bool time_dependent, bool batched = false>
__CRB_GLOBAL_FUNC__ void
AAHDFusedSweepKernel(crb::Index index,
                     Arguments<SweepKind::AAH> shared_args,
                     const AAHD_BatchSlot* batch_slots,
                     bool linear_mapping,
                     double* angular,
                     std::size_t entries)
{
  // Blocks have a z extent of 1, so the grid-z block index is the slot index.
  unsigned int slot_idx = index.get_group<2>();
  unsigned int x_idx = index.get_global_id<0>();
  unsigned int y_idx = index.get_global_id<1>();
  const AAHD_BatchSlot& slot = batch_slots[slot_idx];
  const unsigned int slot_stride = shared_args.groupset_size * slot.angleset_size;
  unsigned int cell_idx = linear_mapping ? x_idx / slot_stride : y_idx;
  unsigned int angle_group_idx = linear_mapping ? x_idx - cell_idx * slot_stride : x_idx;
  if (cell_idx >= slot.num_cells || angle_group_idx >= slot_stride)
    return;

  const Arguments<SweepKind::AAH> args = SlotArguments(shared_args, slot);
  unsigned int angle_idx = angle_group_idx / args.groupset_size;
  unsigned int group_idx = angle_group_idx - angle_idx * args.groupset_size;
  const std::uint32_t cell_local_idx = slot.cells_to_sweep[cell_idx];
  CellView cell;
  MeshView(args.mesh_data).GetCellView(cell, cell_local_idx);
  if (cell.num_nodes == 0)
    return;
  auto [cell_edge_data, _] = GetCellDataIndex(args.flud_index, cell_local_idx);
  std::uint32_t num_moments;
  DirectionView direction;
  {
    QuadratureView quadrature(args.quad_data);
    num_moments = quadrature.num_moments;
    quadrature.GetDirectionView(direction, args.directions[angle_idx]);
  }
  double* workspace = nullptr;
  if constexpr (batched)
  {
    static_assert(not time_dependent);
    workspace = angular + slot_idx * entries +
                (cell.phi_node_moment_offset / num_moments) * args.groupset_size;
  }
  auto sweep = [&](auto dof_c)
  {
    Sweep<decltype(dof_c)::value, SweepKind::AAH, time_dependent>(
      args, cell, direction, cell_edge_data, angle_group_idx, group_idx, num_moments, workspace);
  };
  DispatchCellDOFs<fixed_ndofs>(cell.num_nodes, sweep);
}

} // namespace opensn::gpu_kernel
