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
  args.angleset_size = slot.angleset_size;
  args.flud_index = slot.flud_index;
  args.flud_data = slot.flud_data;
  args.psi_angleset_offset = slot.psi_angleset_offset;
  return args;
}

/// Number of consecutive hardware warps per block in the fused linear mapping.
inline constexpr unsigned int aahd_fused_linear_warps = 2;

/// Largest block of the fused fixed-DOF kernel, in threads, for the linear and the 2D mapping.
inline constexpr unsigned int aahd_fused_max_block_threads = aahd_fused_linear_warps * threshold;

/**
 * Sweep the current level of every batch slot, with one thread per cell and angle-group.
 * Each grid-z slice (block index along axis 2) is a different angle set's current level.
 * One launch therefore covers many angle sets instead of one. The per-thread work is the same
 * solver.h Sweep as `SweepKernel` in main.h. Its arguments are assembled from the shared launch
 * data and the thread's batch slot.
 *
 * \tparam fixed_ndofs Single compiled cell DOF count, or 0 for all counts (see DispatchCellDOFs).
 * \tparam time_dependent Whether the sweep solves a step of the theta scheme.
 * \param index Execution index of the thread.
 * \param shared_args Launch data shared by every angle set of the launch.
 * \param batch_slots Batch slots of the launch, one per grid-z slice.
 * \param linear_mapping If true, x enumerates the slot's (cell, angle-group) pairs cell by cell,
 *        so a warp covers consecutive cells' angle-groups with no idle lanes. If false, x is the
 *        angle-group and y is the cell, which spreads a small level over more warps.
 */
template <std::uint32_t fixed_ndofs, bool time_dependent>
__CRB_GLOBAL_FUNC__ void
CRB_LAUNCH_BOUNDS(aahd_fused_max_block_threads)
  AAHDFusedSweepKernel(crb::Index index,
                       Arguments<SweepKind::AAH> shared_args,
                       const AAHD_BatchSlot* batch_slots,
                       bool linear_mapping)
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
  auto sweep = [&](auto dof_c)
  {
    CRB_INLINE_CALL
    Sweep<decltype(dof_c)::value,
          SweepKind::AAH,
          time_dependent,
          fixed_ndofs != 0 or decltype(dof_c)::value <= max_register_resident_dofs>(
      args, cell, direction, cell_edge_data, angle_group_idx, group_idx, num_moments);
  };
  DispatchCellDOFs<fixed_ndofs>(cell.num_nodes, sweep);
}

/**
 * Sweep the current level of every batch slot with the row kernel. Each grid-z slice is one
 * slot, as in AAHDFusedSweepKernel. x enumerates the row tiles of the slot (see GetRowTileLane).
 * Every block has threshold threads.
 *
 * \tparam shape Cell shape from row_shapes.
 * \tparam packed_rows See SweepRows.
 * \tparam time_dependent Whether to solve a theta stage of a time step.
 * \param index Execution index of the thread.
 * \param shared_args Launch data shared by every angle set of the launch.
 * \param batch_slots Batch slots of the launch, one per grid-z slice.
 * \param tile_width Lanes in one tile.
 */
template <CellType shape, bool packed_rows, bool time_dependent>
__CRB_GLOBAL_FUNC__ void
CRB_LAUNCH_BOUNDS(threshold) AAHDFusedRowSweepKernel(crb::Index index,
                                                     Arguments<SweepKind::AAH> shared_args,
                                                     const AAHD_BatchSlot* batch_slots,
                                                     unsigned int tile_width)
{
  const AAHD_BatchSlot& slot = batch_slots[index.get_group<2>()];
  const Arguments<SweepKind::AAH> args = SlotArguments(shared_args, slot);
  CRB_INLINE_CALL
  SweepAAHRowLane<shape, packed_rows, time_dependent>(index,
                                                      args,
                                                      slot.cells_to_sweep,
                                                      slot.num_cells,
                                                      index.get_group<0>(),
                                                      index.get_local_id<0>(),
                                                      tile_width);
}

} // namespace opensn::gpu_kernel
