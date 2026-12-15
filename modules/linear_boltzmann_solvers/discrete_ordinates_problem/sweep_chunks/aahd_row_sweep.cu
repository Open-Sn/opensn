// SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep_chunks/gpu_kernel/aahd_row_launch.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep_chunks/gpu_kernel/fused_main.h"
#include <cstdint>

namespace opensn::gpu_kernel
{

namespace
{

template <bool time_dependent, std::uint32_t ndofs, bool packed_rows, bool quad>
void
LaunchRowLevel(crb::Stream& stream,
               const Arguments<SweepKind::AAH>& args,
               const std::uint32_t* cells_to_sweep,
               unsigned int num_cells,
               unsigned int grid_blocks,
               unsigned int tile_width)
{
  crb::KernelLauncher<RowSweepKernel<ndofs, packed_rows, quad, time_dependent>, ROW_WAVE_SIZE>(
    crb::Dim3(grid_blocks),
    crb::Dim3(threshold),
    GetRowSharedBytes<ndofs, packed_rows, quad>(tile_width),
    stream)
    .launch_checked(args, cells_to_sweep, num_cells, tile_width);
}

template <bool time_dependent, std::uint32_t ndofs, bool packed_rows, bool quad>
void
LaunchFusedRowLevel(crb::Stream& stream,
                    const Arguments<SweepKind::AAH>& shared_args,
                    const AAHD_BatchSlot* batch_slots,
                    unsigned int grid_blocks,
                    unsigned int num_slots,
                    unsigned int tile_width)
{
  crb::KernelLauncher<AAHDFusedRowSweepKernel<ndofs, packed_rows, quad, time_dependent>,
                      ROW_WAVE_SIZE>(crb::Dim3(grid_blocks, 1, num_slots),
                                     crb::Dim3(threshold),
                                     GetRowSharedBytes<ndofs, packed_rows, quad>(tile_width),
                                     stream)
    .launch_checked(shared_args, batch_slots, tile_width);
}

template <bool time_dependent, std::uint32_t ndofs, bool packed_rows, bool quad = false>
AAHD_RowLaunches
RowLaunches()
{
  return {&LaunchRowLevel<time_dependent, ndofs, packed_rows, quad>,
          &LaunchFusedRowLevel<time_dependent, ndofs, packed_rows, quad>};
}

} // namespace

AAHD_RowLaunches
AAHDRowSweepLaunches(CellType shape, bool packed_rows, bool time_dependent)
{
  return DispatchPackedRow(shape,
                           packed_rows,
                           [time_dependent]<std::uint32_t dofs, bool packed, bool is_quad>()
                           {
                             return time_dependent ? RowLaunches<true, dofs, packed, is_quad>()
                                                   : RowLaunches<false, dofs, packed, is_quad>();
                           });
}

} // namespace opensn::gpu_kernel
