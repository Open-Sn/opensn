// SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep_chunks/gpu_kernel/aahd_row_launch.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep_chunks/gpu_kernel/fused_main.h"
#include <cstdint>

namespace opensn::gpu_kernel
{

namespace
{

template <bool time_dependent, CellType shape, bool packed_rows>
void
LaunchRowLevel(crb::Stream& stream,
               const Arguments<SweepKind::AAH>& args,
               const std::uint32_t* cells_to_sweep,
               unsigned int num_cells,
               unsigned int grid_blocks,
               unsigned int tile_width)
{
  crb::KernelLauncher<RowSweepKernel<shape, packed_rows, time_dependent>, ROW_WAVE_SIZE>(
    crb::Dim3(grid_blocks),
    crb::Dim3(threshold),
    GetRowSharedBytes<shape, packed_rows>(tile_width),
    stream)
    .launch_checked(args, cells_to_sweep, num_cells, tile_width);
}

template <bool time_dependent, CellType shape, bool packed_rows>
void
LaunchFusedRowLevel(crb::Stream& stream,
                    const Arguments<SweepKind::AAH>& shared_args,
                    const AAHD_BatchSlot* batch_slots,
                    unsigned int grid_blocks,
                    unsigned int num_slots,
                    unsigned int tile_width)
{
  crb::KernelLauncher<AAHDFusedRowSweepKernel<shape, packed_rows, time_dependent>, ROW_WAVE_SIZE>(
    crb::Dim3(grid_blocks, 1, num_slots),
    crb::Dim3(threshold),
    GetRowSharedBytes<shape, packed_rows>(tile_width),
    stream)
    .launch_checked(shared_args, batch_slots, tile_width);
}

template <bool time_dependent, CellType shape, bool packed_rows>
AAHD_RowLaunches
RowLaunches()
{
  return {&LaunchRowLevel<time_dependent, shape, packed_rows>,
          &LaunchFusedRowLevel<time_dependent, shape, packed_rows>};
}

} // namespace

AAHD_RowLaunches
AAHDRowSweepLaunches(CellType shape, bool packed_rows, bool time_dependent)
{
  return DispatchPackedRow(shape,
                           packed_rows,
                           [time_dependent]<CellType type, bool packed>()
                           {
                             return time_dependent ? RowLaunches<true, type, packed>()
                                                   : RowLaunches<false, type, packed>();
                           });
}

unsigned int
AAHDRowResidentBlocks([[maybe_unused]] CellType shape,
                      [[maybe_unused]] unsigned int tile_width,
                      [[maybe_unused]] bool fused,
                      [[maybe_unused]] bool time_dependent)
{
#if defined(__NVCC__) || defined(__HIPCC__)
  const auto Query = [=]<CellType type, bool transient>()
  {
    const auto bytes = GetRowSharedBytes<type, true>(tile_width);
    return fused
             ? crb::get_resident_blocks<&AAHDFusedRowSweepKernel<type, true, transient>>(threshold,
                                                                                         bytes)
             : crb::get_resident_blocks<&RowSweepKernel<type, true, transient>>(threshold, bytes);
  };
  return DispatchRowShape(shape,
                          [&]<CellType type>()
                          {
                            return time_dependent ? Query.template operator()<type, true>()
                                                  : Query.template operator()<type, false>();
                          });
#else
  return 0;
#endif
}

} // namespace opensn::gpu_kernel
