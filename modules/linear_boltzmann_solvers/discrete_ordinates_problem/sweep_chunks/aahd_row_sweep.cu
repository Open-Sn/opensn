// SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

// The AAH row kernels are in their own translation unit, apart from the other AAH kernels, as the
// CBC fixed-DOF and row kernels are.

#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep_chunks/gpu_kernel/aahd_row_launch.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep_chunks/gpu_kernel/fused_main.h"
#include <cstddef>
#include <cstdint>

namespace opensn::gpu_kernel
{

namespace
{

template <std::uint32_t ndofs, bool packed_rows, bool quad>
void
LaunchRowLevel(crb::Stream& stream,
               const Arguments<SweepKind::AAH>& args,
               const std::uint32_t* cells_to_sweep,
               unsigned int num_cells,
               double* saved_psi,
               unsigned int grid_blocks,
               unsigned int tile_width)
{
  crb::KernelLauncher<RowSweepKernel<ndofs, packed_rows, quad>, ROW_WAVE_SIZE>(
    crb::Dim3(grid_blocks),
    crb::Dim3(threshold),
    GetRowSharedBytes<ndofs, packed_rows, quad>(tile_width),
    stream)
    .launch_checked(args, cells_to_sweep, num_cells, saved_psi, tile_width);
}

template <std::uint32_t ndofs, bool packed_rows, bool quad>
void
LaunchFusedRowLevel(crb::Stream& stream,
                    const Arguments<SweepKind::AAH>& shared_args,
                    const AAHD_BatchSlot* batch_slots,
                    unsigned int grid_blocks,
                    unsigned int num_slots,
                    unsigned int tile_width)
{
  crb::KernelLauncher<AAHDFusedRowSweepKernel<ndofs, packed_rows, quad>, ROW_WAVE_SIZE>(
    crb::Dim3(grid_blocks, 1, num_slots),
    crb::Dim3(threshold),
    GetRowSharedBytes<ndofs, packed_rows, quad>(tile_width),
    stream)
    .launch_checked(shared_args, batch_slots, tile_width);
}

template <std::uint32_t ndofs, bool packed_rows, bool quad = false>
AAHD_RowLaunches
RowLaunches()
{
  return {&LaunchRowLevel<ndofs, packed_rows, quad>,
          &LaunchFusedRowLevel<ndofs, packed_rows, quad>};
}

#if defined(__NVCC__) || defined(__HIPCC__)
template <std::uint32_t ndofs, bool packed_rows, bool quad = false>
unsigned int
ResidentBlocks(bool fused, unsigned int tile_width)
{
  const auto shared_bytes = GetRowSharedBytes<ndofs, packed_rows, quad>(tile_width);
  if (fused)
    return crb::get_resident_blocks<&AAHDFusedRowSweepKernel<ndofs, packed_rows, quad>>(
      threshold, shared_bytes);
  return crb::get_resident_blocks<&RowSweepKernel<ndofs, packed_rows, quad>>(threshold,
                                                                             shared_bytes);
}
#endif

} // namespace

AAHD_RowLaunches
AAHDRowSweepLaunches(std::uint32_t ndofs, bool packed_rows, bool quad)
{
  if (ndofs == TET_NODES and quad)
    return packed_rows ? RowLaunches<TET_NODES, true, true>()
                       : RowLaunches<TET_NODES, false, true>();
  if (ndofs == TET_NODES)
    return packed_rows ? RowLaunches<TET_NODES, true>() : RowLaunches<TET_NODES, false>();
  if (ndofs == HEX_NODES)
    return packed_rows ? RowLaunches<HEX_NODES, true>() : RowLaunches<HEX_NODES, false>();
  return {};
}

#if defined(__NVCC__) || defined(__HIPCC__)
unsigned int
AAHDRowResidentBlocks(
  std::uint32_t ndofs, bool fused, bool packed_rows, unsigned int tile_width, bool quad)
{
  if (ndofs == HEX_NODES)
    return packed_rows ? ResidentBlocks<HEX_NODES, true>(fused, tile_width)
                       : ResidentBlocks<HEX_NODES, false>(fused, tile_width);
  if (quad)
    return packed_rows ? ResidentBlocks<TET_NODES, true, true>(fused, tile_width)
                       : ResidentBlocks<TET_NODES, false, true>(fused, tile_width);
  return packed_rows ? ResidentBlocks<TET_NODES, true>(fused, tile_width)
                     : ResidentBlocks<TET_NODES, false>(fused, tile_width);
}
#endif

} // namespace opensn::gpu_kernel
