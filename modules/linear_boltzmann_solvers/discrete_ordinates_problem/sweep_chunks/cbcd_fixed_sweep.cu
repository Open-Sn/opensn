// SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep_chunks/gpu_kernel/cbcd_fused_main.h"
#include <array>
#include <cstdint>
#include <utility>

namespace opensn::gpu_kernel
{

namespace
{

inline constexpr std::array<std::uint32_t, 5> CBCD_FIXED_CELL_DOFS{2, 3, 4, 6, 8};

template <std::size_t... launch_class>
std::array<CBCD_LaunchFunction, sizeof...(launch_class)>
FixedSweepLaunches(std::uint32_t ndofs,
                   bool row_streamed,
                   bool packed_rows,
                   bool quad,
                   std::index_sequence<launch_class...> /*indices*/)
{
  if (row_streamed and quad)
    return packed_rows
             ? std::array{&LaunchCBCDFusedSweepAs<launch_class, TET_NODES, true, true, true>...}
             : std::array{&LaunchCBCDFusedSweepAs<launch_class, TET_NODES, true, false, true>...};
  if (row_streamed and ndofs == TET_NODES)
    return packed_rows ? std::array{&LaunchCBCDFusedSweepAs<launch_class, TET_NODES, true, true>...}
                       : std::array{&LaunchCBCDFusedSweepAs<launch_class, TET_NODES, true>...};
  if (row_streamed and ndofs == HEX_NODES)
    return packed_rows ? std::array{&LaunchCBCDFusedSweepAs<launch_class, HEX_NODES, true, true>...}
                       : std::array{&LaunchCBCDFusedSweepAs<launch_class, HEX_NODES, true>...};
  switch (ndofs)
  {
    case CBCD_FIXED_CELL_DOFS[0]:
      return {&LaunchCBCDFusedSweepAs<launch_class, CBCD_FIXED_CELL_DOFS[0]>...};
    case CBCD_FIXED_CELL_DOFS[1]:
      return {&LaunchCBCDFusedSweepAs<launch_class, CBCD_FIXED_CELL_DOFS[1]>...};
    case CBCD_FIXED_CELL_DOFS[2]:
      return {&LaunchCBCDFusedSweepAs<launch_class, CBCD_FIXED_CELL_DOFS[2]>...};
    case CBCD_FIXED_CELL_DOFS[3]:
      return {&LaunchCBCDFusedSweepAs<launch_class, CBCD_FIXED_CELL_DOFS[3]>...};
    case CBCD_FIXED_CELL_DOFS[4]:
      return {&LaunchCBCDFusedSweepAs<launch_class, CBCD_FIXED_CELL_DOFS[4]>...};
    default:
      return {};
  }
}

#if defined(__NVCC__) || defined(__HIPCC__)
template <unsigned int ndofs, std::size_t... launch_class>
std::array<unsigned int, sizeof...(launch_class)>
FixedResidentBlocks(std::index_sequence<launch_class...> /*indices*/)
{
  return {GetCBCDResidentBlocksAs<launch_class, ndofs>()...};
}

template <unsigned int ndofs, bool rows, bool packed, bool quad = false>
unsigned int
ResidentBlocks(unsigned int tile_width)
{
  std::size_t lds = 0;
  if constexpr (packed)
    lds = sizeof(WaveMatrices<ndofs, quad>) * (threshold / tile_width);
  return crb::get_resident_blocks<&CBCDFusedSweepKernel<CBCD_Launch, ndofs, rows, packed, quad>>(
    threshold, lds);
}
#endif

} // namespace

std::array<CBCD_LaunchFunction, CBCD_NUM_LAUNCH_CLASSES>
CBCDFixedSweepLaunches(std::uint32_t ndofs, bool row_streamed, bool packed_rows, bool quad)
{
  return FixedSweepLaunches(
    ndofs, row_streamed, packed_rows, quad, std::make_index_sequence<CBCD_NUM_LAUNCH_CLASSES>{});
}

#if defined(__NVCC__) || defined(__HIPCC__)
std::array<unsigned int, CBCD_NUM_LAUNCH_CLASSES>
CBCDFixedResidentBlocks(std::uint32_t ndofs)
{
  constexpr auto indices = std::make_index_sequence<CBCD_NUM_LAUNCH_CLASSES>{};
  switch (ndofs)
  {
    case CBCD_FIXED_CELL_DOFS[0]:
      return FixedResidentBlocks<CBCD_FIXED_CELL_DOFS[0]>(indices);
    case CBCD_FIXED_CELL_DOFS[1]:
      return FixedResidentBlocks<CBCD_FIXED_CELL_DOFS[1]>(indices);
    case CBCD_FIXED_CELL_DOFS[2]:
      return FixedResidentBlocks<CBCD_FIXED_CELL_DOFS[2]>(indices);
    case CBCD_FIXED_CELL_DOFS[3]:
      return FixedResidentBlocks<CBCD_FIXED_CELL_DOFS[3]>(indices);
    case CBCD_FIXED_CELL_DOFS[4]:
      return FixedResidentBlocks<CBCD_FIXED_CELL_DOFS[4]>(indices);
    default:
      return {};
  }
}

unsigned int
CBCDSweepResidentBlocks(
  std::uint32_t ndofs, bool row_streamed, bool packed_rows, unsigned int tile_width, bool quad)
{
  if (ndofs == HEX_NODES)
    return not row_streamed ? ResidentBlocks<HEX_NODES, false, false>(tile_width)
           : packed_rows    ? ResidentBlocks<HEX_NODES, true, true>(tile_width)
                            : ResidentBlocks<HEX_NODES, true, false>(tile_width);
  if (quad and row_streamed)
    return packed_rows ? ResidentBlocks<TET_NODES, true, true, true>(tile_width)
                       : ResidentBlocks<TET_NODES, true, false, true>(tile_width);
  return not row_streamed ? ResidentBlocks<TET_NODES, false, false>(tile_width)
         : packed_rows    ? ResidentBlocks<TET_NODES, true, true>(tile_width)
                          : ResidentBlocks<TET_NODES, true, false>(tile_width);
}
#endif

} // namespace opensn::gpu_kernel
