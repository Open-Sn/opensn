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

template <bool time_dependent, std::size_t... launch_class>
auto
RowSweepLaunches(CellType shape, bool packed, std::index_sequence<launch_class...> /*indices*/)
{
  return DispatchPackedRow(shape,
                           packed,
                           []<std::uint32_t dofs, bool packed_rows, bool quad>()
                           {
                             return std::array{&LaunchCBCDFusedSweepAs<launch_class,
                                                                       dofs,
                                                                       true,
                                                                       packed_rows,
                                                                       quad,
                                                                       LBSProblem::max_dofs_gpu,
                                                                       time_dependent>...};
                           });
}

template <bool time_dependent, std::size_t... launch_class>
auto
FixedSweepLaunches(std::uint32_t ndofs, std::index_sequence<launch_class...> /*indices*/)
{
  const auto Launches = []<std::uint32_t cell_dofs>()
  {
    return std::array{&LaunchCBCDFusedSweepAs<launch_class,
                                              cell_dofs,
                                              false,
                                              false,
                                              false,
                                              LBSProblem::max_dofs_gpu,
                                              time_dependent>...};
  };
  return DispatchFixedDOFs(ndofs, Launches);
}

#if defined(__NVCC__) || defined(__HIPCC__)
template <unsigned int ndofs, bool time_dependent, std::size_t... launch_class>
std::array<unsigned int, sizeof...(launch_class)>
FixedResidentBlocks(std::index_sequence<launch_class...> /*indices*/)
{
  return {
    GetCBCDResidentBlocksAs<launch_class, ndofs, LBSProblem::max_dofs_gpu, time_dependent>()...};
}

template <bool time_dependent>
std::array<unsigned int, CBCD_NUM_LAUNCH_CLASSES>
FixedResidentBlocks(std::uint32_t ndofs)
{
  constexpr auto indices = std::make_index_sequence<CBCD_NUM_LAUNCH_CLASSES>{};
  return DispatchFixedDOFs(ndofs,
                           [indices]<std::uint32_t dofs>()
                           { return FixedResidentBlocks<dofs, time_dependent>(indices); });
}

template <unsigned int ndofs, bool rows, bool packed, bool quad, bool time_dependent>
unsigned int
ResidentBlocks(unsigned int tile_width)
{
  std::size_t lds = CBCD_DYNAMIC_SHARED_BYTES;
  if constexpr (packed)
    lds = GetRowSharedBytes<ndofs, packed, quad>(tile_width);
  return crb::get_resident_blocks<&CBCDFusedSweepKernel<CBCD_Launch,
                                                        ndofs,
                                                        rows,
                                                        packed,
                                                        quad,
                                                        LBSProblem::max_dofs_gpu,
                                                        time_dependent>>(threshold, lds);
}
#endif

} // namespace

std::array<CBCD_LaunchFunction, CBCD_NUM_LAUNCH_CLASSES>
CBCDFixedSweepLaunches(std::uint32_t ndofs, bool time_dependent)
{
  constexpr auto indices = std::make_index_sequence<CBCD_NUM_LAUNCH_CLASSES>{};
  if (time_dependent)
    return FixedSweepLaunches<true>(ndofs, indices);
  return FixedSweepLaunches<false>(ndofs, indices);
}

std::array<CBCD_LaunchFunction, CBCD_NUM_LAUNCH_CLASSES>
CBCDRowSweepLaunches(CellType shape, bool packed, bool time_dependent)
{
  constexpr auto indices = std::make_index_sequence<CBCD_NUM_LAUNCH_CLASSES>{};
  return time_dependent ? RowSweepLaunches<true>(shape, packed, indices)
                        : RowSweepLaunches<false>(shape, packed, indices);
}

#if defined(__NVCC__) || defined(__HIPCC__)
std::array<unsigned int, CBCD_NUM_LAUNCH_CLASSES>
CBCDFixedResidentBlocks(std::uint32_t ndofs, bool time_dependent)
{
  return time_dependent ? FixedResidentBlocks<true>(ndofs) : FixedResidentBlocks<false>(ndofs);
}

unsigned int
CBCDSweepResidentBlocks(std::uint32_t ndofs,
                        CellType row_shape,
                        bool packed,
                        unsigned int tile_width,
                        bool time_dependent)
{
  if (row_shape == CellType::GHOST)
    return DispatchFixedDOFs(
      ndofs,
      [=]<std::uint32_t dofs>()
      {
        return time_dependent ? ResidentBlocks<dofs, false, false, false, true>(tile_width)
                              : ResidentBlocks<dofs, false, false, false, false>(tile_width);
      });

  return DispatchPackedRow(
    row_shape,
    packed,
    [=]<std::uint32_t dofs, bool packed_rows, bool quad>()
    {
      return time_dependent ? ResidentBlocks<dofs, true, packed_rows, quad, true>(tile_width)
                            : ResidentBlocks<dofs, true, packed_rows, quad, false>(tile_width);
    });
}
#endif

} // namespace opensn::gpu_kernel
