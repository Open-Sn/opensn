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
                           []<CellType type, bool packed_rows>()
                           {
                             return std::array{
                               &LaunchCBCDFusedSweepAs<launch_class,
                                                       GetRowShapeTraits<type>().nodes,
                                                       type,
                                                       packed_rows,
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
                                              CellType::GHOST,
                                              false,
                                              LBSProblem::max_dofs_gpu,
                                              time_dependent>...};
  };
  return DispatchFixedDOFs(ndofs, Launches);
}

template <unsigned int ndofs, bool time_dependent, std::size_t... launch_class>
std::array<unsigned int, sizeof...(launch_class)>
FixedResidentBlocks(std::index_sequence<launch_class...> /*indices*/)
{
  return {GetCBCDResidentBlocksAs<launch_class, ndofs, LBSProblem::max_dofs_gpu, time_dependent>(
    CBCD_DYNAMIC_SHARED_BYTES)...};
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

template <bool time_dependent, std::size_t... launch_class>
std::array<unsigned int, sizeof...(launch_class)>
RowResidentBlocks(CellType shape,
                  unsigned int tile_width,
                  std::index_sequence<launch_class...> /*indices*/)
{
  return DispatchRowShape(shape,
                          [tile_width]<CellType type>()
                          {
                            const auto bytes = GetRowSharedBytes<type, true>(tile_width);
                            return std::array{
                              GetCBCDResidentBlocksAs<launch_class,
                                                      GetRowShapeTraits<type>().nodes,
                                                      LBSProblem::max_dofs_gpu,
                                                      time_dependent,
                                                      type>(bytes)...};
                          });
}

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

std::array<unsigned int, CBCD_NUM_LAUNCH_CLASSES>
CBCDFixedResidentBlocks(std::uint32_t ndofs, bool time_dependent)
{
  return time_dependent ? FixedResidentBlocks<true>(ndofs) : FixedResidentBlocks<false>(ndofs);
}

std::array<unsigned int, CBCD_NUM_LAUNCH_CLASSES>
CBCDRowResidentBlocks(CellType shape, unsigned int tile_width, bool time_dependent)
{
  constexpr auto indices = std::make_index_sequence<CBCD_NUM_LAUNCH_CLASSES>{};
  return time_dependent ? RowResidentBlocks<true>(shape, tile_width, indices)
                        : RowResidentBlocks<false>(shape, tile_width, indices);
}

} // namespace opensn::gpu_kernel
