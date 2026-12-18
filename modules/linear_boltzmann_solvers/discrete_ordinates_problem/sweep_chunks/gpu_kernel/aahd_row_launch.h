// SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#pragma once

#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep/sweep.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep_chunks/gpu_kernel/aahd_batch_slot.h"
#include "framework/mesh/mesh/cell.h"
#include "caribou/main.hpp"
#include <cstdint>

namespace crb = caribou;

namespace opensn::gpu_kernel
{

template <SweepKind k>
struct Arguments;

/**
 * Launch the AAH row kernel for one level of one angle set (sweeps without the fused scheduler).
 * The launch has grid_blocks blocks of threshold threads.
 */
using AAHD_RowLevelLaunch = void (*)(crb::Stream& stream,
                                     const Arguments<SweepKind::AAH>& args,
                                     const std::uint32_t* cells_to_sweep,
                                     unsigned int num_cells,
                                     unsigned int grid_blocks,
                                     unsigned int tile_width);

/**
 * Launch the AAH row kernel for one level of a fused run. The launch has grid_blocks blocks of
 * threshold threads along x for each of the num_slots batch slots.
 */
using AAHD_FusedRowLevelLaunch = void (*)(crb::Stream& stream,
                                          const Arguments<SweepKind::AAH>& shared_args,
                                          const AAHD_BatchSlot* batch_slots,
                                          unsigned int grid_blocks,
                                          unsigned int num_slots,
                                          unsigned int tile_width);

/// Launch functions of one AAH row kernel.
struct AAHD_RowLaunches
{
  AAHD_RowLevelLaunch level = nullptr;
  AAHD_FusedRowLevelLaunch fused_level = nullptr;
};

/**
 * Get the launch functions of an AAH row kernel.
 *
 * \param shape Cell type for a triangle, quadrilateral, tetrahedron, pyramid, wedge or hexahedron.
 * \param packed_rows See SweepRows.
 * \param time_dependent Select the transient kernel.
 * \throw std::logic_error If shape is not a supported row shape.
 */
AAHD_RowLaunches AAHDRowSweepLaunches(CellType shape, bool packed_rows, bool time_dependent);

} // namespace opensn::gpu_kernel
