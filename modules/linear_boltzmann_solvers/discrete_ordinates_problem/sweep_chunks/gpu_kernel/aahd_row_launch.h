// SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#pragma once

#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep/sweep.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep_chunks/gpu_kernel/aahd_batch_slot.h"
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
                                     double* saved_psi,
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
 * \param ndofs Cell DOF count: 4 or 8. Other values give null functions.
 * \param packed_rows See SweepRows.
 * \param quad True for quadrilateral cells (4 DOFs).
 */
AAHD_RowLaunches AAHDRowSweepLaunches(std::uint32_t ndofs, bool packed_rows, bool quad);

#if defined(__NVCC__) || defined(__HIPCC__)
/**
 * Get the resident blocks of threshold threads on one compute unit for an AAH row kernel.
 *
 * \param ndofs Cell DOF count: 4 or 8.
 * \param fused True for the fused kernel, false for the kernel of one angle set.
 * \param packed_rows See SweepRows.
 * \param tile_width Lanes in one tile. It sets the shared memory of a packed kernel.
 * \param quad True for quadrilateral cells (4 DOFs).
 */
unsigned int AAHDRowResidentBlocks(
  std::uint32_t ndofs, bool fused, bool packed_rows, unsigned int tile_width, bool quad);
#endif

} // namespace opensn::gpu_kernel
