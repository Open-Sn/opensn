// SPDX-FileCopyrightText: 2025 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep_chunks/aahd_sweep_chunk.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep_chunks/gpu_kernel/main.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep_chunks/gpu_kernel/fused_main.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep_chunks/gpu_kernel/round_up.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep_chunks/gpu_kernel/row_selection.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep_chunks/gpu_kernel/row_tile.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/discrete_ordinates_problem.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep/angle_set/aahd_angle_set.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep/fluds/aahd_fluds.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep/spds/aah.h"
#include "modules/linear_boltzmann_solvers/lbs_problem/device/carrier/mesh_carrier.h"
#include "modules/linear_boltzmann_solvers/lbs_problem/device/device_vector_mirror.h"
#include "framework/gpu/device_memory.h"
#include "framework/logging/log.h"
#include "caliper/cali.h"
#include <stdexcept>
#include <string>
#include "caribou/main.hpp"
#include <algorithm>
#include <cstdint>
#include <limits>

namespace crb = caribou;

namespace opensn
{

namespace
{

#if defined(__NVCC__) || defined(__HIPCC__)
/// Get the resident threads on one compute unit for the fixed-DOF AAH kernel of 4 or 8 DOFs.
std::uint64_t
GetAAHFixedResidentThreads(std::uint32_t ndofs, bool fused, unsigned int linear_block_size)
{
  using namespace gpu_kernel;
  if (not fused)
    return std::uint64_t{threshold} *
           crb::get_resident_blocks<&SweepKernel<SweepKind::AAH>>(threshold, 0);
  const auto blocks =
    ndofs == HEX_NODES
      ? crb::get_resident_blocks<&AAHDFusedSweepKernel<HEX_NODES>>(linear_block_size, 0)
      : crb::get_resident_blocks<&AAHDFusedSweepKernel<TET_NODES>>(linear_block_size, 0);
  return std::uint64_t{linear_block_size} * blocks;
}
#endif

/// Get the number of blocks of threshold threads that a launch with these sizes fills.
std::uint64_t
GetThresholdBlocks(const crb::Dim3& grid, const crb::Dim3& block)
{
  const auto threads = std::uint64_t{grid.x} * grid.y * grid.z * block.x * block.y * block.z;
  return 1 + (threads - 1) / gpu_kernel::threshold;
}

} // namespace

AAHDSweepChunk::AAHDSweepChunk(DiscreteOrdinatesProblem& problem, LBSGroupset& groupset)
  : SweepChunk(problem.GetPhiNewLocal(),
               problem.GetPsiNewLocal()[groupset.id],
               problem.GetGrid(),
               problem.GetSpatialDiscretization(),
               problem.GetUnitCellMatrices(),
               problem.GetCellTransportViews(),
               problem.GetCellOutflowViews(),
               problem.GetQMomentsLocal(),
               problem.GetFluxMomentLayout().GetGroupBlock(groupset.first_group),
               groupset,
               problem.GetBlockID2XSMap(),
               problem.GetNumMoments(),
               problem.GetMaxCellDOFCount(),
               problem.GetMinCellDOFCount()),
    problem_(problem)
{
  // Each idle lane costs only its stream and slot buffers. Without the fused scheduler only one
  // lane is created. Its stream also identifies the device below.
  lanes_.resize(problem.UseFusedAAO() ? problem.GetFusedAAOLanes() : 1);

  // Fused-kernel launch parameters in units of the device's warp (wavefront) size and
  // compute-unit count, so they scale across NVIDIA, AMD, and Intel GPUs.
  const std::size_t warp_size = crb::get_warp_size();
  const auto num_compute_units =
    static_cast<std::size_t>(crb::get_num_compute_units(lanes_.front().stream.get_device()));
  fused_launch_.linear_block_size = static_cast<unsigned int>(2 * warp_size);
  // The fused kernel is compiled for blocks of at most aahd_fused_max_block_threads threads.
  if (fused_launch_.linear_block_size > gpu_kernel::aahd_fused_max_block_threads)
    throw std::runtime_error("Device AAH: the fused linear block of " +
                             std::to_string(fused_launch_.linear_block_size) +
                             " threads is larger than the compiled bound of " +
                             std::to_string(gpu_kernel::aahd_fused_max_block_threads));
  fused_launch_.min_small_level_stride = static_cast<unsigned int>(warp_size / 4);
  fused_launch_.linear_mapping_min_threads = 4 * warp_size * num_compute_units;
  // Make the entry of each angle set here. The sweep threads then only change their own entries.
  for (const auto& angle_set : *groupset.angle_agg)
    source_waits_[angle_set->GetID()] = 0;

  using namespace gpu_kernel;
  const std::uint32_t ndofs =
    min_num_cell_dofs_ == max_num_cell_dofs_ ? static_cast<std::uint32_t>(max_num_cell_dofs_) : 0;
  const bool fused = problem.UseFusedAAO();
  const auto groups = groupset.GetNumGroups();
  const auto rows = SelectRowKernel(
    problem,
    groups,
    ndofs,
    [&](bool row_streamed, bool packed_rows, unsigned int tile_width, bool quad)
    {
#if defined(__NVCC__) || defined(__HIPCC__)
      if (not row_streamed)
        return GetAAHFixedResidentThreads(ndofs, fused, fused_launch_.linear_block_size);
      return std::uint64_t{threshold} *
             AAHDRowResidentBlocks(ndofs, fused, packed_rows, tile_width, quad);
#else
      // SYCL 2020 has no occupancy query. Each kernel gets one block of threshold threads, so the
      // selection compares operation counts only, as in device CBC.
      static_cast<void>(fused);
      static_cast<void>(row_streamed);
      static_cast<void>(packed_rows);
      static_cast<void>(tile_width);
      static_cast<void>(quad);
      return std::uint64_t{threshold};
#endif
    });
  if (rows.tile_width != 0)
  {
    // The kernels index the tiles of a level with 32-bit integers. An angle set has at most all
    // directions of the quadrature, and a level has at most all local cells.
    const auto tiles_per_block = threshold / rows.tile_width;
    const auto tiles_per_cell = static_cast<std::uint64_t>(groupset.quadrature->GetNumAngles()) *
                                (1 + (groups - 1) / rows.tile_width);
    const auto num_cells = std::max<std::uint64_t>(problem.GetGrid()->GetLocalCells().size(), 1);
    const auto blocks = 1 + (num_cells * tiles_per_cell - 1) / tiles_per_block;
    const auto max_blocks =
      std::min<std::uint64_t>(crb::get_max_launch_blocks(threshold),
                              std::numeric_limits<std::uint32_t>::max() / tiles_per_block);
    if (blocks <= max_blocks)
    {
      row_launches_ = AAHDRowSweepLaunches(ndofs, rows.packed, rows.quad);
      row_tile_width_ = rows.tile_width;
      row_kernel_name_ = rows.quad  ? "row-streamed quad kernel for 4-DOF cells"
                         : rows.tet ? "row-streamed tet kernel for 4-DOF cells"
                                    : "row-streamed hex kernel for 8-DOF cells";
      // As in device CBC, tet rows run only when the fixed-DOF grid does not fill the device.
      row_selection_limit_ = rows.tet ? crb::get_num_compute_units(crb::get_current_device())
                                      : std::numeric_limits<std::uint64_t>::max();
      if (rows.tet)
        log.LogAllVerbose1() << "Device AAH: groupset " << groupset.id
                             << ": fixed-DOF kernel for wide tet launches";
    }
  }
}

bool
AAHDSweepChunk::UseRows(std::uint64_t fixed_blocks)
{
  if (row_kernel_name_ == nullptr or fixed_blocks >= row_selection_limit_)
    return false;
  if (not logged_row_selection_.test(std::memory_order_relaxed) and
      not logged_row_selection_.test_and_set(std::memory_order_relaxed))
    log.LogAllVerbose1() << "Device AAH: groupset " << groupset_.id << ": " << row_kernel_name_
                         << ", tile width " << row_tile_width_;
  return true;
}

void
AAHDSweepChunk::Sweep(AngleSet& angle_set)
{
  // prepare arguments
  auto& aahd_angle_set = dynamic_cast<AAHD_AngleSet&>(angle_set);
  auto& fluds = dynamic_cast<AAHD_FLUDS&>(aahd_angle_set.GetFLUDS());
  auto& stream = aahd_angle_set.GetStream();
  gpu_kernel::Arguments<SweepKind::AAH> args(
    problem_, groupset_, aahd_angle_set, fluds, surface_source_active_);
  double* saved_psi = fluds.GetSavedAngularFluxDevicePointer();
  // retrieve SPDS levels
  const auto& spds = dynamic_cast<const AAH_SPDS&>(aahd_angle_set.GetSPDS());
  const auto& levelized_spls = spds.GetLevelizedLocalSubgrid();
  // compute block size
  unsigned int stride_size =
    gpu_kernel::RoundUp(static_cast<unsigned int>(args.flud_data.stride_size));
  unsigned int block_size_x = std::min(stride_size, gpu_kernel::threshold);
  unsigned int block_size_y = gpu_kernel::threshold / block_size_x;
  crb::Dim3 block_size(block_size_x, block_size_y);
  unsigned int grid_size_x = (stride_size + gpu_kernel::threshold - 1) / gpu_kernel::threshold;
  problem_.WaitForDeviceSource(stream, source_waits_.at(angle_set.GetID()));
  for (std::uint32_t level = 0; level < levelized_spls.size(); ++level)
  {
    // compute grid size
    std::size_t level_size = levelized_spls[level].size();
    unsigned int grid_size_y = (level_size + block_size_y - 1) / block_size_y;
    crb::Dim3 grid_size(grid_size_x, grid_size_y);
    // perform the sweep on device
    const std::uint32_t* level_data = spds.GetDeviceLevelVector(level);
    if (UseRows(GetThresholdBlocks(grid_size, block_size)))
    {
      const auto tiles_per_cell =
        args.angleset_size * (1 + (args.groupset_size - 1) / row_tile_width_);
      const auto grid_blocks = gpu_kernel::GetRowBlocks(static_cast<std::uint32_t>(level_size),
                                                        tiles_per_cell,
                                                        gpu_kernel::threshold / row_tile_width_);
      row_launches_.level(stream,
                          args,
                          level_data,
                          static_cast<unsigned int>(level_size),
                          saved_psi,
                          grid_blocks,
                          row_tile_width_);
      continue;
    }
    crb::KernelLauncher<gpu_kernel::SweepKernel<SweepKind::AAH>>(grid_size, block_size, 0, stream)
      .launch_checked(args, level_data, static_cast<unsigned int>(level_size), saved_psi);
  }
}

namespace
{

// Launch one level of a fused run on `stream`.
template <std::uint32_t fixed_ndofs>
void
LaunchFusedLevel(crb::Stream& stream,
                 const gpu_kernel::Arguments<SweepKind::AAH>& shared_args,
                 const gpu_kernel::AAHD_BatchSlot* level_slots,
                 crb::Dim3 grid,
                 crb::Dim3 block,
                 bool linear_mapping)
{
  crb::KernelLauncher<gpu_kernel::AAHDFusedSweepKernel<fixed_ndofs>>(grid, block, 0, stream)
    .launch_checked(shared_args, level_slots, linear_mapping);
}

} // namespace

void
AAHDSweepChunk::SubmitBatchRun(std::size_t lane, const std::vector<AAHD_AngleSet*>& batch)
{
  if (batch.empty())
    return;
  FusedLane& run_lane = lanes_[lane];

  // Build the shared (angle-set-independent) arguments from any one representative angle set.
  // The kernel replaces its per-angle-set fields with each thread's batch-slot values.
  auto* front_fluds = dynamic_cast<AAHD_FLUDS*>(&batch.front()->GetFLUDS());
  gpu_kernel::Arguments<SweepKind::AAH> shared_args(
    problem_, groupset_, *batch.front(), *front_fluds, surface_source_active_);

  // The run covers the deepest member's level count, and the angle-group axis covers the
  // largest member. Members with fewer levels or angles get empty slots or idle threads. The
  // kernel checks both bounds against each slot.
  const std::size_t batch_size = batch.size();
  std::size_t max_depth = 0;
  std::size_t max_angleset_size = 0;
  for (auto* as : batch)
  {
    max_depth = std::max(max_depth, as->NumLevels());
    max_angleset_size = std::max(max_angleset_size, as->GetNumAngles());
  }
  if (max_depth == 0)
  {
    for (auto* as : batch)
      as->SubmitCompletionCopies();
    return;
  }
  const auto stride_size = static_cast<unsigned int>(max_angleset_size * groupset_.GetNumGroups());

  // Precompute every level's batch-slot data on the host. Then copy the whole run to the device
  // at once on the lane's stream. The levels below then launch back to back with no copy or
  // synchronization between them. The lane is idle, so its buffers can be rewritten.
  const std::size_t total_slots = batch_size * max_depth;
  auto& host_slots = run_lane.host_slots;
  if (host_slots.size() < total_slots)
  {
    DeviceMemoryScope memory_scope(DeviceMemoryCategory::LAUNCH_METADATA);
    host_slots.resize(total_slots);
  }
  for (std::size_t m = 0; m < batch_size; ++m)
    batch[m]->FillBatchSlots(max_depth, batch_size, host_slots.data() + m);
  std::vector<unsigned int> max_level_size_per_level(max_depth, 0);
  for (std::size_t level = 0; level < max_depth; ++level)
    for (std::size_t m = 0; m < batch_size; ++m)
      max_level_size_per_level[level] =
        std::max(max_level_size_per_level[level], host_slots[level * batch_size + m].num_cells);
  if (run_lane.device_slots.size() < total_slots)
  {
    DeviceMemoryScope memory_scope(DeviceMemoryCategory::LAUNCH_METADATA);
    run_lane.device_slots = crb::DeviceMemory<gpu_kernel::AAHD_BatchSlot>(total_slots);
  }
  crb::copy(run_lane.device_slots, host_slots, total_slots, 0, 0, run_lane.stream);

  // Compile for the cell DOF count when every local cell has the same one.
  const std::uint32_t fixed_ndofs =
    (min_num_cell_dofs_ == max_num_cell_dofs_) ? max_num_cell_dofs_ : 0;

  auto* device_slots_base = run_lane.device_slots.get();
  problem_.WaitForDeviceSource(run_lane.stream, run_lane.source_wait);
  for (std::size_t level = 0; level < max_depth; ++level)
  {
    // Large levels use the linear (cell, angle-group) mapping, which leaves no idle lanes. Small
    // levels put the angle-groups on x and the cells on y, which spreads their few threads over
    // more warps for latency hiding, unless a cell has too few angle-groups to fill a useful part
    // of a warp. grid-z is the batch width.
    const unsigned int max_level_size = std::max(max_level_size_per_level[level], 1U);
    const std::size_t level_threads =
      static_cast<std::size_t>(max_level_size) * stride_size * batch_size;
    const bool linear_mapping = level_threads >= fused_launch_.linear_mapping_min_threads or
                                stride_size < fused_launch_.min_small_level_stride;
    crb::Dim3 block_size;
    crb::Dim3 grid_size;
    if (linear_mapping)
    {
      const unsigned int linear_block_size = fused_launch_.linear_block_size;
      block_size = crb::Dim3(linear_block_size, 1);
      grid_size =
        crb::Dim3((max_level_size * stride_size + linear_block_size - 1) / linear_block_size,
                  1,
                  static_cast<unsigned int>(batch_size));
    }
    else
    {
      unsigned int block_size_x = std::min(gpu_kernel::RoundUp(stride_size), gpu_kernel::threshold);
      unsigned int block_size_y = gpu_kernel::threshold / block_size_x;
      block_size = crb::Dim3(block_size_x, block_size_y);
      grid_size = crb::Dim3((stride_size + block_size_x - 1) / block_size_x,
                            (max_level_size + block_size_y - 1) / block_size_y,
                            static_cast<unsigned int>(batch_size));
    }

    auto* level_slots_ptr = device_slots_base + level * batch_size;
    if (UseRows(GetThresholdBlocks(grid_size, block_size)))
    {
      const auto tiles_per_cell = static_cast<unsigned int>(max_angleset_size) *
                                  (1 + (shared_args.groupset_size - 1) / row_tile_width_);
      const auto grid_blocks = gpu_kernel::GetRowBlocks(
        max_level_size, tiles_per_cell, gpu_kernel::threshold / row_tile_width_);
      row_launches_.fused_level(run_lane.stream,
                                shared_args,
                                level_slots_ptr,
                                grid_blocks,
                                static_cast<unsigned int>(batch_size),
                                row_tile_width_);
      continue;
    }
    auto launch = [&](auto fixed_c)
    {
      LaunchFusedLevel<decltype(fixed_c)::value>(
        run_lane.stream, shared_args, level_slots_ptr, grid_size, block_size, linear_mapping);
    };
    switch (fixed_ndofs)
    {
      case 2:
        launch(std::integral_constant<std::uint32_t, 2>{});
        break;
      case 3:
        launch(std::integral_constant<std::uint32_t, 3>{});
        break;
      case 4:
        launch(std::integral_constant<std::uint32_t, 4>{});
        break;
      case 6:
        launch(std::integral_constant<std::uint32_t, 6>{});
        break;
      case 8:
        launch(std::integral_constant<std::uint32_t, 8>{});
        break;
      default:
        launch(std::integral_constant<std::uint32_t, 0>{});
        break;
    }
  }
  // The members' device-to-host copies follow the last level on the same stream. The caller
  // polls IsLaneIdle instead of waiting.
  for (auto* as : batch)
    as->SubmitCompletionCopies();
}

} // namespace opensn
