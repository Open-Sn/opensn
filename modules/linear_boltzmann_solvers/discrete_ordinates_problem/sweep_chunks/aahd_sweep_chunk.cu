// SPDX-FileCopyrightText: 2025 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep_chunks/aahd_sweep_chunk.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/psi_storage/gpu_psi_local_storage.h"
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
#include "framework/logging/log.h"
#include "caribou/main.hpp"
#include "caliper/cali.h"
#include <algorithm>
#include <cstdint>
#include <limits>
#include <stdexcept>
#include <string>

namespace crb = caribou;

namespace opensn
{

namespace
{

// The 2D mapping is considered starting at one quarter of a warp per cell.
constexpr unsigned int small_level_warp_divisor = 4;

// The linear mapping requires enough work for four warps per compute unit.
constexpr unsigned int linear_mapping_target_warps_per_unit = 4;

template <std::uint32_t fixed_ndofs, bool time_dependent>
void
LaunchUnfusedLevel(crb::Stream& stream,
                   const gpu_kernel::Arguments<SweepKind::AAH>& args,
                   const std::uint32_t* level_data,
                   unsigned int level_size,
                   crb::Dim3 grid,
                   crb::Dim3 block)
{
  crb::KernelLauncher<gpu_kernel::SweepKernel<SweepKind::AAH, time_dependent, fixed_ndofs>>(
    grid, block, 0, stream)
    .launch_checked(args, level_data, level_size);
}

crb::Dim3
GetFixed2DBlock(unsigned int rounded_stride)
{
  const auto x = std::min(rounded_stride, gpu_kernel::threshold);
  return {x, gpu_kernel::threshold / x};
}

} // namespace

AAHDSweepChunk::AAHDSweepChunk(DiscreteOrdinatesProblem& problem,
                               LBSGroupset& groupset,
                               bool time_dependent)
  : SweepChunk(problem.GetPhiNewLocal(),
               problem.GetPsiNewLocal(),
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
    problem_(problem),
    warp_size_(crb::get_warp_size())
{
  gpu_kernel::CheckAngularFluxCellOffsets(problem_, destination_psi_);

  // Each idle lane costs only its stream and slot buffers. Without the fused scheduler only one
  // lane is created. Its stream also identifies the device below.
  lanes_.resize(problem.UseFusedAAO() ? problem.GetFusedAAOLanes() : 1);

  // Scale fused launches with the device's lane width and number of compute units.
  if (problem.UseFusedAAO())
  {
    const auto num_compute_units =
      static_cast<std::size_t>(crb::get_num_compute_units(lanes_.front().stream.get_device()));
    fused_launch_.linear_block_size = gpu_kernel::aahd_fused_linear_warps * warp_size_;
    if (fused_launch_.linear_block_size > gpu_kernel::aahd_fused_max_block_threads)
      throw std::runtime_error("Device AAH: the fused linear block of " +
                               std::to_string(fused_launch_.linear_block_size) +
                               " threads is larger than the compiled bound of " +
                               std::to_string(gpu_kernel::aahd_fused_max_block_threads));
    fused_launch_.min_small_level_stride = warp_size_ / small_level_warp_divisor;
    fused_launch_.linear_mapping_min_threads =
      std::size_t{linear_mapping_target_warps_per_unit} * warp_size_ * num_compute_units;
  }
  // Create every entry before sweep threads update distinct values.
  for (const auto& angle_set : *groupset.angle_agg)
    source_waits_[angle_set->GetID()] = 0;

  using namespace gpu_kernel;
  const std::uint32_t ndofs =
    min_num_cell_dofs_ == max_num_cell_dofs_ ? static_cast<std::uint32_t>(max_num_cell_dofs_) : 0;
  const auto groups = groupset.GetNumGroups();
  const auto rows = SelectRowKernel(problem, groups, ndofs);
  if (rows.tile_width != 0)
  {
    // Tile indices must fit in 32 bits for each slot of a fused launch.
    row_grid_limit_ = std::min<std::uint64_t>(crb::get_max_launch_blocks(threshold),
                                              std::numeric_limits<std::uint32_t>::max() /
                                                (threshold / rows.tile_width));
    row_launches_ = AAHDRowSweepLaunches(rows.shape, rows.packed, time_dependent);
    row_tile_widths_ = GetRowTileWidths(
      rows,
      [&](unsigned int lanes)
      { return AAHDRowResidentBlocks(rows.shape, lanes, problem.UseFusedAAO(), time_dependent); });
    row_kernel_name_ = rows.name;
  }
}

bool
AAHDSweepChunk::RowLaunchFits(std::uint64_t cells, std::uint64_t angles) const
{
  if (row_tile_widths_.empty() or angles == 0)
    return false;
  const auto tile_width = row_tile_widths_.front().lanes;
  const auto tiles_per_angle =
    gpu_kernel::GetRowTilesPerAngle(groupset_.GetNumGroups(), tile_width);
  const auto tile_limit = row_grid_limit_ * (gpu_kernel::threshold / tile_width);
  return std::max<std::uint64_t>(cells, 1) <= tile_limit / angles / tiles_per_angle;
}

bool
AAHDSweepChunk::UseRows()
{
  if (row_kernel_name_ == nullptr)
    return false;
  if (not logged_row_selection_.test(std::memory_order_relaxed) and
      not logged_row_selection_.test_and_set(std::memory_order_relaxed))
    log.LogAllVerbose1() << "Device AAH: groupset " << groupset_.id << ": " << row_kernel_name_
                         << ", tile widths " << row_tile_widths_.back().lanes << " to "
                         << row_tile_widths_.front().lanes;
  return true;
}

void
AAHDSweepChunk::Sweep(AngleSet& angle_set)
{
  SweepAngleSet<false>(angle_set);
}

void
AAHDSweepChunk::MarkDestinationPsiChanged()
{
  if (auto* store = GetAngularFluxStore())
    store->MarkDeviceValuesChanged(groupset_.id);
}

template <bool time_dependent>
void
AAHDSweepChunk::SweepAngleSet(AngleSet& angle_set)
{
  // prepare arguments
  auto& aahd_angle_set = dynamic_cast<AAHD_AngleSet&>(angle_set);
  auto& fluds = dynamic_cast<AAHD_FLUDS&>(aahd_angle_set.GetFLUDS());
  auto& stream = aahd_angle_set.GetStream();
  gpu_kernel::Arguments<SweepKind::AAH> args(
    problem_, groupset_, aahd_angle_set, fluds, surface_source_active_);
  gpu_kernel::SetAngularFluxArguments(args,
                                      problem_,
                                      GetAngularFluxStore(),
                                      groupset_.id,
                                      aahd_angle_set.GetAngleIndices().front(),
                                      time_dependent,
                                      include_rhs_time_term_);
  // retrieve SPDS levels
  const auto& spds = dynamic_cast<const AAH_SPDS&>(aahd_angle_set.GetSPDS());
  const auto& levelized_spls = spds.GetLevelizedLocalSubgrid();
  // compute block size
  const auto stride_size =
    gpu_kernel::RoundUp(static_cast<unsigned int>(args.flud_data.stride_size), warp_size_);
  const auto block_size = GetFixed2DBlock(stride_size);
  unsigned int grid_size_x = (stride_size + gpu_kernel::threshold - 1) / gpu_kernel::threshold;
  auto launch = &LaunchUnfusedLevel<0, time_dependent>;
  if (min_num_cell_dofs_ == max_num_cell_dofs_)
    if (const auto fixed =
          gpu_kernel::DispatchFixedDOFs(static_cast<std::uint32_t>(max_num_cell_dofs_),
                                        []<std::uint32_t ndofs>(gpu_kernel::DOFCount<ndofs>)
                                        { return &LaunchUnfusedLevel<ndofs, time_dependent>; }))
      launch = fixed;
  problem_.WaitForDeviceSource(stream, source_waits_.at(angle_set.GetID()));
  for (std::uint32_t level = 0; level < levelized_spls.size(); ++level)
  {
    // compute grid size
    std::size_t level_size = levelized_spls[level].size();
    unsigned int grid_size_y = (level_size + block_size.y - 1) / block_size.y;
    crb::Dim3 grid_size(grid_size_x, grid_size_y);
    // perform the sweep on device
    const std::uint32_t* level_data = spds.GetDeviceLevelVector(level);
    if (RowLaunchFits(level_size, args.angleset_size) and UseRows())
    {
      const auto CountBlocks = [&](unsigned int lanes)
      {
        return gpu_kernel::CountRowBlocks(
          level_size, args.angleset_size, args.groupset_size, lanes);
      };
      const auto tile_width =
        gpu_kernel::SelectRowTileWidth(row_tile_widths_, gpu_kernel::threshold, CountBlocks);
      row_launches_.level(stream,
                          args,
                          level_data,
                          static_cast<unsigned int>(level_size),
                          static_cast<unsigned int>(CountBlocks(tile_width)),
                          tile_width);
      continue;
    }
    launch(stream, args, level_data, static_cast<unsigned int>(level_size), grid_size, block_size);
  }
}

template void AAHDSweepChunk::SweepAngleSet<false>(AngleSet&);
template void AAHDSweepChunk::SweepAngleSet<true>(AngleSet&);

namespace
{

// Launch one level of a fused run on `stream`.
template <std::uint32_t fixed_ndofs, bool time_dependent>
void
LaunchFusedLevel(crb::Stream& stream,
                 const gpu_kernel::Arguments<SweepKind::AAH>& shared_args,
                 const gpu_kernel::AAHD_BatchSlot* level_slots,
                 crb::Dim3 grid,
                 crb::Dim3 block,
                 bool linear_mapping)
{
  crb::KernelLauncher<gpu_kernel::AAHDFusedSweepKernel<fixed_ndofs, time_dependent>>(
    grid, block, 0, stream)
    .launch_checked(shared_args, level_slots, linear_mapping);
}

} // namespace

void
AAHDSweepChunk::SubmitBatchRun(std::size_t lane, const std::vector<AAHD_AngleSet*>& batch)
{
  SubmitFusedBatchRun<false>(lane, batch);
}

template <bool time_dependent>
void
AAHDSweepChunk::SubmitFusedBatchRun(std::size_t lane, const std::vector<AAHD_AngleSet*>& batch)
{
  if (batch.empty())
    return;
  FusedLane& run_lane = lanes_[lane];

  // Build the shared (angle-set-independent) arguments from any one representative angle set.
  // The kernel replaces its per-angle-set fields with each thread's batch-slot values.
  auto* front_fluds = dynamic_cast<AAHD_FLUDS*>(&batch.front()->GetFLUDS());
  gpu_kernel::Arguments<SweepKind::AAH> shared_args(
    problem_, groupset_, *batch.front(), *front_fluds, surface_source_active_);
  gpu_kernel::SetAngularFluxArguments(shared_args,
                                      problem_,
                                      GetAngularFluxStore(),
                                      groupset_.id,
                                      batch.front()->GetAngleIndices().front(),
                                      time_dependent,
                                      include_rhs_time_term_);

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
    host_slots.resize(total_slots);
  }
  const auto& psi = gpu_kernel::AsGpuPsiLocalStorage(destination_psi_);
  for (std::size_t m = 0; m < batch_size; ++m)
  {
    batch[m]->FillBatchSlots(max_depth, batch_size, host_slots.data() + m);
    const auto psi_angleset_offset =
      psi.GetAngleSetOffset(groupset_.id, batch[m]->GetAngleIndices().front());
    for (std::size_t level = 0; level < max_depth; ++level)
      host_slots[level * batch_size + m].psi_angleset_offset = psi_angleset_offset;
  }
  std::vector<unsigned int> max_level_size_per_level(max_depth, 0);
  for (std::size_t level = 0; level < max_depth; ++level)
    for (std::size_t m = 0; m < batch_size; ++m)
      max_level_size_per_level[level] =
        std::max(max_level_size_per_level[level], host_slots[level * batch_size + m].num_cells);
  if (run_lane.device_slots.size() < total_slots)
  {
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
      block_size = GetFixed2DBlock(gpu_kernel::RoundUp(stride_size, warp_size_));
      grid_size = crb::Dim3((stride_size + block_size.x - 1) / block_size.x,
                            (max_level_size + block_size.y - 1) / block_size.y,
                            static_cast<unsigned int>(batch_size));
    }

    auto* level_slots_ptr = device_slots_base + level * batch_size;
    if (RowLaunchFits(max_level_size, max_angleset_size) and UseRows())
    {
      const auto CountSlotBlocks = [&](unsigned int lanes)
      {
        return gpu_kernel::CountRowBlocks(
          max_level_size, max_angleset_size, shared_args.groupset_size, lanes);
      };
      const auto tile_width = gpu_kernel::SelectRowTileWidth(
        row_tile_widths_,
        gpu_kernel::threshold,
        [&](unsigned int lanes) { return batch_size * CountSlotBlocks(lanes); });
      row_launches_.fused_level(run_lane.stream,
                                shared_args,
                                level_slots_ptr,
                                static_cast<unsigned int>(CountSlotBlocks(tile_width)),
                                static_cast<unsigned int>(batch_size),
                                tile_width);
      continue;
    }
    const auto launch =
      gpu_kernel::DispatchFixedDOFs(fixed_ndofs,
                                    []<std::uint32_t n>(gpu_kernel::DOFCount<n>)
                                    { return &LaunchFusedLevel<n, time_dependent>; });
    (launch ? launch : &LaunchFusedLevel<0, time_dependent>)(run_lane.stream,
                                                             shared_args,
                                                             level_slots_ptr,
                                                             grid_size,
                                                             block_size,
                                                             linear_mapping);
  }
  // The members' device-to-host copies follow the last level on the same stream. The caller
  // polls IsLaneIdle instead of waiting.
  for (auto* as : batch)
    as->SubmitCompletionCopies();
}

template void AAHDSweepChunk::SubmitFusedBatchRun<false>(std::size_t,
                                                         const std::vector<AAHD_AngleSet*>&);
template void AAHDSweepChunk::SubmitFusedBatchRun<true>(std::size_t,
                                                        const std::vector<AAHD_AngleSet*>&);

} // namespace opensn
