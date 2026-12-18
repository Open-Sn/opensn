// SPDX-FileCopyrightText: 2025 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep_chunks/aahd_sweep_chunk.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/psi_storage/gpu_psi_local_storage.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep_chunks/gpu_kernel/main.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep_chunks/gpu_kernel/fused_main.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep_chunks/gpu_kernel/csda.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep_chunks/gpu_kernel/round_up.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/discrete_ordinates_problem.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep/angle_set/aahd_angle_set.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep/fluds/aahd_fluds.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep/spds/aah.h"
#include "modules/linear_boltzmann_solvers/lbs_problem/device/carrier/mesh_carrier.h"
#include "modules/linear_boltzmann_solvers/lbs_problem/device/device_vector_mirror.h"
#include "caliper/cali.h"
#include "caribou/main.hpp"
#include <algorithm>

namespace crb = caribou;

namespace opensn
{

AAHDSweepChunk::AAHDSweepChunk(DiscreteOrdinatesProblem& problem, LBSGroupset& groupset)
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
    problem_(problem)
{
  gpu_kernel::CheckAngularFluxCellOffsets(problem_, destination_psi_);

  // Each idle lane costs only its stream and slot buffers. Without the fused scheduler only one
  // lane is created. Its stream also identifies the device below.
  lanes_.resize(problem.UseFusedAAO() ? problem.GetFusedAAOLanes() : 1);

  // Fused-kernel launch parameters in units of the device's warp (wavefront) size and
  // compute-unit count, so they scale across NVIDIA, AMD, and Intel GPUs.
  const std::size_t warp_size = crb::get_warp_size();
  const auto num_compute_units =
    static_cast<std::size_t>(crb::get_num_compute_units(lanes_.front().stream.get_device()));
  fused_launch_.linear_block_size = static_cast<unsigned int>(2 * warp_size);
  fused_launch_.min_small_level_stride = static_cast<unsigned int>(warp_size / 4);
  fused_launch_.linear_mapping_min_threads = 4 * warp_size * num_compute_units;
}

void
AAHDSweepChunk::Sweep(AngleSet& angle_set)
{
  SweepAngleSet<AAHDKernel::STEADY>(angle_set);
}

void
AAHDSweepChunk::CopyDestinationPsiToHost()
{
  if (auto* store = GetAngularFluxStore())
    store->CopyToHost(groupset_.id);
}

template <AAHDKernel kernel>
void
AAHDSweepChunk::SweepAngleSet(AngleSet& angle_set)
{
  constexpr bool time_dependent = kernel == AAHDKernel::TIME_DEPENDENT;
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
  args.phi_e = csda_.phi_e;
  args.csda_data = csda_.data;
  args.total_xs_base = csda_.total_xs_base;
  // retrieve SPDS levels
  const auto& spds = dynamic_cast<const AAH_SPDS&>(aahd_angle_set.GetSPDS());
  const auto& levelized_spls = spds.GetLevelizedLocalSubgrid();
  // compute block size: a CSDA thread sweeps every group of its direction
  unsigned int stride_size = gpu_kernel::RoundUp(static_cast<unsigned int>(
    kernel == AAHDKernel::CSDA ? args.angleset_size : args.flud_data.stride_size));
  unsigned int block_size_x = std::min(stride_size, gpu_kernel::threshold);
  unsigned int block_size_y = gpu_kernel::threshold / block_size_x;
  crb::Dim3 block_size(block_size_x, block_size_y);
  unsigned int grid_size_x = (stride_size + gpu_kernel::threshold - 1) / gpu_kernel::threshold;
  for (std::uint32_t level = 0; level < levelized_spls.size(); ++level)
  {
    // compute grid size
    std::size_t level_size = levelized_spls[level].size();
    unsigned int grid_size_y = (level_size + block_size_y - 1) / block_size_y;
    crb::Dim3 grid_size(grid_size_x, grid_size_y);
    // perform the sweep on device
    const std::uint32_t* level_data = spds.GetDeviceLevelVector(level);
    if constexpr (kernel == AAHDKernel::CSDA)
      crb::KernelLauncher<gpu_kernel::CSDASweepKernel<0>>(grid_size, block_size, 0, stream)(
        args, level_data, static_cast<unsigned int>(level_size));
    else
      crb::KernelLauncher<gpu_kernel::SweepKernel<SweepKind::AAH, time_dependent>>(
        grid_size, block_size, 0, stream)(args, level_data, static_cast<unsigned int>(level_size));
  }
}

template void AAHDSweepChunk::SweepAngleSet<AAHDKernel::STEADY>(AngleSet&);
template void AAHDSweepChunk::SweepAngleSet<AAHDKernel::TIME_DEPENDENT>(AngleSet&);
template void AAHDSweepChunk::SweepAngleSet<AAHDKernel::CSDA>(AngleSet&);

namespace
{

// Launch one level of a fused run on `stream`.
template <std::uint32_t fixed_ndofs, AAHDKernel kernel>
void
LaunchFusedLevel(crb::Stream& stream,
                 const gpu_kernel::Arguments<SweepKind::AAH>& shared_args,
                 const gpu_kernel::AAHD_BatchSlot* level_slots,
                 crb::Dim3 grid,
                 crb::Dim3 block,
                 bool linear_mapping,
                 double* angular,
                 std::size_t entries)
{
  if constexpr (kernel == AAHDKernel::CSDA)
    crb::KernelLauncher<gpu_kernel::AAHDFusedCSDASweepKernel<fixed_ndofs>>(grid, block, 0, stream)(
      shared_args, level_slots, linear_mapping);
  else
  {
    if constexpr (kernel == AAHDKernel::STEADY and (fixed_ndofs == 4 or fixed_ndofs == 8))
    {
      if (angular != nullptr)
      {
        crb::KernelLauncher<gpu_kernel::AAHDFusedSweepKernel<fixed_ndofs, false, true>>(
          grid, block, 0, stream)(shared_args, level_slots, linear_mapping, angular, entries);
        return;
      }
    }
    crb::KernelLauncher<
      gpu_kernel::AAHDFusedSweepKernel<fixed_ndofs, kernel == AAHDKernel::TIME_DEPENDENT>>(
      grid, block, 0, stream)(shared_args, level_slots, linear_mapping, nullptr, 0);
  }
}

} // namespace

void
AAHDSweepChunk::SubmitBatchRun(std::size_t lane, const std::vector<AAHD_AngleSet*>& batch)
{
  SubmitFusedBatchRun<AAHDKernel::STEADY>(lane, batch);
}

template <AAHDKernel kernel>
void
AAHDSweepChunk::SubmitFusedBatchRun(std::size_t lane, const std::vector<AAHD_AngleSet*>& batch)
{
  constexpr bool time_dependent = kernel == AAHDKernel::TIME_DEPENDENT;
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
  shared_args.phi_e = csda_.phi_e;
  shared_args.csda_data = csda_.data;
  shared_args.total_xs_base = csda_.total_xs_base;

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
  // Threads per cell: one per direction and group, or one per direction for CSDA, whose threads
  // sweep every group.
  const auto stride_size = static_cast<unsigned int>(
    kernel == AAHDKernel::CSDA ? max_angleset_size : max_angleset_size * groupset_.GetNumGroups());

  // Precompute every level's batch-slot data on the host. Then copy the whole run to the device
  // at once on the lane's stream. The levels below then launch back to back with no copy or
  // synchronization between them. The lane is idle, so its buffers can be rewritten.
  const std::size_t total_slots = batch_size * max_depth;
  auto& host_slots = run_lane.host_slots;
  if (host_slots.size() < total_slots)
    host_slots.resize(total_slots);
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
    run_lane.device_slots = crb::DeviceMemory<gpu_kernel::AAHD_BatchSlot>(total_slots);
  crb::copy(run_lane.device_slots, host_slots, total_slots, 0, 0, run_lane.stream);

  // Compile for the cell DOF count when every local cell has the same one.
  const std::uint32_t fixed_ndofs =
    (min_num_cell_dofs_ == max_num_cell_dofs_) ? max_num_cell_dofs_ : 0;

  auto* device_slots_base = run_lane.device_slots.get();
  // A ready subset shares a bounded buffer, first for the directional sources and
  // then for the solved angular fluxes. The stream orders both transforms around
  // the local sweep. Slots on successive spatial levels retain the full batch stride.
  const auto entries = problem_.GetFluxMomentLayout().GetNumLocalNodes() *
                       static_cast<std::size_t>(shared_args.groupset_size);
  auto run_batch = [&](bool separate, const auto& sweep)
  {
    constexpr std::size_t angular_limit = (std::size_t{512} * 1024 * 1024) / sizeof(double);
    if (not separate or entries == 0 or entries > angular_limit)
    {
      sweep(device_slots_base, static_cast<unsigned int>(batch_size), nullptr);
      return;
    }
    const auto capacity = std::min(batch_size, angular_limit / entries);
    if (run_lane.angular.size() < entries * capacity)
      run_lane.angular = crb::DeviceMemory<double>(entries * capacity);
    double* angular = run_lane.angular.get();
    for (std::size_t offset = 0; offset < batch_size; offset += capacity)
    {
      const auto members = static_cast<unsigned int>(std::min(capacity, batch_size - offset));
      const auto* slots = device_slots_base + offset;
      auto transform = [&](auto to_moments)
      {
        constexpr unsigned int block = 128;
        const crb::Dim3 grid(1 + (entries - 1) / block,
                             1 + (members - 1) / gpu_kernel::moment_batch_width);
        crb::KernelLauncher<gpu_kernel::BatchedMomentKernel<decltype(to_moments)::value>>(
          grid, crb::Dim3(block, 1), 0, run_lane.stream)(
          shared_args, slots, members, entries, angular);
      };
      transform(std::false_type{});
      sweep(slots, members, angular);
      transform(std::true_type{});
    }
  };

  if constexpr (kernel == AAHDKernel::CSDA)
  {
    const auto tile = gpu_kernel::CSDATileSize(fixed_ndofs, shared_args.groupset_size);
    const std::size_t tiles = 1 + (shared_args.groupset_size - 1) / tile;
    const std::size_t num_cells = grid_->GetLocalCellCount();
    // Bound the extra storage per lane and the grid-y dimension. Other runs use the
    // full-groupset kernel below.
    constexpr std::size_t max_values = (std::size_t{128} * 1024 * 1024) / sizeof(double);
    if (max_angleset_size == 1 and (fixed_ndofs == 4 or fixed_ndofs == 8) and tiles > 1 and
        tiles <= 65535 and num_cells <= max_values / batch_size / (fixed_ndofs + 1))
    {
      const auto values = batch_size * num_cells * (fixed_ndofs + 1);
      if (run_lane.csda_state.size() < values)
        run_lane.csda_state = crb::DeviceMemory<double>(values);

      run_batch(
        fixed_ndofs == 4,
        [&](const auto* slots, unsigned int members, double* angular)
        {
          // At step d, level L sweeps tile d-L. Both its preceding tile and every
          // upwind level for this tile have finished on this stream. FLUDS reuse
          // is ordered within each group, and different groups use disjoint entries.
          const unsigned int width = fused_launch_.linear_block_size / 2;
          for (std::size_t d = 0; d < max_depth + tiles - 1; ++d)
          {
            const auto last = std::min(d, max_depth - 1);
            const auto first = d + 1 > tiles ? d + 1 - tiles : 0;
            const auto* sizes = max_level_size_per_level.data();
            const auto cells = *std::max_element(sizes + first, sizes + last + 1);
            if (cells == 0)
              continue;
            const crb::Dim3 grid(1 + (cells - 1) / width, last - first + 1, members);
            auto launch = [&](auto fixed_c)
            {
              crb::KernelLauncher<gpu_kernel::PipelinedCSDASweepKernel<decltype(fixed_c)::value>>(
                grid, crb::Dim3(width, 1), 0, run_lane.stream)(shared_args,
                                                               slots + last * batch_size,
                                                               batch_size,
                                                               num_cells,
                                                               static_cast<std::uint32_t>(d - last),
                                                               run_lane.csda_state.get(),
                                                               angular);
            };
            if (fixed_ndofs == 4)
              launch(std::integral_constant<std::uint32_t, 4>{});
            else
              launch(std::integral_constant<std::uint32_t, 8>{});
          }
        });
      for (auto* as : batch)
        as->SubmitCompletionCopies();
      return;
    }
  }

  const bool separate = kernel == AAHDKernel::STEADY and max_angleset_size == 1 and
                        (fixed_ndofs == 4 or fixed_ndofs == 8) and num_moments_ >= 10 and
                        not problem_.GetOptions().deterministic_sweeps;
  run_batch(
    separate,
    [&](const auto* slots, unsigned int members, double* angular)
    {
      for (std::size_t level = 0; level < max_depth; ++level)
      {
        // Large levels use the linear (cell, angle-group) mapping, which leaves no idle lanes.
        // Small levels put the angle-groups on x and the cells on y, which spreads their few
        // threads over more warps for latency hiding, unless a cell has too few angle-groups to
        // fill a useful part of a warp. grid-z is the batch width.
        const unsigned int max_level_size = std::max(max_level_size_per_level[level], 1U);
        const std::size_t level_threads =
          static_cast<std::size_t>(max_level_size) * stride_size * members;
        const bool linear_mapping = level_threads >= fused_launch_.linear_mapping_min_threads or
                                    stride_size < fused_launch_.min_small_level_stride;
        crb::Dim3 block_size;
        crb::Dim3 grid_size;
        if (linear_mapping)
        {
          const unsigned int linear_block_size = fused_launch_.linear_block_size;
          block_size = crb::Dim3(linear_block_size, 1);
          grid_size = crb::Dim3(
            (max_level_size * stride_size + linear_block_size - 1) / linear_block_size, 1, members);
        }
        else
        {
          unsigned int block_size_x =
            std::min(gpu_kernel::RoundUp(stride_size), gpu_kernel::threshold);
          unsigned int block_size_y = gpu_kernel::threshold / block_size_x;
          block_size = crb::Dim3(block_size_x, block_size_y);
          grid_size = crb::Dim3((stride_size + block_size_x - 1) / block_size_x,
                                (max_level_size + block_size_y - 1) / block_size_y,
                                members);
        }

        const auto* level_slots_ptr = slots + level * batch_size;
        auto launch = [&](auto fixed_c)
        {
          LaunchFusedLevel<decltype(fixed_c)::value, kernel>(run_lane.stream,
                                                             shared_args,
                                                             level_slots_ptr,
                                                             grid_size,
                                                             block_size,
                                                             linear_mapping,
                                                             angular,
                                                             entries);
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
    });
  // The members' device-to-host copies follow the last level on the same stream. The caller
  // polls IsLaneIdle instead of waiting.
  for (auto* as : batch)
    as->SubmitCompletionCopies();
}

template void
AAHDSweepChunk::SubmitFusedBatchRun<AAHDKernel::STEADY>(std::size_t,
                                                        const std::vector<AAHD_AngleSet*>&);
template void
AAHDSweepChunk::SubmitFusedBatchRun<AAHDKernel::TIME_DEPENDENT>(std::size_t,
                                                                const std::vector<AAHD_AngleSet*>&);
template void
AAHDSweepChunk::SubmitFusedBatchRun<AAHDKernel::CSDA>(std::size_t,
                                                      const std::vector<AAHD_AngleSet*>&);

} // namespace opensn
