// SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep_chunks/cbcd_sweep_chunk.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep_chunks/gpu_kernel/main.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep_chunks/gpu_kernel/round_up.h"
#include "modules/linear_boltzmann_solvers/lbs_problem/device/device_vector_mirror.h"
#include "modules/linear_boltzmann_solvers/lbs_problem/device/carrier/mesh_carrier.h"
#include <algorithm>

namespace opensn
{

CBCDSweepChunk::CBCDSweepChunk(DiscreteOrdinatesProblem& problem, LBSGroupset& groupset)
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
  for (auto& as : *(groupset.angle_agg))
  {
    auto* angle_set = dynamic_cast<CBCD_AngleSet*>(as.get());
    auto* fluds = dynamic_cast<CBCD_FLUDS*>(&(angle_set->GetFLUDS()));
    angle_sets_.push_back(angle_set);
    fluds_list_.push_back(fluds);
    streams_list_.push_back(angle_set->GetStream());
    gpu_kernel::Arguments<SweepKind::CBC> args(
      problem_, groupset_, *angle_set, *fluds, surface_source_active_);
    unsigned int stride_size =
      gpu_kernel::RoundUp(static_cast<unsigned int>(args.flud_data.stride_size));
    unsigned int block_size_x = std::min(stride_size, gpu_kernel::threshold);
    unsigned int block_size_y = gpu_kernel::threshold / block_size_x;
    unsigned int grid_size_x = (stride_size + gpu_kernel::threshold - 1) / gpu_kernel::threshold;
    block_sizes_.emplace_back(block_size_x, block_size_y);
    grid_size_x_list_.push_back(grid_size_x);
  }
}

void
CBCDSweepChunk::BeginSweep()
{
  SweepChunk::BeginSweep();
  // CMFD enables internal face currents after the sweep chunk has been built. That
  // replaces the device mesh as well as the outflows. Bind all device pointers at
  // the start of each sweep, before any of its ready-cell batches are launched.
  kernel_args_list_.clear();
  kernel_args_list_.reserve(angle_sets_.size());
  for (std::size_t as = 0; as < angle_sets_.size(); ++as)
  {
    auto& args = kernel_args_list_.emplace_back(
      problem_, groupset_, *angle_sets_[as], *fluds_list_[as], surface_source_active_);
    gpu_kernel::SetAngularFluxArguments(args,
                                        problem_,
                                        GetAngularFluxStore(),
                                        groupset_.id,
                                        angle_sets_[as]->GetAngleIndices().front(),
                                        false,
                                        false);
  }
}

void
CBCDSweepChunk::CopyDestinationPsiToHost()
{
  if (auto* store = GetAngularFluxStore())
    store->CopyToHost(groupset_.id);
}

void
CBCDSweepChunk::Sweep(const std::vector<std::uint32_t>& cell_local_ids, std::size_t angle_set_id)
{
  auto* fluds = fluds_list_[angle_set_id];
  auto& stream = streams_list_[angle_set_id];
  auto& host_cell_local_ids = fluds->GetLocalCellIDs();
  std::copy(cell_local_ids.begin(), cell_local_ids.end(), host_cell_local_ids.begin());
  const auto& args = kernel_args_list_[angle_set_id];
  crb::Dim3 block_size = block_sizes_[angle_set_id];
  auto num_ready_cells = static_cast<unsigned int>(cell_local_ids.size());
  unsigned int grid_size_x = grid_size_x_list_[angle_set_id];
  unsigned int grid_size_y = (num_ready_cells + block_size.y - 1) / block_size.y;
  crb::Dim3 grid_size(grid_size_x, grid_size_y);
  auto* host_cell_local_ids_data = host_cell_local_ids.data();
#if defined(SYCL_LANGUAGE_VERSION) && defined(__INTEL_LLVM_COMPILER)
  stream.synchronize();
#endif
  crb::KernelLauncher<gpu_kernel::SweepKernel<SweepKind::CBC>>(grid_size, block_size, 0, stream)(
    args, host_cell_local_ids_data, num_ready_cells);
}

} // namespace opensn
