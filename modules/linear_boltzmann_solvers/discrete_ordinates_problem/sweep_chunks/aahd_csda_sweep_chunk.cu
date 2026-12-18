// SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep_chunks/aahd_csda_sweep_chunk.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep_chunks/csda_sweep_helper.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep_chunks/gpu_kernel/csda.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/csda_utils.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/discrete_ordinates_problem.h"
#include "modules/linear_boltzmann_solvers/lbs_problem/device/carrier/total_xs_carrier.h"
#include "framework/materials/multi_group_xs/multi_group_xs.h"
#include "framework/utils/error.h"
#include <algorithm>

namespace opensn
{

AAHDCSDASweepChunk::AAHDCSDASweepChunk(DiscreteOrdinatesProblem& problem, LBSGroupset& groupset)
  : AAHDSweepChunk(problem, groupset)
{
  const std::size_t gs_size = groupset_.GetNumGroups();
  const std::size_t num_blocks = problem_.GetBlockID2XSMap().size();
  host_csda_data_.assign(num_blocks * gpu_kernel::CSDADeviceData::num_values * gs_size, 0.0);
  device_csda_data_ = crb::DeviceMemory<double>(host_csda_data_.size());

  const std::size_t num_slopes = grid_->GetLocalCellCount() * gs_size;
  host_phi_e_ = crb::HostVector<double>(num_slopes, 0.0);
  device_phi_e_ = crb::DeviceMemory<double>(num_slopes);
}

void
AAHDCSDASweepChunk::BeginSweep()
{
  AAHDSweepChunk::BeginSweep();

  // The cross sections can change between sweeps, so the CSDA data follow the current ones.
  using Data = gpu_kernel::CSDADeviceData;
  const auto* total_xs = problem_.GetTotalXSCarrier();
  OpenSnLogicalErrorIf(total_xs == nullptr, "Device sweeps require the total cross sections.");
  const auto num_groups = problem_.GetNumGroups();
  const std::size_t gs_size = groupset_.GetNumGroups();
  const std::size_t gs_gi = groupset_.first_group;
  const auto energy = MultiGroupXS::ResolveEnergyGroupStructure(xs_, num_groups);
  std::vector<bool> charged(num_groups, false);
  for (const auto& [begin, end] : FindCSDAProblemChargedGroupRanges(xs_, num_groups))
    for (auto g = begin; g < end; ++g)
      charged[g] = true;

  OpenSnLogicalErrorIf(
    host_csda_data_.size() != xs_.size() * Data::num_values * gs_size,
    "The number of cross sections changed after the CSDA sweep chunk was built.");
  int first_block_id = 0;
  for (const auto& [block_id, xs] : xs_)
  {
    const std::size_t block = total_xs->block_id_to_index.at(static_cast<int>(block_id));
    if (block == 0)
      first_block_id = static_cast<int>(block_id);
    const auto csda_data = MakeCSDAMaterialData(*xs, energy);
    double* data = &host_csda_data_[block * Data::num_values * gs_size];
    for (std::size_t g = 0; g < gs_size; ++g)
    {
      const bool active = IsCSDAActive(csda_data, gs_gi + g);
      data[Data::stopping_power * gs_size + g] =
        active ? (*csda_data.stopping_power)[gs_gi + g] : 0.0;
      data[Data::energy_width * gs_size + g] = active ? (*csda_data.delta_e)[gs_gi + g] : 1.0;
      double kind = Data::neutral;
      if (charged[gs_gi + g])
        kind = (g > 0 and HasCSDAInflow(csda_data, gs_gi + g)) ? Data::charged_with_inflow
                                                               : Data::charged;
      data[Data::kind * gs_size + g] = kind;
    }
  }
  if (not host_csda_data_.empty())
    crb::copy(device_csda_data_, host_csda_data_, host_csda_data_.size());

  // A sweep adds to the slope moments, which start at zero.
  if (device_phi_e_.size() > 0)
    crb::impl::memset_device(device_phi_e_.get(), device_phi_e_.size());

  csda_.phi_e = device_phi_e_.get();
  csda_.data = device_csda_data_.get();
  csda_.total_xs_base =
    xs_.empty() ? nullptr : problem_.GetTotalXSCarrier()->GetXSGPUData(first_block_id);
}

void
AAHDCSDASweepChunk::EndSweep()
{
  AAHDSweepChunk::EndSweep();

  // Every stream of the sweep has completed.
  if (host_phi_e_.empty())
    return;
  crb::copy(host_phi_e_, device_phi_e_, host_phi_e_.size());
  auto& phi_e = problem_.GetPhiENewLocal();
  const std::size_t num_groups = problem_.GetNumGroups();
  const std::size_t gs_size = groupset_.GetNumGroups();
  const std::size_t gs_gi = groupset_.first_group;
  const std::size_t num_cells = grid_->GetLocalCellCount();
  for (std::size_t c = 0; c < num_cells; ++c)
    std::copy_n(&host_phi_e_[c * gs_size], gs_size, &phi_e[c * num_groups + gs_gi]);
}

void
AAHDCSDASweepChunk::Sweep(AngleSet& angle_set)
{
  SweepAngleSet<AAHDKernel::CSDA>(angle_set);
}

void
AAHDCSDASweepChunk::SubmitBatchRun(std::size_t lane, const std::vector<AAHD_AngleSet*>& batch)
{
  SubmitFusedBatchRun<AAHDKernel::CSDA>(lane, batch);
}

} // namespace opensn
