// SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/psi_storage/gpu_psi_local_storage.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/psi_storage/cpu_psi_local_storage.h"
#include "modules/linear_boltzmann_solvers/lbs_problem/lbs_problem.h"
#include <algorithm>

namespace opensn
{

void
GpuPsiLocalStorage::Allocate(std::size_t groupset_id)
{
  if (IsAllocated(groupset_id))
    return;
  const auto size = Size(groupset_id);
  auto& [host, device] = data_.at(groupset_id);
  if (size > 0)
  {
    // The allocation zero-fills the device memory on the null stream.
    device = crb::DeviceMemory<double>(size);
    crb::Stream::get_null_stream().synchronize();
    if (not LBSProblem::HasIntegratedMemory())
      host = crb::HostVector<double>(size, 0.0);
  }
  allocated_.at(groupset_id) = true;
  host_changed_.at(groupset_id) = false;
}

void
GpuPsiLocalStorage::Release(std::size_t groupset_id)
{
  if (groupset_id >= data_.size())
    return;
  auto& [host, device] = data_[groupset_id];
  crb::HostVector<double>().swap(host);
  device.reset();
  allocated_[groupset_id] = false;
  host_changed_[groupset_id] = false;
}

void
GpuPsiLocalStorage::Zero(std::size_t groupset_id)
{
  if (not IsAllocated(groupset_id) or Size(groupset_id) == 0)
    return;
  auto& [host, device] = data_[groupset_id];
  std::fill(host.begin(), host.end(), 0.0);
  device.zero_fill();
  crb::Stream::get_null_stream().synchronize();
  host_changed_[groupset_id] = false;
}

void
GpuPsiLocalStorage::CopyToHost(std::size_t groupset_id)
{
  if (LBSProblem::HasIntegratedMemory() or not IsAllocated(groupset_id) or Size(groupset_id) == 0)
    return;
  auto& [host, device] = data_[groupset_id];
  crb::copy(host, device, host.size());
  host_changed_[groupset_id] = false;
}

void
GpuPsiLocalStorage::CopyToDevice(std::size_t groupset_id)
{
  if (LBSProblem::HasIntegratedMemory() or not IsAllocated(groupset_id) or Size(groupset_id) == 0)
    return;
  auto& [host, device] = data_[groupset_id];
  crb::copy(device, host, host.size());
  host_changed_[groupset_id] = false;
}

void
GpuPsiLocalStorage::CopyToDeviceIfHostChanged(std::size_t groupset_id)
{
  if (groupset_id < host_changed_.size() and host_changed_[groupset_id])
    CopyToDevice(groupset_id);
}

double*
GpuPsiLocalStorage::HostData(std::size_t groupset_id)
{
  auto& [host, device] = data_.at(groupset_id);
  return LBSProblem::HasIntegratedMemory() ? device.get() : host.data();
}

const double*
GpuPsiLocalStorage::HostData(std::size_t groupset_id) const
{
  const auto& [host, device] = data_.at(groupset_id);
  return LBSProblem::HasIntegratedMemory() ? device.get() : host.data();
}

void
GpuPsiLocalStorage::ResizeGroupsets(std::size_t num_groupsets)
{
  for (std::size_t gs = num_groupsets; gs < data_.size(); ++gs)
    Release(gs);
  data_.resize(num_groupsets);
  allocated_.resize(num_groupsets, false);
  host_changed_.resize(num_groupsets, false);
}

void
GpuPsiLocalStorage::BuildDerivedMaps()
{
  angleset_offsets_.assign(layouts_.size(), {});
  angleset_strides_.assign(layouts_.size(), {});
  for (std::size_t gs = 0; gs < layouts_.size(); ++gs)
  {
    const auto& layout = layouts_[gs];
    auto& offsets = angleset_offsets_[gs];
    auto& strides = angleset_strides_[gs];
    offsets.assign(angle_offsets_[gs].size(), 0);
    strides.assign(angle_offsets_[gs].size(), 0);
    std::uint64_t num_previous = 0;
    for (const auto& angle_set : layout.angle_sets)
    {
      for (const auto direction : angle_set)
      {
        offsets[direction] = num_previous * layout.num_groups;
        strides[direction] = angle_set.size() * layout.num_groups;
      }
      num_previous += angle_set.size();
    }
  }
}

bool
GpuPsiLocalStorage::HasSameLayoutAs(const PsiLocalStorage& other) const
{
  return dynamic_cast<const GpuPsiLocalStorage*>(&other) != nullptr;
}

std::unique_ptr<PsiLocalStorage>
MakePsiLocalStorage(bool use_gpus)
{
  if (use_gpus)
    return std::make_unique<GpuPsiLocalStorage>();
  return std::make_unique<CpuPsiLocalStorage>();
}

} // namespace opensn
