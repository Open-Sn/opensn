// SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/psi_storage/gpu_psi_local_storage.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/psi_storage/cpu_psi_local_storage.h"
#include "modules/linear_boltzmann_solvers/lbs_problem/lbs_problem.h"
#include "framework/utils/error.h"
#include "caribou/device.hpp"
#include "caribou/kernel.hpp"
#include <algorithm>
#include <string>

namespace opensn
{

namespace
{
__CRB_GLOBAL_FUNC__ void
CombineBDF2History(
  caribou::Index index, const double* current, double* history, std::size_t size, double weight)
{
  const std::size_t stride = index.get_global_range<0>();
  for (std::size_t i = index.get_global_id<0>(); i < size; i += stride)
    history[i] = (1.0 + weight) * current[i] - weight * history[i];
}
} // namespace

bool
GpuPsiLocalStorage::FormBDF2StartingStateOnDevice(PsiLocalStorage& history,
                                                  std::size_t groupset_id,
                                                  double weight)
{
  auto* gpu_history = dynamic_cast<GpuPsiLocalStorage*>(&history);
  if (not gpu_history or layouts_[groupset_id] != gpu_history->layouts_[groupset_id])
    return false;

  CopyToDeviceIfHostChanged(groupset_id);
  auto* current_values = GetDeviceData(groupset_id);
  auto* history_values = gpu_history->GetDeviceData(groupset_id);
  const auto size = Size(groupset_id);
  auto stream = crb::Stream::get_null_stream();
  if (weight == 0.0)
    crb::copy(history_values, current_values, size, stream);
  else
  {
    history.CopyToDeviceIfHostChanged(groupset_id);
    const auto block_size = crb::get_warp_size();
    const auto grid_size = static_cast<unsigned int>(
      std::min<std::size_t>((size - 1) / block_size + 1, crb::get_max_launch_blocks(block_size)));
    crb::KernelLauncher<CombineBDF2History>(grid_size, block_size, 0, stream)
      .launch_checked(current_values, history_values, size, weight);
  }
  stream.synchronize();
  history.MarkDeviceValuesChanged(groupset_id);
  if (weight != 0.0)
    AdoptFrom(history, groupset_id);
  return true;
}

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
  state_.at(groupset_id).store(CopyState::SYNCHRONIZED, std::memory_order_relaxed);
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
  state_[groupset_id].store(CopyState::SYNCHRONIZED, std::memory_order_relaxed);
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
  state_[groupset_id].store(CopyState::SYNCHRONIZED, std::memory_order_relaxed);
}

void
GpuPsiLocalStorage::AdoptFrom(PsiLocalStorage& scratch, std::size_t groupset_id)
{
  auto* gpu_scratch = dynamic_cast<GpuPsiLocalStorage*>(&scratch);
  if (gpu_scratch == this)
    return;
  if (gpu_scratch == nullptr or not IsAllocated(groupset_id) or
      not scratch.IsAllocated(groupset_id) or
      layouts_.at(groupset_id) != gpu_scratch->layouts_.at(groupset_id) or
      cell_offsets_ != gpu_scratch->cell_offsets_)
  {
    CopyFrom(scratch, groupset_id);
    return;
  }

  std::swap(data_[groupset_id], gpu_scratch->data_[groupset_id]);
  const auto old_state = state_[groupset_id].exchange(
    gpu_scratch->state_[groupset_id].load(std::memory_order_relaxed), std::memory_order_relaxed);
  gpu_scratch->state_[groupset_id].store(old_state, std::memory_order_relaxed);
}

void
GpuPsiLocalStorage::MarkDeviceValuesChanged(std::size_t groupset_id)
{
  if (IsAllocated(groupset_id) and not data_[groupset_id].first.empty())
    state_[groupset_id].store(CopyState::DEVICE_MODIFIED, std::memory_order_release);
}

void
GpuPsiLocalStorage::Download(std::size_t groupset_id) const
{
  auto& [host, device] = data_[groupset_id];
  crb::copy(host, device, host.size());
  state_[groupset_id].store(CopyState::SYNCHRONIZED, std::memory_order_release);
}

void
GpuPsiLocalStorage::CopyToHost(std::size_t groupset_id)
{
  if (not IsAllocated(groupset_id) or data_[groupset_id].first.empty())
    return;
  const std::scoped_lock lock(download_mutex_);
  Download(groupset_id);
}

void
GpuPsiLocalStorage::CopyToDevice(std::size_t groupset_id)
{
  if (LBSProblem::HasIntegratedMemory() or not IsAllocated(groupset_id) or Size(groupset_id) == 0)
    return;
  auto& [host, device] = data_[groupset_id];
  crb::copy(device, host, host.size());
  state_[groupset_id].store(CopyState::SYNCHRONIZED, std::memory_order_relaxed);
}

void
GpuPsiLocalStorage::CopyToDeviceIfHostChanged(std::size_t groupset_id)
{
  if (groupset_id < state_.size() and
      state_[groupset_id].load(std::memory_order_relaxed) == CopyState::HOST_MODIFIED)
    CopyToDevice(groupset_id);
}

double*
GpuPsiLocalStorage::HostData(std::size_t groupset_id)
{
  return CurrentHostData(groupset_id);
}

const double*
GpuPsiLocalStorage::HostData(std::size_t groupset_id) const
{
  return CurrentHostData(groupset_id);
}

double*
GpuPsiLocalStorage::CurrentHostData(std::size_t groupset_id) const
{
  auto& [host, device] = data_.at(groupset_id);
  if (host.empty())
    return device.get();
  if (state_[groupset_id].load(std::memory_order_acquire) == CopyState::DEVICE_MODIFIED)
  {
    const std::scoped_lock lock(download_mutex_);
    if (state_[groupset_id].load(std::memory_order_relaxed) == CopyState::DEVICE_MODIFIED)
      Download(groupset_id);
  }
  return host.data();
}

double*
GpuPsiLocalStorage::HostDataForOverwrite(std::size_t groupset_id)
{
  auto& [host, device] = data_.at(groupset_id);
  return host.empty() ? device.get() : host.data();
}

void
GpuPsiLocalStorage::ResizeGroupsets(std::size_t num_groupsets)
{
  for (std::size_t gs = num_groupsets; gs < data_.size(); ++gs)
    Release(gs);
  data_.resize(num_groupsets);
  allocated_.resize(num_groupsets, false);
  state_.resize(num_groupsets);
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
