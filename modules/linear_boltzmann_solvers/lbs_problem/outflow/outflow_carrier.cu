// SPDX-FileCopyrightText: 2025 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#include "modules/linear_boltzmann_solvers/lbs_problem/outflow/outflow_carrier.h"
#include "modules/linear_boltzmann_solvers/lbs_problem/lbs_problem.h"
#include "framework/gpu/device_binding.h"
#include "framework/gpu/device_memory.h"
#include "caribou/kernel.hpp"
#include <algorithm>
#include <cassert>
#include <stdexcept>

namespace opensn
{

namespace
{

__CRB_GLOBAL_FUNC__ void
ClearOutflowGroups(crb::Index index,
                   double* outflows,
                   std::size_t count,
                   unsigned int num_groups,
                   unsigned int first_group,
                   unsigned int active_groups)
{
  const auto first = index.get_global_id<0>();
  const auto stride = index.get_global_range<0>();
  for (std::size_t i = first; i < count; i += stride)
    outflows[(i / active_groups) * num_groups + first_group + i % active_groups] = 0.0;
}

} // namespace

OutflowCarrier::OutflowCarrier(LBSProblem& lbs_problem)
  : bank_(lbs_problem.GetOutflowBank()),
    host_outflows_(bank_.GetOutflowData()),
    host_access_(bank_.GetHostAccessCallback())
{
  DeviceMemoryScope memory_scope(DeviceMemoryCategory::OUTFLOW);
  if (lbs_problem.TalliesOutflowOnDevice() and bank_.GetSize() > 0)
    device_outflows_ = crb::DeviceMemory<double>(bank_.GetSize());
}

OutflowCarrier::~OutflowCarrier()
{
  // The bank may already hold a replacement layout with its own callback.
  *host_access_ = {};
}

void
OutflowCarrier::ObserveHost(bool writable)
{
  if (authority_ == Authority::DEVICE)
    CopyFromDevice();
  if (writable)
    authority_ = Authority::HOST;
}

DeviceOutflowSlice
OutflowCarrier::BeginSweep(unsigned int first_group,
                           unsigned int last_group,
                           unsigned int num_groups)
{
  if (first_group > last_group or last_group >= num_groups or
      host_outflows_.size() % num_groups != 0 or
      (not incomplete_groups_.empty() and incomplete_groups_.size() != num_groups))
    throw std::invalid_argument("Invalid device outflow group range or bank size.");
  if (host_outflows_.empty())
    return {};
  if (!*host_access_)
    *host_access_ = [this](bool writable) { ObserveHost(writable); };
  if (incomplete_groups_.empty())
    incomplete_groups_.resize(num_groups);
  const auto active_groups = last_group - first_group + 1;
  if (authority_ == Authority::HOST and active_groups != num_groups)
    CopyToDevice();

  // If this launch or another rank's preparation fails, only this slice can be incomplete.
  std::fill_n(incomplete_groups_.begin() + first_group, active_groups, true);
  authority_ = Authority::DEVICE;
  return {device_outflows_.get(), host_outflows_.size() / num_groups * active_groups};
}

void
OutflowCarrier::ClearOnDevice(DeviceOutflowSlice slice,
                              unsigned int first_group,
                              unsigned int active_groups,
                              unsigned int num_groups)
{
  if (slice.count == 0)
    return;
  auto stream = crb::Stream::get_null_stream();
  if (active_groups == num_groups)
    crb::zero_device_memory(slice.data, slice.count * sizeof(double), stream);
  else
  {
    // Same launch rule as the source kernels: 256 threads per block and a grid-stride loop, so the
    // 65535-block cap only limits the grid.
    constexpr unsigned int block = 256;
    const auto grid = std::min<std::size_t>(1 + (slice.count - 1) / block, 65535);
    crb::KernelLauncher<ClearOutflowGroups>(static_cast<unsigned int>(grid), block, 0, stream)
      .launch_checked(slice.data, slice.count, num_groups, first_group, active_groups);
  }
  stream.synchronize();
}

void
OutflowCarrier::CompleteSweep(unsigned int first_group, unsigned int last_group)
{
  if (incomplete_groups_.empty())
    return;
  assert(first_group <= last_group and last_group < incomplete_groups_.size());
  std::fill_n(incomplete_groups_.begin() + first_group, last_group - first_group + 1, false);
}

void
OutflowCarrier::CopyToDevice()
{
  crb::copy(device_outflows_, host_outflows_, host_outflows_.size());
}

void
OutflowCarrier::CopyFromDevice()
{
  if (std::find(incomplete_groups_.begin(), incomplete_groups_.end(), true) !=
      incomplete_groups_.end())
    throw std::runtime_error("Device outflow tallies are incomplete. Retry the affected sweep.");
  UseBoundDevice();
  crb::copy(host_outflows_, device_outflows_, host_outflows_.size());
  authority_ = Authority::BOTH;
}

std::uint64_t
OutflowCarrier::GetOffset(const std::uint32_t& cell_local_idx, const std::uint32_t& face_idx)
{
  return bank_.GetOffset(cell_local_idx, face_idx);
}

bool
OutflowCarrier::HasOffset(const std::uint32_t& cell_local_idx, const std::uint32_t& face_idx)
{
  return bank_.HasOffset(cell_local_idx, face_idx);
}

} // namespace opensn
