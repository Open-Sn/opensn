// SPDX-FileCopyrightText: 2025 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#include "modules/linear_boltzmann_solvers/lbs_problem/device/carrier/total_xs_carrier.h"
#include "framework/gpu/device_memory.h"
#include "framework/utils/error.h"
#include <algorithm>
#include <limits>

namespace opensn
{

// NOLINTBEGIN(cppcoreguidelines-pro-type-reinterpret-cast, modernize-use-auto)

TotalXSCarrier::TotalXSCarrier(LBSProblem& lbs_problem) : num_groups_(lbs_problem.GetNumGroups())
{
  DeviceMemoryScope memory_scope(DeviceMemoryCategory::CARRIERS);
  const auto& xs_map = lbs_problem.GetBlockID2XSMap();
  OpenSnLogicalErrorIf(xs_map.size() >
                         std::numeric_limits<std::size_t>::max() / sizeof(double) / num_groups_,
                       "Device total cross section extent overflow.");
  const auto bytes = xs_map.size() * num_groups_ * sizeof(double);
  host_memory_.resize(bytes);
  device_memory_ = crb::DeviceMemory<char>(bytes);
  for (std::size_t index = 0; const auto& [block, xs] : xs_map)
    block_id_to_index_.emplace(static_cast<int>(block), index++);
  revisions_.resize(xs_map.size());
  Upload(lbs_problem);
}

void
TotalXSCarrier::Refresh(const LBSProblem& lbs_problem)
{
  const auto& xs_map = lbs_problem.GetBlockID2XSMap();
  if (not std::ranges::equal(xs_map,
                             revisions_,
                             {},
                             [](const auto& entry) { return entry.second->GetTransferRevision(); }))
    Upload(lbs_problem);
}

void
TotalXSCarrier::Upload(const LBSProblem& lbs_problem)
{
  const auto& xs_map = lbs_problem.GetBlockID2XSMap();
  if (xs_map.empty())
    return;
  auto* data = reinterpret_cast<double*>(host_memory_.data());
  for (const auto& [block, xs] : xs_map)
  {
    const auto& sigma_t = xs->GetSigmaTotal();
    OpenSnInvalidArgumentIf(sigma_t.size() < num_groups_,
                            "Cross sections for block " + std::to_string(block) +
                              " have fewer groups than the device sweep.");
    data = std::copy_n(sigma_t.begin(), num_groups_, data);
  }
  crb::copy(device_memory_, host_memory_, device_memory_.size());
  for (std::size_t index = 0; const auto& [block, xs] : xs_map)
    revisions_[index++] = xs->GetTransferRevision();
}

double*
TotalXSCarrier::GetXSGPUData(int block_id)
{
  return reinterpret_cast<double*>(device_memory_.get()) +
         block_id_to_index_.at(block_id) * num_groups_;
}

// NOLINTEND(cppcoreguidelines-pro-type-reinterpret-cast, modernize-use-auto)

} // namespace opensn
