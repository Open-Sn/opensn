// SPDX-FileCopyrightText: 2025 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#include "modules/linear_boltzmann_solvers/lbs_problem/device/carrier/total_xs_carrier.h"
#include "framework/utils/error.h"
#include <algorithm>
#include <limits>

namespace opensn
{

TotalXSCarrier::TotalXSCarrier(LBSProblem& lbs_problem) : num_groups_(lbs_problem.GetNumGroups())
{
  const auto& xs_map = lbs_problem.GetBlockID2XSMap();
  OpenSnLogicalErrorIf(xs_map.size() > std::numeric_limits<std::size_t>::max() /
                                         (2 * sizeof(double)) / num_groups_,
                       "Device total cross section extent overflow.");
  const auto count = xs_map.size() * 2 * num_groups_;
  host_memory_.resize(count);
  device_memory_ = caribou::DeviceMemory<double>(count);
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
  auto* data = host_memory_.data();
  for (const auto& [block, xs] : xs_map)
  {
    const auto& sigma_t = xs->GetSigmaTotal();
    OpenSnInvalidArgumentIf(sigma_t.size() < num_groups_,
                            "Cross sections for block " + std::to_string(block) +
                              " have fewer groups than the device sweep.");
    data = std::copy_n(sigma_t.begin(), num_groups_, data);
    const auto& inv_velocity = xs->GetInverseVelocity();
    if (inv_velocity.size() >= num_groups_)
      data = std::copy_n(inv_velocity.begin(), num_groups_, data);
    else
      data = std::fill_n(data, num_groups_, 0.0);
  }
  caribou::copy(device_memory_, host_memory_, device_memory_.size());
  for (std::size_t index = 0; const auto& [block, xs] : xs_map)
    revisions_[index++] = xs->GetTransferRevision();
}

double*
TotalXSCarrier::GetXSGPUData(int block_id)
{
  return device_memory_.get() + block_id_to_index_.at(block_id) * 2 * num_groups_;
}

} // namespace opensn
