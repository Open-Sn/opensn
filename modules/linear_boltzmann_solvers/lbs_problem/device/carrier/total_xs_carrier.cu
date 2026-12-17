// SPDX-FileCopyrightText: 2025 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#include "modules/linear_boltzmann_solvers/lbs_problem/device/carrier/total_xs_carrier.h"
#include "modules/linear_boltzmann_solvers/lbs_problem/lbs_structs.h"
#include <algorithm>
#include <stdexcept>
#include <string>

namespace opensn
{

// NOLINTBEGIN(cppcoreguidelines-pro-type-reinterpret-cast, modernize-use-auto)

TotalXSCarrier::TotalXSCarrier(LBSProblem& lbs_problem)
{
  std::uint64_t size = ComputeSize(lbs_problem);
  host_memory_.reserve(size);
  host_memory_.resize(size);
  device_memory_ = crb::DeviceMemory<char>(size);
  revisions_.resize(num_block_ids);
  Assemble(lbs_problem);
}

void
TotalXSCarrier::Refresh(LBSProblem& lbs_problem)
{
  if (lbs_problem.GetBlockID2XSMap().size() != revisions_.size())
    throw std::logic_error("GPU total cross sections: the block map changed without a rebuild.");
  // Replacing the block map rebuilds the carrier. In-place changes keep its block order.
  if (not std::ranges::equal(lbs_problem.GetBlockID2XSMap(),
                             revisions_,
                             {},
                             [](const auto& entry)
                             {
                               return std::pair<const MultiGroupXS*, std::uint64_t>{
                                 entry.second.get(), entry.second->GetRevision()};
                             }))
    Assemble(lbs_problem);
}

std::uint64_t
TotalXSCarrier::ComputeSize(LBSProblem& lbs_problem)
{
  std::uint64_t alloc_size = 0;
  const BlockID2XSMap& xs_map = lbs_problem.GetBlockID2XSMap();
  // check if all cross sections have the same number of group
  for (const auto& [block_id, xs] : xs_map)
  {
    if (num_groups == std::numeric_limits<size_t>::max())
    {
      num_groups = xs->GetNumGroups();
    }
    else if (num_groups != xs->GetNumGroups())
    {
      throw std::runtime_error(
        "GPU total cross sections: the number of groups differs between blocks.");
    }
  }
  // compute size
  num_block_ids = static_cast<std::uint32_t>(xs_map.size());
  // Total cross sections and inverse velocities.
  alloc_size += 2 * static_cast<std::uint64_t>(num_block_ids) * num_groups * sizeof(double);
  return alloc_size;
}

void
TotalXSCarrier::Assemble(LBSProblem& lbs_problem)
{
  char* data = reinterpret_cast<char*>(host_memory_.data());
  const BlockID2XSMap& xs_map = lbs_problem.GetBlockID2XSMap();
  // copy total cross section data
  for (std::uint64_t index = 0; const auto& [block_id, xs] : xs_map)
  {
    block_id_to_index[static_cast<int>(block_id)] = static_cast<std::uint32_t>(index++);
    double* total_xs_data = reinterpret_cast<double*>(data);
    const std::vector<double>& sigma_total = xs->GetSigmaTotal();
    if (sigma_total.size() != num_groups)
      throw std::runtime_error(
        "GPU total cross sections: the number of groups changed in place for block " +
        std::to_string(block_id) + ".");
    std::copy(sigma_total.begin(), sigma_total.end(), total_xs_data);
    double* inv_velocity_data = total_xs_data + num_groups;
    const std::vector<double>& inv_velocity = xs->GetInverseVelocity();
    if (lbs_problem.IsTimeDependent() and inv_velocity.size() != num_groups)
      throw std::runtime_error("GPU total cross sections: time-dependent sweeps require an inverse "
                               "velocity for every group in block " +
                               std::to_string(block_id) + ".");
    if (inv_velocity.size() == num_groups)
      std::copy(inv_velocity.begin(), inv_velocity.end(), inv_velocity_data);
    else
      std::fill(inv_velocity_data, inv_velocity_data + num_groups, 0.0);
    data = reinterpret_cast<char*>(inv_velocity_data + num_groups);
  }
  // MeshCarrier stores pointers into this allocation. Publish revisions only after the copy.
  crb::copy(device_memory_, host_memory_, host_memory_.size());
  for (std::size_t index = 0; const auto& [block_id, xs] : xs_map)
    revisions_[index++] = {xs.get(), xs->GetRevision()};
}

double*
TotalXSCarrier::GetXSGPUData(int block_id)
{
  char* gpu_data = device_memory_.get();
  return reinterpret_cast<double*>(gpu_data) +
         static_cast<std::size_t>(block_id_to_index[block_id]) * 2 * num_groups;
}

// NOLINTEND(cppcoreguidelines-pro-type-reinterpret-cast, modernize-use-auto)

} // namespace opensn
