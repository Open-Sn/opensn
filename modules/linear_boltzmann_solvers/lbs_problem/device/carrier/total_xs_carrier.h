// SPDX-FileCopyrightText: 2025 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#pragma once

#include "caribou/main.hpp"
#include "modules/linear_boltzmann_solvers/lbs_problem/lbs_problem.h"
#include <cstdint>
#include <vector>
#include <map>

namespace opensn
{

/**
 * \brief Object managing the total cross section map on GPU.
 * \details For each block ID, the `num_groups` total cross sections are followed by the
 * `num_groups` inverse velocities (zeros when the cross sections have none), and the blocks are
 * stored side by side in device memory. The constructor initializes a map from each block ID to
 * its position.
 */
class TotalXSCarrier
{
public:
  /// Constructor from a fully constructed LBS problem.
  TotalXSCarrier(LBSProblem& lbs_problem);

  /// Refresh in-place updates without changing the device addresses held by the mesh.
  void Refresh(const LBSProblem& lbs_problem);

  /**
   * Retrieve the pointer to the data of a block ID on GPU: group g's total cross section is entry
   * g and its inverse velocity entry num_groups + g.
   */
  double* GetXSGPUData(int block_id);

  /// Number of total cross sections and inverse velocities stored per block.
  std::size_t GetNumGroups() const { return num_groups_; }

private:
  caribou::HostVector<double> host_memory_;
  caribou::DeviceMemory<double> device_memory_;

  /// Number of energy groups in the problem.
  const std::size_t num_groups_;
  /// Mapping from mesh block ID to device cross-section table index.
  std::map<int, std::size_t> block_id_to_index_;
  /// Total cross-section revisions last copied to the device.
  std::vector<std::uint64_t> revisions_;
  /**
   * Gather the total cross sections into a contiguous chunk of memory on the host before copying
   * the data to the device.
   */
  void Upload(const LBSProblem& lbs_problem);
};

} // namespace opensn
