// SPDX-FileCopyrightText: 2025 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#pragma once

#include "modules/linear_boltzmann_solvers/lbs_problem/lbs_problem.h"
#include "caribou/main.hpp"
#include <cstdint>
#include <map>
#include <utility>
#include <vector>

namespace opensn
{

/**
 * \brief Object managing the total cross section map on GPU.
 * \details For each block ID, the `num_groups` total cross sections are followed by the
 * `num_groups` inverse velocities (zeros if absent in steady state), and the blocks are
 * stored side by side in device memory. The constructor initializes a map from each block ID to
 * its position.
 */
class TotalXSCarrier
{
public:
  /// Constructor from a fully constructed LBS problem.
  TotalXSCarrier(LBSProblem& lbs_problem);

  /**
   * Update the device data in place before a sweep if any cross section changed. The device
   * addresses held by the mesh stay valid.
   * \param lbs_problem Problem that supplies the cross sections.
   * \throw std::logic_error If the block map size changed without a rebuild.
   * \throw std::runtime_error If a block has fewer groups than the problem or a time-dependent
   *        problem lacks an inverse velocity for every group.
   */
  void Refresh(const LBSProblem& lbs_problem);

  /**
   * Retrieve the pointer to the data of a block ID on GPU: group g's total cross section is entry
   * g and its inverse velocity entry num_groups + g.
   */
  double* GetXSGPUData(int block_id);

  /// Get the number of total cross sections, and of inverse velocities, stored per block.
  std::size_t GetNumGroups() const { return num_groups_; }

private:
  /// Host staging copy of device_memory_.
  caribou::HostVector<double> host_memory_;
  /// Total cross sections and inverse velocities of each block.
  caribou::DeviceMemory<double> device_memory_;

  /// Number of energy groups in the problem.
  const std::size_t num_groups_;
  /// Mapping from mesh block ID to device cross-section table index.
  std::map<int, std::size_t> block_id_to_index_;
  /// Cross-section objects and revisions last copied to the device, in block map order.
  std::vector<std::pair<const MultiGroupXS*, std::uint64_t>> revisions_;
  /**
   * Gather the total cross sections into a contiguous chunk of memory on the host before copying
   * the data to the device.
   * \param lbs_problem Problem that supplies the cross sections.
   * \throw std::runtime_error If a block has fewer groups than the problem or a time-dependent
   *        problem lacks an inverse velocity for every group.
   */
  void Upload(const LBSProblem& lbs_problem);
};

} // namespace opensn
