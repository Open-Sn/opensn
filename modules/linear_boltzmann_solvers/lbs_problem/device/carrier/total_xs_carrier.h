// SPDX-FileCopyrightText: 2025 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#pragma once

#include "modules/linear_boltzmann_solvers/lbs_problem/device/carrier/carrier.h"
#include "modules/linear_boltzmann_solvers/lbs_problem/lbs_problem.h"
#include <cstdint>
#include <limits>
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
class TotalXSCarrier : public Carrier
{
public:
  /// Constructor from a fully constructed LBS problem.
  TotalXSCarrier(LBSProblem& lbs_problem);

  /**
   * Retrieve the pointer to the data of a block ID on GPU: group g's total cross section is entry
   * g and its inverse velocity entry num_groups + g.
   */
  double* GetXSGPUData(int block_id);

  /// Number of groups.
  std::size_t num_groups = std::numeric_limits<std::size_t>::max();
  /// Number of block IDs.
  std::uint32_t num_block_ids = 0;
  /// Map from block ID to flatten index.
  std::map<int, std::uint32_t> block_id_to_index;

protected:
  /// Compute the memory size (in bytes) to allocate on the GPU to copy the cross section data over.
  std::uint64_t ComputeSize(LBSProblem& lbs_problem);
  /**
   * Gather the total cross sections into the host buffer `data` of ComputeSize() bytes before the
   * data is copied to the device.
   */
  void Assemble(char* data, LBSProblem& lbs_problem);
};

} // namespace opensn
