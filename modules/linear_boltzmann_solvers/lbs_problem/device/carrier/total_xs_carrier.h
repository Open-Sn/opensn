// SPDX-FileCopyrightText: 2025 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#pragma once

#include "modules/linear_boltzmann_solvers/lbs_problem/device/carrier/carrier.h"
#include "modules/linear_boltzmann_solvers/lbs_problem/lbs_problem.h"
#include <cstdint>
#include <vector>
#include <map>

namespace opensn
{

/**
 * \brief Object managing the total cross section map on GPU.
 * \details For each block ID, group-wise total cross sections are stored side-by-side in device
 * memory. The constructor initializes a map to record the stride associated with each block ID.
 */
class TotalXSCarrier : public Carrier
{
public:
  /// Constructor from a fully constructed LBS problem.
  TotalXSCarrier(LBSProblem& lbs_problem);

  /// Refresh in-place updates without changing the device addresses held by the mesh.
  void Refresh(const LBSProblem& lbs_problem);

  /// Retrieve the pointer to the total cross section data on GPU for a given block ID.
  double* GetXSGPUData(int block_id);

private:
  const std::size_t num_groups_;
  std::map<int, std::size_t> block_id_to_index_;
  std::vector<std::uint64_t> revisions_;
  /**
   * Gather the total cross sections into a contiguous chunk of memory on the host before copying
   * the data to the device.
   */
  void Upload(const LBSProblem& lbs_problem);
};

} // namespace opensn
