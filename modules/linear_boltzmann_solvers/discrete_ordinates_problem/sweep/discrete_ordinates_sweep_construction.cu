// SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/discrete_ordinates_problem.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep/angle_set/aahd_angle_set.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep/fluds/aahd_fluds.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep_chunks/aahd_sweep_chunk.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep/angle_set/cbcd_angle_set.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep/fluds/cbcd_fluds.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep_chunks/cbcd_sweep_chunk.h"
#include "framework/gpu/device_memory.h"

namespace opensn
{

std::shared_ptr<FLUDS>
DiscreteOrdinatesProblem::CreateAAHD_FLUDS(unsigned int num_groups,
                                           std::size_t num_angles,
                                           const FLUDSCommonData& common_data)
{
  DeviceMemoryScope memory_scope(DeviceMemoryCategory::SWEEP_BANKS);
  return std::make_shared<AAHD_FLUDS>(
    num_groups, num_angles, dynamic_cast<const AAHD_FLUDSCommonData&>(common_data));
}

std::shared_ptr<AngleSet>
DiscreteOrdinatesProblem::CreateAAHD_AngleSet(
  size_t id,
  const LBSGroupset& groupset,
  const SPDS& spds,
  std::shared_ptr<FLUDS>& fluds,
  std::vector<size_t>& angle_indices,
  std::map<uint64_t, std::shared_ptr<SweepBoundary>>& boundaries,
  int maximum_message_size,
  const SweepCommunicator& sweep_communicator) const
{
  DeviceMemoryScope memory_scope(DeviceMemoryCategory::LAUNCH_METADATA);
  return std::make_shared<AAHD_AngleSet>(id,
                                         groupset,
                                         spds,
                                         fluds,
                                         angle_indices,
                                         boundaries,
                                         maximum_message_size,
                                         sweep_communicator,
                                         UseFusedAAO());
}

std::shared_ptr<SweepChunk>
DiscreteOrdinatesProblem::CreateAAHD_SweepChunk(LBSGroupset& groupset)
{
  std::shared_ptr<SweepChunk> chunk;
  {
    DeviceMemoryScope memory_scope(DeviceMemoryCategory::LAUNCH_METADATA);
    chunk = std::make_shared<AAHDSweepChunk>(*this, groupset);
  }
  LogDeviceMemoryCheck("after sweep chunk construction", true);
  return chunk;
}

std::shared_ptr<FLUDS>
DiscreteOrdinatesProblem::CreateCBCD_FLUDS(std::size_t num_groups,
                                           std::size_t num_angles,
                                           const FLUDSCommonData& common_data,
                                           const SpatialDiscretization& sdm)
{
  DeviceMemoryScope memory_scope(DeviceMemoryCategory::SWEEP_BANKS);
  return std::make_shared<CBCD_FLUDS>(
    num_groups, num_angles, dynamic_cast<const CBCD_FLUDSCommonData&>(common_data), sdm);
}

std::shared_ptr<AngleSet>
DiscreteOrdinatesProblem::CreateCBCD_AngleSet(
  size_t id,
  const LBSGroupset& groupset,
  const SPDS& spds,
  std::shared_ptr<FLUDS>& fluds,
  std::vector<size_t>& angle_indices,
  std::map<uint64_t, std::shared_ptr<SweepBoundary>>& boundaries,
  const SweepCommunicator& sweep_communicator)
{
  DeviceMemoryScope memory_scope(DeviceMemoryCategory::LAUNCH_METADATA);
  return std::make_shared<CBCD_AngleSet>(
    id, groupset, spds, fluds, angle_indices, boundaries, sweep_communicator);
}

std::shared_ptr<SweepChunk>
DiscreteOrdinatesProblem::CreateCBCDSweepChunk(LBSGroupset& groupset)
{
  std::shared_ptr<SweepChunk> chunk;
  {
    DeviceMemoryScope memory_scope(DeviceMemoryCategory::LAUNCH_METADATA);
    chunk = std::make_shared<CBCDSweepChunk>(*this, groupset);
  }
  LogDeviceMemoryCheck("after sweep chunk construction", true);
  return chunk;
}

} // namespace opensn
