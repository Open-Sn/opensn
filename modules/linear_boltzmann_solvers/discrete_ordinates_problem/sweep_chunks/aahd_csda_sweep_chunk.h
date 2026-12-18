// SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#pragma once

#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep_chunks/aahd_sweep_chunk.h"
#include "caribou/main.hpp"
#include <vector>

namespace crb = caribou;

namespace opensn
{

/**
 * Device AAH sweep chunk for CSDA problems.
 *
 * Each thread sweeps every group of the groupset for one cell and direction, in group order,
 * because a charged group needs the solution of the previous one. A charged group solves the
 * coupled system of its nodal angular fluxes and its cellwise energy slope. This matches the host
 * chunk AAHCSDASweepChunk.
 *
 * The energy slope of a face follows the angular fluxes of each of its nodes in the banks of
 * AAHD_FLUDS and in the storage of the reflecting boundaries, so it takes the same upwind
 * dependencies and the same messages between ranks. The sweep adds the scalar moment of the slope
 * to a device buffer, which EndSweep copies to DiscreteOrdinatesProblem::GetPhiENewLocal.
 */
class AAHDCSDASweepChunk : public AAHDSweepChunk
{
public:
  AAHDCSDASweepChunk(DiscreteOrdinatesProblem& problem, LBSGroupset& groupset);

  /**
   * Prepares the sweep as AAHDSweepChunk does, then copies the CSDA data of the current cross
   * sections to the device and zeroes the slope moments there.
   */
  void BeginSweep() override;

  /// Finishes the sweep as AAHDSweepChunk does, then copies the slope moments to the problem.
  void EndSweep() override;

  void Sweep(AngleSet& angle_set) override;
  void SubmitBatchRun(std::size_t lane, const std::vector<AAHD_AngleSet*>& batch) override;

private:
  /// Host copy of the CSDA data of the groupset (see gpu_kernel::CSDADeviceData).
  std::vector<double> host_csda_data_;
  /// Device copy of the CSDA data of the groupset.
  crb::DeviceMemory<double> device_csda_data_;
  /// Slope moments of the groupset's groups in every local cell, which a sweep adds to.
  crb::DeviceMemory<double> device_phi_e_;
  /// Host copy of the slope moments of the last sweep.
  crb::HostVector<double> host_phi_e_;
};

} // namespace opensn
