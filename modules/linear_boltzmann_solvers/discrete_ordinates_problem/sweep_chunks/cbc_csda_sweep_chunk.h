// SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#pragma once

#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep_chunks/cbc_sweep_kernels.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep_chunks/csda_sweep_chunk.h"

namespace opensn
{

/// Host CBC sweep chunk for CSDA problems.
class CBCCSDASweepChunk : public CSDASweepChunk
{
public:
  CBCCSDASweepChunk(DiscreteOrdinatesProblem& problem, LBSGroupset& groupset);

  void SetAngleSet(AngleSet& angle_set) override;

  void Sweep(AngleSet& angle_set) override;

private:
  /// Cell data shared by the problem's host sweep chunks.
  const AAHCellSweepData& cell_data_;
  /// Outflow bank of the problem. The problem keeps this object when it rebuilds the storage.
  const OutflowBank& outflow_bank_;
  CBC_FLUDS* fluds_ = nullptr;
  CBC_AsynchronousCommunicator* async_comm_ = nullptr;
  /// Outgoing face storage of the current cell. The other members of the workspace are not used.
  CBCSweepWorkspace workspace_;
  /// Upwind values on each face of the current cell, for the first direction of the angle set.
  std::vector<CBCIncomingFace> incoming_faces_;
};

} // namespace opensn
