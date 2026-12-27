// SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#pragma once

#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep_chunks/csda_sweep_chunk.h"

namespace opensn
{

/// Host AAH sweep chunk for CSDA problems.
class AAHCSDASweepChunk : public CSDASweepChunk
{
public:
  using CSDASweepChunk::CSDASweepChunk;

  void Sweep(AngleSet& angle_set) override;
};

} // namespace opensn
