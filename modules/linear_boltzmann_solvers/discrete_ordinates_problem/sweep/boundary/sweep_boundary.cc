// SPDX-FileCopyrightText: 2024 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep/boundary/sweep_boundary.h"
#include "modules/linear_boltzmann_solvers/lbs_problem/groupset/lbs_groupset.h"
#include "framework/logging/log.h"
#include "framework/runtime.h"
#include "framework/utils/error.h"

namespace opensn
{

double*
SweepBoundary::PsiIncoming(std::uint32_t cell_local_id,
                           unsigned int face_num,
                           unsigned int fi,
                           unsigned int angle_num,
                           int groupset_id,
                           unsigned int group_idx)
{
  OpenSnRuntimeError("Sweep boundary: This boundary type stores no incoming angular flux.");
  return nullptr;
}

double*
SweepBoundary::PsiOutgoing(uint64_t cell_local_id,
                           unsigned int face_num,
                           unsigned int fi,
                           unsigned int angle_num,
                           int groupset_id)
{
  OpenSnRuntimeError("Sweep boundary: This boundary type stores no outgoing angular flux.");
  return nullptr;
}

} // namespace opensn
