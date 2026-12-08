// SPDX-FileCopyrightText: 2024 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/discrete_ordinates_problem.h"
#include "framework/runtime.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep_chunks/avx_sweep_chunk_utils.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep_chunks/cbc_sweep_chunk.h"

namespace opensn
{

CBCSweepChunk::CBCSweepChunk(DiscreteOrdinatesProblem& problem, LBSGroupset& groupset)
  : SweepChunk(problem.GetPhiNewLocal(),
               problem.GetPsiNewLocal()[groupset.id],
               problem.GetGrid(),
               problem.GetSpatialDiscretization(),
               problem.GetUnitCellMatrices(),
               problem.GetCellTransportViews(),
               problem.GetCellOutflowViews(),
               problem.GetQMomentsLocal(),
               problem.GetFluxMomentLayout().GetGroupBlock(groupset.first_group),
               groupset,
               problem.GetBlockID2XSMap(),
               problem.GetNumMoments(),
               problem.GetMaxCellDOFCount(),
               problem.GetMinCellDOFCount()),
    cell_data_(problem.GetAAHCellSweepData()),
    outflow_bank_(problem.GetOutflowBank()),
    sweep_impl_(&CBCSweepChunk::Sweep_Generic)
{
  if ((min_num_cell_dofs_ == max_num_cell_dofs_) and (min_num_cell_dofs_ >= 2) and
      (min_num_cell_dofs_ <= 8))
  {
    switch (min_num_cell_dofs_)
    {
      case 2:
        sweep_impl_ = &CBCSweepChunk::Sweep_FixedN<2>;
        break;
      case 3:
        sweep_impl_ = &CBCSweepChunk::Sweep_FixedN<3>;
        break;
      case 4:
        sweep_impl_ = &CBCSweepChunk::Sweep_FixedN<4>;
        break;
      case 5:
        sweep_impl_ = &CBCSweepChunk::Sweep_FixedN<5>;
        break;
      case 6:
        sweep_impl_ = &CBCSweepChunk::Sweep_FixedN<6>;
        break;
      case 7:
        sweep_impl_ = &CBCSweepChunk::Sweep_FixedN<7>;
        break;
      case 8:
        sweep_impl_ = &CBCSweepChunk::Sweep_FixedN<8>;
        break;
      default:
        break;
    }
  }

  group_block_size_ = ComputeGroupBlockSize(groupset_.GetNumGroups());
  EnableCompactGroupsetMoments(problem.GetFluxMomentLayout());
  EnableMassWeightedSource(problem.GetMassWeightedSourceStorage(), opensn_num_threads);
}

void
CBCSweepChunk::SetAngleSet(AngleSet& angle_set)
{
  fluds_ = &dynamic_cast<CBC_FLUDS&>(angle_set.GetFLUDS());
  async_comm_ = &dynamic_cast<CBC_AsynchronousCommunicator&>(*angle_set.GetCommunicator());
}

void
CBCSweepChunk::Sweep(AngleSet& angle_set)
{
  (this->*sweep_impl_)(angle_set);
}

void
CBCSweepChunk::Sweep_Generic(AngleSet& angle_set)
{
  CBC_Sweep_Generic<false>(*this, angle_set);
}

} // namespace opensn
