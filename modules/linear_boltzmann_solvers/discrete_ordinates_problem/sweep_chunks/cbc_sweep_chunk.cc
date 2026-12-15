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
               problem.GetPsiNewLocal(),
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
    group_block_size_(ComputeGroupBlockSize(groupset.GetNumGroups())),
    sweep_impl_(min_num_cell_dofs_ == max_num_cell_dofs_ ? SelectSweepKernel(min_num_cell_dofs_)
                                                         : &CBCSweepChunk::Sweep_Unified)
{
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

CBCSweepChunk::SweepFunc
CBCSweepChunk::SelectSweepKernel(unsigned int num_nodes)
{
  return detail::SelectFixedNodeSweepKernel(num_nodes,
                                            &CBCSweepChunk::Sweep_Generic,
                                            []<unsigned int N>
                                            { return &CBCSweepChunk::Sweep_FixedN<N>; });
}

void
CBCSweepChunk::Sweep_Unified(AngleSet& angle_set)
{
  const auto num_nodes = cell_data_.GetCell(cell_->local_id).num_nodes;
  (this->*SelectSweepKernel(num_nodes))(angle_set);
}

void
CBCSweepChunk::Sweep_Generic(AngleSet& angle_set)
{
  CBC_Sweep_Generic<false>(*this, angle_set);
}

} // namespace opensn
