// SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/discrete_ordinates_problem.h"
#include "framework/utils/error.h"
#include "framework/runtime.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep_chunks/avx_sweep_chunk_utils.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep_chunks/cbc_sweep_chunk_td.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep_chunks/cbc_sweep_kernels.h"
#include <stdexcept>

namespace opensn
{

CBCSweepChunkTD::CBCSweepChunkTD(DiscreteOrdinatesProblem& problem, LBSGroupset& groupset)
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
    problem_(problem),
    psi_old_(AsCpuPsiLocalStorage(destination_psi_)),
    cell_data_(problem.GetAAHCellSweepData()),
    outflow_bank_(problem.GetOutflowBank()),
    sweep_impl_td_(min_num_cell_dofs_ == max_num_cell_dofs_ ? SelectSweepKernel(min_num_cell_dofs_)
                                                            : &CBCSweepChunkTD::Sweep_Unified)
{
  if (problem.UseGPUs())
    throw std::runtime_error("Time-dependent calculations do not yet support GPUs.\n");

  if (problem.GetOptions().deterministic_sweeps)
    deterministic_psi_ = problem.CreateAngularFluxStorage(groupset.id);

  group_block_size_ = ComputeGroupBlockSize(groupset_.GetNumGroups());
  EnableCompactGroupsetMoments(problem.GetFluxMomentLayout());
  EnableMassWeightedSource(problem.GetMassWeightedSourceStorage(), opensn_num_threads);
}

void
CBCSweepChunkTD::SetAngleSet(AngleSet& angle_set)
{
  fluds_ = &dynamic_cast<CBC_FLUDS&>(angle_set.GetFLUDS());
  async_comm_ = &dynamic_cast<CBC_AsynchronousCommunicator&>(*angle_set.GetCommunicator());
}

void
CBCSweepChunkTD::Sweep(AngleSet& angle_set)
{
  (this->*sweep_impl_td_)(angle_set);
}

CBCSweepChunkTD::SweepFunc
CBCSweepChunkTD::SelectSweepKernel(unsigned int num_nodes)
{
  return detail::SelectFixedNodeSweepKernel(num_nodes,
                                            &CBCSweepChunkTD::Sweep_Generic,
                                            []<unsigned int N>
                                            { return &CBCSweepChunkTD::Sweep_FixedN<N>; });
}

void
CBCSweepChunkTD::Sweep_Unified(AngleSet& angle_set)
{
  const auto num_nodes = cell_data_.GetCell(cell_->local_id).num_nodes;
  (this->*SelectSweepKernel(num_nodes))(angle_set);
}

void
CBCSweepChunkTD::Sweep_Generic(AngleSet& angle_set)
{
  CBC_Sweep_Generic<true>(*this, angle_set);
}

template <unsigned int NumNodes>
void
CBCSweepChunkTD::Sweep_FixedN(AngleSet& angle_set)
{
  CBC_Sweep_FixedN<NumNodes, true>(*this, angle_set);
}

template void CBCSweepChunkTD::Sweep_FixedN<2>(AngleSet&);
template void CBCSweepChunkTD::Sweep_FixedN<3>(AngleSet&);
template void CBCSweepChunkTD::Sweep_FixedN<4>(AngleSet&);
template void CBCSweepChunkTD::Sweep_FixedN<5>(AngleSet&);
template void CBCSweepChunkTD::Sweep_FixedN<6>(AngleSet&);
template void CBCSweepChunkTD::Sweep_FixedN<7>(AngleSet&);
template void CBCSweepChunkTD::Sweep_FixedN<8>(AngleSet&);

void
CBCSweepChunkTD::SetDestinationsFromAngularFlux(const AngleAggregation& angle_agg)
{
  OpenSnLogicalErrorIf(
    not deterministic_psi_,
    "Rebuilding time-dependent sweep destinations requires deterministic sweeps.");
  ComputeTimeDependentDestinationsFromAngularFlux(
    angle_agg, *deterministic_psi_, psi_old_, problem_.GetTheta());
  if (advance_angular_flux_)
    destination_psi_.CopyFrom(*deterministic_psi_, groupset_.id);
}

PsiLocalStorage*
CBCSweepChunkTD::GetAngularFluxStore()
{
  if (deterministic_psi_)
    return deterministic_psi_.get();
  return advance_angular_flux_ ? &destination_psi_ : nullptr;
}

} // namespace opensn
