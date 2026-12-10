// SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/discrete_ordinates_problem.h"
#include "framework/utils/error.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep_chunks/avx_sweep_chunk_utils.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep_chunks/cbc_sweep_chunk_td.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep_chunks/cbc_sweep_kernels.h"
#include "caliper/cali.h"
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
    sweep_impl_td_(&CBCSweepChunkTD::Sweep_Generic)
{
  OpenSnRuntimeErrorIf(problem.UseGPUs(),
                       problem.GetName() + ": Time-dependent calculations do not support GPUs.");

  if (problem.GetOptions().deterministic_sweeps)
    deterministic_psi_ = problem.CreateAngularFluxStorage(groupset.id);

  if ((min_num_cell_dofs_ == max_num_cell_dofs_) and (min_num_cell_dofs_ >= 2) and
      (min_num_cell_dofs_ <= 8))
  {
    switch (min_num_cell_dofs_)
    {
      case 2:
        sweep_impl_td_ = &CBCSweepChunkTD::Sweep_FixedN<2>;
        break;
      case 3:
        sweep_impl_td_ = &CBCSweepChunkTD::Sweep_FixedN<3>;
        break;
      case 4:
        sweep_impl_td_ = &CBCSweepChunkTD::Sweep_FixedN<4>;
        break;
      case 5:
        sweep_impl_td_ = &CBCSweepChunkTD::Sweep_FixedN<5>;
        break;
      case 6:
        sweep_impl_td_ = &CBCSweepChunkTD::Sweep_FixedN<6>;
        break;
      case 7:
        sweep_impl_td_ = &CBCSweepChunkTD::Sweep_FixedN<7>;
        break;
      case 8:
        sweep_impl_td_ = &CBCSweepChunkTD::Sweep_FixedN<8>;
        break;
      default:
        break;
    }
  }

  group_block_size_ = ComputeGroupBlockSize(groupset_.GetNumGroups());
}

void
CBCSweepChunkTD::SetAngleSet(AngleSet& angle_set)
{
  CALI_CXX_MARK_SCOPE("SetAngleSet");

  fluds_ = &dynamic_cast<CBC_FLUDS&>(angle_set.GetFLUDS());
  async_comm_ = &dynamic_cast<CBC_AsynchronousCommunicator&>(*angle_set.GetCommunicator());
}

void
CBCSweepChunkTD::Sweep(AngleSet& angle_set)
{
  (this->*sweep_impl_td_)(angle_set);
}

void
CBCSweepChunkTD::Sweep_Generic(AngleSet& angle_set)
{
  CALI_CXX_MARK_SCOPE("Sweep_Generic");

  CBC_Sweep_Generic<true>(*this, angle_set);
}

template <unsigned int NumNodes>
void
CBCSweepChunkTD::Sweep_FixedN(AngleSet& angle_set)
{
  CALI_CXX_MARK_SCOPE("Sweep_FixedN");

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
  OpenSnInternalErrorIf(not deterministic_psi_,
                        problem_.GetName() + ": Groupset " + std::to_string(groupset_.id) +
                          " cannot rebuild its time-dependent sweep results from the angular flux "
                          "without deterministic_sweeps.");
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
