// SPDX-FileCopyrightText: 2025 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#include "framework/utils/error.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/discrete_ordinates_problem.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep_chunks/aah_sweep_chunk_td.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep_chunks/aah_sweep_kernels.h"
#include "framework/mesh/mesh/mesh.h"
#include "framework/runtime.h"
#include <stdexcept>

namespace opensn
{

AAHSweepChunkTD::AAHSweepChunkTD(DiscreteOrdinatesProblem& problem, LBSGroupset& groupset)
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
    psi_old_(AsCpuPsiLocalStorage(destination_psi_))
{
  if (problem.UseGPUs())
    throw std::runtime_error("Time-dependent calculations do not yet support GPUs.\n");

  if (problem.GetOptions().deterministic_sweeps)
    deterministic_psi_ = problem.CreateAngularFluxStorage(groupset.id);

  if (min_num_cell_dofs_ == max_num_cell_dofs_ and min_num_cell_dofs_ >= 2 and
      min_num_cell_dofs_ <= 8)
  {
    use_fixed_n_ = true;
    fixed_num_nodes_ = min_num_cell_dofs_;
    cell_data_ = &problem.GetAAHCellSweepData();
    EnableCompactGroupsetMoments(problem.GetFluxMomentLayout());
  }

  group_block_size_ = ComputeGroupBlockSize(groupset_.GetNumGroups());
  EnableMassWeightedSource(problem.GetMassWeightedSourceStorage(), opensn_num_threads);
}

void
AAHSweepChunkTD::Sweep(AngleSet& angle_set)
{
  if (use_fixed_n_)
  {
    switch (fixed_num_nodes_)
    {
      case 2:
        Sweep_FixedN<2>(angle_set);
        break;
      case 3:
        Sweep_FixedN<3>(angle_set);
        break;
      case 4:
        Sweep_FixedN<4>(angle_set);
        break;
      case 5:
        Sweep_FixedN<5>(angle_set);
        break;
      case 6:
        Sweep_FixedN<6>(angle_set);
        break;
      case 7:
        Sweep_FixedN<7>(angle_set);
        break;
      case 8:
        Sweep_FixedN<8>(angle_set);
        break;
      default:
        Sweep_Generic(angle_set);
        break;
    }
  }
  else
  {
    Sweep_Generic(angle_set);
  }
}

void
AAHSweepChunkTD::Sweep_Generic(AngleSet& angle_set)
{
  auto* psi_store = GetAngularFluxStore();
  AAHSweepData data{grid_,
                    discretization_,
                    unit_cell_matrices_,
                    cell_transport_views_,
                    cell_outflow_views_,
                    source_moments_,
                    groupset_,
                    xs_,
                    num_moments_,
                    max_num_cell_dofs_,
                    min_num_cell_dofs_,
                    psi_store != nullptr,
                    destination_phi_,
                    AsCpuPsiLocalStorage(psi_store != nullptr ? *psi_store : destination_psi_),
                    surface_source_active_,
                    include_rhs_time_term_,
                    problem_,
                    &psi_old_,
                    group_block_size_,
                    nullptr,
                    {},
                    GetMassWeightedSource()};

  AAH_Sweep_Generic<true>(data, angle_set);
}

template <int NumNodes>
void
AAHSweepChunkTD::Sweep_FixedN(AngleSet& angle_set)
{
  auto* psi_store = GetAngularFluxStore();
  AAHSweepData data{grid_,
                    discretization_,
                    unit_cell_matrices_,
                    cell_transport_views_,
                    cell_outflow_views_,
                    source_moments_,
                    groupset_,
                    xs_,
                    num_moments_,
                    max_num_cell_dofs_,
                    min_num_cell_dofs_,
                    psi_store != nullptr,
                    destination_phi_,
                    AsCpuPsiLocalStorage(psi_store != nullptr ? *psi_store : destination_psi_),
                    surface_source_active_,
                    include_rhs_time_term_,
                    problem_,
                    &psi_old_,
                    group_block_size_,
                    cell_data_,
                    GetGroupsetMoments(),
                    GetMassWeightedSource()};

  AAH_Sweep_FixedN<NumNodes, true>(data, angle_set);
}

template void AAHSweepChunkTD::Sweep_FixedN<2>(AngleSet&);
template void AAHSweepChunkTD::Sweep_FixedN<3>(AngleSet&);
template void AAHSweepChunkTD::Sweep_FixedN<4>(AngleSet&);
template void AAHSweepChunkTD::Sweep_FixedN<5>(AngleSet&);
template void AAHSweepChunkTD::Sweep_FixedN<6>(AngleSet&);
template void AAHSweepChunkTD::Sweep_FixedN<7>(AngleSet&);
template void AAHSweepChunkTD::Sweep_FixedN<8>(AngleSet&);

AAHSweepChunkTD::~AAHSweepChunkTD() = default;

void
AAHSweepChunkTD::SetDestinationsFromAngularFlux(const AngleAggregation& angle_agg)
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
AAHSweepChunkTD::GetAngularFluxStore()
{
  if (deterministic_psi_)
    return deterministic_psi_.get();
  return advance_angular_flux_ ? &destination_psi_ : nullptr;
}

} // namespace opensn
