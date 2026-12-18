// SPDX-FileCopyrightText: 2024 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep_chunks/aah_sweep_chunk.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep_chunks/aah_sweep_kernels.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep/fluds/aah_fluds.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/discrete_ordinates_problem.h"
#include "framework/mesh/mesh/mesh.h"

#include "framework/logging/log.h"
#include "framework/runtime.h"

namespace opensn
{

AAHSweepChunk::AAHSweepChunk(DiscreteOrdinatesProblem& problem, LBSGroupset& groupset)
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
    cell_data_(problem.GetAAHCellSweepData()),
    sweep_impl_(&AAHSweepChunk::Sweep_Generic)
{
  if (min_num_cell_dofs_ == max_num_cell_dofs_)
    sweep_impl_ = detail::SelectFixedNodeSweepKernel(min_num_cell_dofs_,
                                                     &AAHSweepChunk::Sweep_Generic,
                                                     []<unsigned int N>
                                                     { return &AAHSweepChunk::Sweep_FixedN<N>; });
  group_block_size_ = ComputeGroupBlockSize(groupset_.GetNumGroups());
  EnableCompactGroupsetMoments(problem.GetFluxMomentLayout());
  EnableMassWeightedSource(problem.GetMassWeightedSourceStorage(), opensn_num_threads);
}

void
AAHSweepChunk::Sweep(AngleSet& angle_set)
{
  (this->*sweep_impl_)(angle_set);
}

void
AAHSweepChunk::Sweep_Generic(AngleSet& angle_set)
{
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
                    SaveAngularFluxEnabled(),
                    destination_phi_,
                    AsCpuPsiLocalStorage(destination_psi_),
                    surface_source_active_,
                    include_rhs_time_term_,
                    problem_,
                    nullptr,
                    group_block_size_,
                    &cell_data_,
                    GetGroupsetMoments(),
                    GetMassWeightedSource()};

  AAH_Sweep_Unified(data, angle_set);
}

} // namespace opensn
