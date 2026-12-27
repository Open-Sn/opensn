// SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep_chunks/csda_sweep_chunk.h"

namespace opensn
{

CSDASweepChunk::CSDASweepChunk(DiscreteOrdinatesProblem& problem, LBSGroupset& groupset)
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
    destination_phi_e_(problem.GetPhiENewLocal()),
    energy_(MultiGroupXS::ResolveEnergyGroupStructure(xs_, problem.GetNumGroups())),
    charged_groups_(problem.GetNumGroups(), false),
    Amat_(max_num_cell_dofs_, max_num_cell_dofs_),
    Atemp_(max_num_cell_dofs_, max_num_cell_dofs_),
    Aext_(max_num_cell_dofs_ + 1, max_num_cell_dofs_ + 1),
    b_(groupset.GetNumGroups(), Vector<double>(max_num_cell_dofs_, 0.0)),
    b_ext_(max_num_cell_dofs_ + 1, 0.0),
    nodal_source_(static_cast<size_t>(max_num_cell_dofs_) * groupset.GetNumGroups()),
    psiE_gsg_(groupset.GetNumGroups(), 0.0)
{
  for (const auto& [begin, end] : FindCSDAProblemChargedGroupRanges(xs_, problem.GetNumGroups()))
    for (auto g = begin; g < end; ++g)
      charged_groups_[g] = true;
  if (problem.GetOptions().deterministic_sweeps)
    psi_e_.assign(grid_->GetLocalCellCount() * groupset.quadrature->GetNumAngles() *
                    groupset.GetNumGroups(),
                  0.0);
}

void
CSDASweepChunk::ZeroDestinationPhi()
{
  SweepChunk::ZeroDestinationPhi();

  const auto gsi = groupset_.first_group;
  const auto gss = groupset_.GetNumGroups();
  const auto total_num_groups = problem_.GetNumGroups();

  for (const auto& cell : grid_->GetLocalCells())
  {
    const auto mapping = cell->local_id * static_cast<size_t>(total_num_groups) + gsi;
    for (unsigned int g = 0; g < gss; ++g)
      destination_phi_e_[mapping + g] = 0.0;
  }
}

void
CSDASweepChunk::SetDestinationsFromAngularFlux(const AngleAggregation& angle_agg)
{
  SweepChunk::SetDestinationsFromAngularFlux(angle_agg);

  // The energy-slope moments follow the same fixed angle order.
  const auto& d2m_op = groupset_.quadrature->GetDiscreteToMomentOperator();
  const auto num_angles = groupset_.quadrature->GetNumAngles();
  const auto gs_gi = groupset_.first_group;
  const auto gs_size = groupset_.GetNumGroups();
  const auto num_groups = static_cast<size_t>(problem_.GetNumGroups());
  for (const auto& cell : grid_->GetLocalCells())
  {
    double* phi_e = &destination_phi_e_[cell->local_id * num_groups + gs_gi];
    std::fill_n(phi_e, gs_size, 0.0);
    for (const auto& angle_set : angle_agg)
      for (const auto direction_num : angle_set->GetAngleIndices())
      {
        const double wn_d2m = d2m_op.data()[direction_num * static_cast<size_t>(num_moments_)];
        const double* psi_e = &psi_e_[(cell->local_id * num_angles + direction_num) * gs_size];
        for (size_t gsg = 0; gsg < gs_size; ++gsg)
          phi_e[gsg] += wn_d2m * psi_e[gsg];
      }
  }
}

} // namespace opensn
