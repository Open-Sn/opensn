// SPDX-FileCopyrightText: 2024 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep_chunks/sweep_chunk.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep/angle_set/angle_set.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep/spds/spds.h"
#include "framework/math/quadratures/angular/angular_quadrature.h"
#include "framework/mesh/mesh/mesh.h"
#include "framework/utils/error.h"
#include <algorithm>

namespace opensn
{
void
SweepChunk::Sweep(AngleSet& angle_set)
{
  OpenSnLogicalError("SweepChunk::Sweep must be overridden by derived sweep chunk.");
}

void
SweepChunk::SetAngleSet(AngleSet& angle_set)
{
  OpenSnLogicalError("SweepChunk::SetAngleSet is not implemented for this sweep chunk.");
}

void
SweepChunk::SetCell(std::uint32_t cell_local_id)
{
  cell_local_id_ = cell_local_id;
}

void
SweepChunk::ZeroDestinationPhi()
{
  const auto gsi = groupset_.first_group;
  const auto gss = groupset_.GetNumGroups();

  for (std::uint32_t cell_local_id = 0; cell_local_id < grid_->GetLocalCellCount(); ++cell_local_id)
  {
    const auto& cell = grid_->GetLocalCell(cell_local_id);
    const auto& transport_view = cell_transport_views_[cell_local_id];
    const auto num_nodes = static_cast<size_t>(transport_view.GetNumNodes());
    for (size_t i = 0; i < num_nodes; ++i)
    {
      for (unsigned int m = 0; m < num_moments_; ++m)
      {
        const auto mapping = transport_view.MapDOF(i, m, gsi);
        for (unsigned int g = 0; g < gss; ++g)
        {
          destination_phi_[mapping + g] = 0.0;
        } // for g
      } // for moment
    } // for dof

  } // for cell
}

void
SweepChunk::SetDestinationsFromAngularFlux(const AngleAggregation& angle_agg)
{
  ComputeDestinationsFromAngularFlux(angle_agg, destination_psi_);
}

void
SweepChunk::ComputeDestinationsFromAngularFlux(const AngleAggregation& angle_agg,
                                               const std::vector<double>& psi)
{
  OpenSnLogicalErrorIf(psi.empty(),
                       "Rebuilding sweep destinations requires stored angular fluxes.");

  const auto& quadrature = *groupset_.quadrature;
  const auto& d2m_op = quadrature.GetDiscreteToMomentOperator();
  const auto gs_gi = groupset_.first_group;
  const auto gs_size = groupset_.GetNumGroups();

  for (std::uint32_t cell_local_id = 0; cell_local_id < grid_->GetLocalCellCount(); ++cell_local_id)
  {
    const auto& cell = grid_->GetLocalCell(cell_local_id);
    auto cell_faces = grid_->GetCellFaces(cell_local_id);
    const auto& transport_view = cell_transport_views_[cell_local_id];
    const auto& cell_mapping = discretization_.GetLocalCellMapping(cell_local_id);
    const auto& int_s_shape_i = unit_cell_matrices_[cell_local_id].intS_shapeI;
    auto& outflow_view = cell_outflow_views_[cell_local_id];
    const auto num_nodes = static_cast<size_t>(transport_view.GetNumNodes());
    const auto num_faces = cell_faces.size();
    const double* cell_psi =
      &psi[discretization_.MapDOFLocal(cell_local_id, 0, groupset_.psi_uk_man_, 0, 0)];

    for (size_t i = 0; i < num_nodes; ++i)
      for (unsigned int m = 0; m < num_moments_; ++m)
        std::fill_n(&destination_phi_[transport_view.MapDOF(i, m, gs_gi)], gs_size, 0.0);
    for (size_t f = 0; f < num_faces; ++f)
      for (unsigned int gsg = 0; gsg < gs_size; ++gsg)
        outflow_view.Zero(f, gs_gi + gsg);

    // Same terms as the sweep chunks, summed in a fixed order.
    for (const auto& angle_set : angle_agg)
    {
      const auto& face_orientations = angle_set->GetSPDS().GetCellFaceOrientations()[cell_local_id];
      for (const auto direction_num : angle_set->GetAngleIndices())
      {
        const double* d2m_row = d2m_op.data() + direction_num * static_cast<size_t>(num_moments_);
        for (size_t i = 0; i < num_nodes; ++i)
        {
          const double* psi_i =
            cell_psi + i * groupset_angle_group_stride_ + direction_num * groupset_group_stride_;
          for (unsigned int m = 0; m < num_moments_; ++m)
          {
            const auto wn_d2m = d2m_row[m];
            double* phi = &destination_phi_[transport_view.MapDOF(i, m, gs_gi)];
            for (unsigned int gsg = 0; gsg < gs_size; ++gsg)
              phi[gsg] += wn_d2m * psi_i[gsg];
          }
        }

        const auto& omega = quadrature.GetOmega(direction_num);
        const auto wt = quadrature.GetWeight(direction_num);
        for (size_t f = 0; f < num_faces; ++f)
        {
          if (face_orientations[f] != FaceOrientation::OUTGOING)
            continue;
          const double mu = omega.Dot(cell_faces[f].normal);
          const auto& int_f_shape_i = int_s_shape_i[f];
          for (size_t fi = 0; fi < cell_mapping.GetNumFaceNodes(f); ++fi)
          {
            const int i = cell_mapping.MapFaceNode(f, fi);
            const double* psi_i =
              cell_psi + i * groupset_angle_group_stride_ + direction_num * groupset_group_stride_;
            for (unsigned int gsg = 0; gsg < gs_size; ++gsg)
              outflow_view.Add(f, gs_gi + gsg, wt * mu * psi_i[gsg] * int_f_shape_i(i));
          }
        }
      }
    }
  } // for cell
}

void
SweepChunk::ComputeTimeDependentDestinationsFromAngularFlux(const AngleAggregation& angle_agg,
                                                            const std::vector<double>& psi_old,
                                                            const double theta)
{
  OpenSnLogicalErrorIf(psi_old.size() != destination_psi_.size(),
                       "Time-dependent sweep destinations require the previous angular flux.");
  psi_theta_.resize(destination_psi_.size());
  for (size_t k = 0; k < psi_theta_.size(); ++k)
    psi_theta_[k] = theta * destination_psi_[k] + (1.0 - theta) * psi_old[k];
  ComputeDestinationsFromAngularFlux(angle_agg, psi_theta_);
}

void
SweepChunk::EnableCompactGroupsetMoments(const unsigned int num_problem_groups)
{
  std::size_t num_nodes = 0;
  for (const auto& transport_view : cell_transport_views_)
    num_nodes += static_cast<std::size_t>(transport_view.GetNumNodes());
  OpenSnLogicalErrorIf(num_problem_groups == 0 or
                         destination_phi_.size() !=
                           num_nodes * num_moments_ * static_cast<std::size_t>(num_problem_groups),
                       "SweepChunk: the flux moments do not hold every group at every node.");
  num_problem_groups_ = num_problem_groups;
  // A groupset that holds every group already has its moments together.
  compact_groupset_moments_ = groupset_.GetNumGroups() < num_problem_groups_;
}

void
SweepChunk::BeginSweep()
{
  if (not compact_groupset_moments_)
    return;
  const std::size_t gs_size = groupset_.GetNumGroups();
  const std::size_t first_group = groupset_.first_group;
  const std::size_t num_node_moments = destination_phi_.size() / num_problem_groups_;
  compact_source_.resize(num_node_moments * gs_size);
  for (std::size_t k = 0; k < num_node_moments; ++k)
    std::copy_n(&source_moments_[k * num_problem_groups_ + first_group],
                gs_size,
                &compact_source_[k * gs_size]);
  // The destination is zeroed before the sweep, so the copy starts from zero as well.
  compact_phi_.assign(num_node_moments * gs_size, 0.0);
}

void
SweepChunk::EndSweep()
{
  if (not compact_groupset_moments_)
    return;
  const std::size_t gs_size = groupset_.GetNumGroups();
  const std::size_t first_group = groupset_.first_group;
  const std::size_t num_node_moments = destination_phi_.size() / num_problem_groups_;
  for (std::size_t k = 0; k < num_node_moments; ++k)
    std::copy_n(&compact_phi_[k * gs_size],
                gs_size,
                &destination_phi_[k * num_problem_groups_ + first_group]);
  std::vector<double>().swap(compact_source_);
  std::vector<double>().swap(compact_phi_);
}

SweepChunk::GroupsetMoments
SweepChunk::GetGroupsetMoments()
{
  OpenSnLogicalErrorIf(num_problem_groups_ == 0,
                       "SweepChunk: EnableCompactGroupsetMoments must be called before "
                       "GetGroupsetMoments.");
  if (compact_groupset_moments_)
  {
    OpenSnLogicalErrorIf(compact_phi_.empty(),
                         "SweepChunk: compact groupset moments used outside a sweep.");
    const std::size_t gs_size = groupset_.GetNumGroups();
    return {compact_source_.data(), compact_phi_.data(), num_moments_ * gs_size, gs_size, 0};
  }
  // Without compaction a moment of a node holds every group of the problem.
  return {source_moments_.data(),
          destination_phi_.data(),
          num_moments_ * num_problem_groups_,
          num_problem_groups_,
          groupset_.first_group};
}

} // namespace opensn
