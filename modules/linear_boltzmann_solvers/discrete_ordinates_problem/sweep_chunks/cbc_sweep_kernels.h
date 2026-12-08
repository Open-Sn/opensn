// SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#pragma once

#include "framework/data_types/dense_matrix.h"
#include "framework/data_types/vector.h"
#include "framework/mesh/mesh/cell.h"
#include "framework/math/spatial_discretization/spatial_discretization.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/discrete_ordinates_problem.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep/communicators/cbc_async_comm.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep/fluds/cbc_fluds.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep_chunks/aah_cell_sweep_data.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep_chunks/sweep_chunk.h"
#include <algorithm>
#include <span>
#include <stdexcept>

namespace opensn
{

/// Staged outgoing nonlocal CBC face psi.
struct OutgoingFacePsi
{
  /// Face slot on the downwind rank.
  std::size_t face_slot = CBC_FLUDSCommonData::INVALID_FACE_SLOT;
  /// Index in the ordinary SPDS successor list.
  std::size_t peer_index = CBC_FLUDSCommonData::INVALID_PEER_INDEX;
  /// Face-node -> angleset subset -> group major psi values.
  std::vector<double> data;
};

/// Reusable host CBC sweep workspace.
struct CBCSweepWorkspace
{
  /// Staged nonlocal outgoing face psi.
  std::vector<OutgoingFacePsi> nonlocal_outgoing_psi;
  /// Face-indexed lookup for staged outgoing psi.
  std::vector<double*> outgoing_psi_by_face;
  /// Outflow pointers by outgoing face, starting at the first group in the groupset.
  std::vector<double*> outflow_by_face;
  /// Number of active entries in `nonlocal_outgoing_psi`.
  std::size_t num_nonlocal_outgoing_psi = 0;
  /// Right-hand side storage for the fixed-node kernel.
  std::vector<double> rhs_values;
  /// Block of total cross sections for the fixed-node kernel.
  std::vector<double> sigma_t_group_block;
  /// Map of moment degrees of freedom for the fixed-node kernel.
  std::vector<std::size_t> moment_dof_map;
  /// Angular source of one direction at the nodes of the cell, node-major then group.
  std::vector<double> nodal_angular_source;
  /// Direction cosines for the current cell faces.
  std::vector<double> face_mu_values;
  /// Transport operator for the generic kernel.
  DenseMatrix<double> system_matrix;
  /// Group-specific transport operator for the generic kernel.
  DenseMatrix<double> system_matrix_work;
  /// Angular flux right-hand sides by group for the generic kernel.
  std::vector<Vector<double>> rhs_vectors;
  /// Nodal source values for the generic kernel.
  std::vector<double> source_values;
  /// Time-removal coefficient for each group in the transient kernels.
  std::vector<double> transient_coefficients;

  /**
   * Prepare arrays for the generic kernel of this sweep chunk.
   * Later calls reuse the arrays. Both dimensions must stay the same.
   *
   * \param max_num_cell_dofs Largest cell-node count that the chunk supports.
   * \param num_groups Number of groups in the groupset, fixed for the sweep chunk.
   * \throw std::logic_error If either dimension changes after the first call.
   */
  void PrepareGeneric(std::size_t max_num_cell_dofs, std::size_t num_groups)
  {
    if (generic_prepared_)
    {
      if (max_num_cell_dofs != generic_max_num_cell_dofs_ or num_groups != generic_num_groups_)
        throw std::logic_error("The CBC generic workspace dimensions changed after setup.");
      return;
    }

    system_matrix.resize({max_num_cell_dofs, max_num_cell_dofs});
    system_matrix_work.resize({max_num_cell_dofs, max_num_cell_dofs});
    rhs_vectors.resize(num_groups);
    for (auto& rhs : rhs_vectors)
      rhs.Resize(static_cast<unsigned int>(max_num_cell_dofs));
    source_values.resize(max_num_cell_dofs);
    transient_coefficients.resize(num_groups);
    generic_max_num_cell_dofs_ = max_num_cell_dofs;
    generic_num_groups_ = num_groups;
    generic_prepared_ = true;
  }

private:
  std::size_t generic_max_num_cell_dofs_ = 0;
  std::size_t generic_num_groups_ = 0;
  bool generic_prepared_ = false;
};

/**
 * Set the outflow pointers and prepare nonlocal angular flux storage for one cell.
 * Only use outflow pointers for outgoing faces. FLUDS supplies storage for delayed nonlocal faces.
 * The workspace provides send buffers for ordinary nonlocal faces.
 *
 * \param workspace Storage and face pointers for this sweep chunk.
 * \param fluds FLUDS for this angle set.
 * \param cell_local_id Local cell ID.
 * \param faces Face data in cell-face order.
 * \param group_angle_stride Number of angular flux values per face node.
 * \param face_orientations Orientations for this angle set, in the same order as faces.
 * \param cell_outflow_view Writable view of this cell's outflow values.
 * \param first_group First energy group in the groupset.
 */
inline void
PrepareOutgoingFaces(CBCSweepWorkspace& workspace,
                     CBC_FLUDS& fluds,
                     std::uint32_t cell_local_id,
                     std::span<const AAHCellSweepData::Face> faces,
                     std::size_t group_angle_stride,
                     std::span<const FaceOrientation> face_orientations,
                     CellOutflowView& cell_outflow_view,
                     unsigned int first_group)
{
  auto& nonlocal_outgoing_psi = workspace.nonlocal_outgoing_psi;
  auto& outgoing_psi_by_face = workspace.outgoing_psi_by_face;
  const auto& common_data = fluds.GetCommonData();
  nonlocal_outgoing_psi.reserve(faces.size());
  outgoing_psi_by_face.assign(faces.size(), nullptr);
  workspace.outflow_by_face.resize(faces.size());
  workspace.num_nonlocal_outgoing_psi = 0;

  for (std::size_t f = 0; f < faces.size(); ++f)
  {
    if (face_orientations[f] != FaceOrientation::OUTGOING)
      continue;

    workspace.outflow_by_face[f] = cell_outflow_view.GetFaceOutflow(f, first_group);
    const auto& face = faces[f];
    if ((not face.has_neighbor) or face.is_local)
      continue;

    if (common_data.IsDelayedNonlocalOutgoingFace(cell_local_id, static_cast<unsigned int>(f)))
    {
      outgoing_psi_by_face[f] = fluds.GetDelayedRemoteSendFace(cell_local_id, f);
      continue;
    }
    const auto psi_index = workspace.num_nonlocal_outgoing_psi++;
    if (psi_index == nonlocal_outgoing_psi.size())
      nonlocal_outgoing_psi.emplace_back();

    auto& outgoing_psi = nonlocal_outgoing_psi[psi_index];
    outgoing_psi.face_slot =
      common_data.OutgoingFaceSlot(cell_local_id, static_cast<unsigned int>(f));
    outgoing_psi.peer_index =
      common_data.OutgoingPeerIndex(cell_local_id, static_cast<unsigned int>(f));
    const auto psi_size = face.num_nodes * group_angle_stride;
    if (outgoing_psi.data.size() != psi_size)
      outgoing_psi.data.resize(psi_size);
    outgoing_psi_by_face[f] = outgoing_psi.data.data();
  }
}

/// Prepare staged nonlocal outgoing face psi for one cell.
inline void
PrepareNonlocalOutgoingPsi(CBCSweepWorkspace& workspace,
                           CBC_FLUDS& fluds,
                           const Cell& cell,
                           std::uint32_t cell_local_id,
                           const CellMapping& cell_mapping,
                           const CellLBSView& cell_transport_view,
                           std::size_t group_angle_stride,
                           std::span<const FaceOrientation> face_orientations)
{
  auto& nonlocal_outgoing_psi = workspace.nonlocal_outgoing_psi;
  auto& outgoing_psi_by_face = workspace.outgoing_psi_by_face;
  const auto& common_data = fluds.GetCommonData();
  nonlocal_outgoing_psi.reserve(cell.faces.size());
  outgoing_psi_by_face.assign(cell.faces.size(), nullptr);
  workspace.num_nonlocal_outgoing_psi = 0;

  for (std::size_t f = 0; f < cell.faces.size(); ++f)
  {
    if (face_orientations[f] != FaceOrientation::OUTGOING)
      continue;

    const auto& face = cell.faces[f];
    if ((not face.has_neighbor) or cell_transport_view.IsFaceLocal(f))
      continue;

    if (common_data.IsDelayedNonlocalOutgoingFace(cell_local_id, static_cast<unsigned int>(f)))
    {
      outgoing_psi_by_face[f] = fluds.GetDelayedRemoteSendFace(cell_local_id, f);
      continue;
    }
    const auto psi_index = workspace.num_nonlocal_outgoing_psi++;
    if (psi_index == nonlocal_outgoing_psi.size())
      nonlocal_outgoing_psi.emplace_back();

    auto& outgoing_psi = nonlocal_outgoing_psi[psi_index];
    outgoing_psi.face_slot =
      common_data.OutgoingFaceSlot(cell_local_id, static_cast<unsigned int>(f));
    outgoing_psi.peer_index =
      common_data.OutgoingPeerIndex(cell_local_id, static_cast<unsigned int>(f));
    const auto psi_size = cell_mapping.GetNumFaceNodes(f) * group_angle_stride;
    if (outgoing_psi.data.size() != psi_size)
      outgoing_psi.data.resize(psi_size);
    outgoing_psi_by_face[f] = outgoing_psi.data.data();
  }
}

/// Queue staged nonlocal outgoing face psi for asynchronous sends.
inline void
QueueNonlocalOutgoingPsi(CBCSweepWorkspace& workspace, CBC_AsynchronousCommunicator& async_comm)
{
  for (std::size_t i = 0; i < workspace.num_nonlocal_outgoing_psi; ++i)
  {
    const auto& outgoing_psi = workspace.nonlocal_outgoing_psi[i];
    async_comm.QueueDownwindMessage(
      outgoing_psi.peer_index,
      outgoing_psi.face_slot,
      std::span<const double>(outgoing_psi.data.data(), outgoing_psi.data.size()));
  }
}

/**
 * Sweep one host CBC cell using the generic dense-kernel path.
 * \tparam time_dependent Whether transient time terms are assembled.
 */
template <bool time_dependent, class SweepChunkT>
inline void
CBC_Sweep_Generic(SweepChunkT& sweep_chunk, AngleSet& angle_set)
{
  const auto& groupset = sweep_chunk.groupset_;
  const auto gs_size = groupset.GetNumGroups();
  const auto gs_gi = groupset.first_group;
  const auto num_angles_in_as = angle_set.GetNumAngles();
  const auto group_angle_stride = gs_size * num_angles_in_as;
  const auto& cell = *sweep_chunk.cell_;
  const auto cell_local_id = cell.local_id;
  const auto& sweep_data = sweep_chunk.cell_data_;
  const auto& cell_data = sweep_data.GetCell(cell_local_id);
  const std::span faces(sweep_data.GetFaces(cell_data), cell_data.num_faces);
  const std::size_t cell_num_faces = faces.size();
  const auto moments = sweep_chunk.GetGroupsetMoments();
  auto& cell_outflow_view = sweep_chunk.cell_outflow_views_[cell_local_id];
  const std::size_t cell_num_nodes = cell_data.num_nodes;
  auto& fluds = *sweep_chunk.fluds_;
  const auto& common_data = fluds.GetCommonData();
  const auto* G = sweep_data.GetGradientMatrix(cell_data);
  const auto* M = sweep_data.GetMassMatrix(cell_data);
  const auto& m2d_op = groupset.quadrature->GetMomentToDiscreteOperator();
  const auto& d2m_op = groupset.quadrature->GetDiscreteToMomentOperator();

  auto& workspace = sweep_chunk.workspace_;
  workspace.PrepareGeneric(sweep_chunk.max_num_cell_dofs_, gs_size);
  auto& Amat = workspace.system_matrix;
  auto& Atemp = workspace.system_matrix_work;
  auto& b = workspace.rhs_vectors;
  auto& source = workspace.source_values;
  auto& face_mu_values = workspace.face_mu_values;
  face_mu_values.resize(cell_num_faces);

  const auto& face_orientations = angle_set.GetSPDS().GetCellFaceOrientations()[cell_local_id];
  const auto& sigma_t = sweep_chunk.xs_.at(cell.block_id)->GetSigmaTotal();

  auto& tau_gsg = workspace.transient_coefficients;
  if constexpr (time_dependent)
  {
    const auto& inv_velg = sweep_chunk.xs_.at(cell.block_id)->GetInverseVelocity();
    const double theta = sweep_chunk.problem_.GetTheta();
    const double inv_theta = 1.0 / theta;
    const double dt = sweep_chunk.problem_.GetTimeStep();
    const double inv_dt = 1.0 / dt;

    for (std::size_t gsg = 0; gsg < gs_size; ++gsg)
      tau_gsg[gsg] = inv_velg[gs_gi + gsg] * inv_theta * inv_dt;
  }

  const double* psi_old = nullptr;
  if constexpr (time_dependent)
    psi_old =
      &sweep_chunk
         .psi_old_[sweep_chunk.discretization_.MapDOFLocal(cell, 0, groupset.psi_uk_man_, 0, 0)];

  const auto& as_angle_indices = angle_set.GetAngleIndices();
  PrepareOutgoingFaces(sweep_chunk.workspace_,
                       fluds,
                       cell_local_id,
                       faces,
                       group_angle_stride,
                       face_orientations,
                       cell_outflow_view,
                       gs_gi);

  for (std::size_t as_ss_idx = 0; as_ss_idx < num_angles_in_as; ++as_ss_idx)
  {
    const auto direction_num = as_angle_indices[as_ss_idx];
    const auto& omega = groupset.quadrature->GetOmega(direction_num);
    const auto wt = groupset.quadrature->GetWeight(direction_num);

    for (std::size_t gsg = 0; gsg < gs_size; ++gsg)
      for (std::size_t i = 0; i < cell_num_nodes; ++i)
        b[gsg](i) = 0.0;

    for (std::size_t i = 0; i < cell_num_nodes; ++i)
      for (std::size_t j = 0; j < cell_num_nodes; ++j)
        Amat(i, j) = omega.Dot(G[i * cell_num_nodes + j]);

    for (std::size_t f = 0; f < cell_num_faces; ++f)
      face_mu_values[f] = omega.Dot(faces[f].normal);

    for (std::size_t f = 0; f < cell_num_faces; ++f)
    {
      if (face_orientations[f] != FaceOrientation::INCOMING)
        continue;

      const auto& face = faces[f];
      const bool is_local_face = face.is_local;
      const bool is_boundary_face = not face.has_neighbor;
      const auto* face_nodal_mapping =
        is_boundary_face
          ? nullptr
          : &common_data.GetFaceNodalMapping(cell_local_id, static_cast<unsigned int>(f));
      const bool is_delayed_local_face =
        is_local_face and
        common_data.IsDelayedLocalIncomingFace(cell_local_id, static_cast<unsigned int>(f));
      const bool is_delayed_nonlocal_face =
        (not is_boundary_face) and (not is_local_face) and
        common_data.IsDelayedNonlocalIncomingFace(cell_local_id, static_cast<unsigned int>(f));
      const auto delayed_nonlocal_face_info = is_delayed_nonlocal_face
                                                ? common_data.GetDelayedNonlocalFaceByLocalFace(
                                                    cell_local_id, static_cast<unsigned int>(f))
                                                : CBC_FLUDSCommonData::DelayedNonlocalFaceInfo{};
      const auto incoming_nonlocal_slot =
        (is_boundary_face or is_local_face or is_delayed_nonlocal_face)
          ? CBC_FLUDSCommonData::INVALID_FACE_SLOT
          : common_data.IncomingFaceSlot(cell_local_id, static_cast<unsigned int>(f));

      const std::size_t num_face_nodes = face.num_nodes;
      const auto* face_nodes = sweep_data.GetFaceNodes(face);
      const auto* face_mass = sweep_data.GetFaceMassMatrix(face);
      for (std::size_t fi = 0; fi < num_face_nodes; ++fi)
      {
        const int i = face_nodes[fi];

        for (std::size_t fj = 0; fj < num_face_nodes; ++fj)
        {
          const int j = face_nodes[fj];
          const double mu_Nij = -face_mu_values[f] * face_mass[fi * num_face_nodes + fj];
          Amat(i, j) += mu_Nij;

          const double* psi = nullptr;

          if (is_delayed_local_face)
            psi = fluds.DelayedUpwindPsi(cell_local_id,
                                         static_cast<unsigned int>(f),
                                         face_nodal_mapping->face_node_mapping_[fj],
                                         as_ss_idx);
          else if (is_delayed_nonlocal_face)
            psi = fluds.DelayedNLUpwindPsi(
              delayed_nonlocal_face_info, static_cast<unsigned int>(fj), as_ss_idx);
          else if (is_local_face)
            psi = fluds.UpwindPsi(cell_local_id,
                                  static_cast<unsigned int>(f),
                                  face_nodal_mapping->face_node_mapping_[fj],
                                  as_ss_idx);
          else if (not is_boundary_face)
            psi = fluds.NLUpwindPsi(
              incoming_nonlocal_slot, face_nodal_mapping->face_node_mapping_[fj], as_ss_idx);
          else
            psi = angle_set.PsiBoundary(face.neighbor_id,
                                        direction_num,
                                        cell_local_id,
                                        f,
                                        fj,
                                        0,
                                        sweep_chunk.IsSurfaceSourceActive());

          if (psi != nullptr)
            for (std::size_t gsg = 0; gsg < gs_size; ++gsg)
              b[gsg](i) += psi[gsg] * mu_Nij;
        }
      }
    }

    const auto dir_moment_offset =
      static_cast<std::size_t>(direction_num) * static_cast<std::size_t>(sweep_chunk.num_moments_);
    const double* m2d_row = m2d_op.data() + dir_moment_offset;
    const double* d2m_row = d2m_op.data() + dir_moment_offset;

    auto& nodal_angular_source = sweep_chunk.workspace_.nodal_angular_source;
    nodal_angular_source.resize(cell_num_nodes * gs_size);
    ComputeAngularSource(moments,
                         cell_data.first_node,
                         cell_num_nodes,
                         sweep_chunk.num_moments_,
                         gs_size,
                         m2d_row,
                         nodal_angular_source.data());

    for (unsigned int gsg = 0; gsg < gs_size; ++gsg)
    {
      double sigma_tg = sigma_t[gs_gi + gsg];
      if constexpr (time_dependent)
        sigma_tg += tau_gsg[gsg];

      for (std::size_t i = 0; i < cell_num_nodes; ++i)
      {
        double temp_src = nodal_angular_source[i * gs_size + gsg];

        if constexpr (time_dependent)
        {
          const std::size_t imap = i * sweep_chunk.groupset_angle_group_stride_ +
                                   direction_num * sweep_chunk.groupset_group_stride_;
          if (sweep_chunk.include_rhs_time_term_ and psi_old)
            temp_src += tau_gsg[gsg] * psi_old[imap + gsg];
        }

        source[i] = temp_src;
      }

      for (std::size_t i = 0; i < cell_num_nodes; ++i)
      {
        double temp = 0.0;
        for (std::size_t j = 0; j < cell_num_nodes; ++j)
        {
          const double Mij = M[i * cell_num_nodes + j];
          Atemp(i, j) = Amat(i, j) + Mij * sigma_tg;
          temp += Mij * source[j];
        }
        b[gsg](i) += temp;
      }

      GaussElimination(Atemp, b[gsg], static_cast<int>(cell_num_nodes));
    }

    for (unsigned int m = 0; m < sweep_chunk.num_moments_; ++m)
    {
      const auto wn_d2m = d2m_row[m];
      for (std::size_t i = 0; i < cell_num_nodes; ++i)
      {
        const auto ir = moments.Index(cell_data.first_node + i, m);
        for (std::size_t gsg = 0; gsg < gs_size; ++gsg)
          moments.phi[ir + gsg] += wn_d2m * b[gsg](i);
      }
    }

    if (sweep_chunk.SaveAngularFluxEnabled())
    {
      double* psi_new = &sweep_chunk.destination_psi_[sweep_chunk.discretization_.MapDOFLocal(
        cell, 0, groupset.psi_uk_man_, 0, 0)];

      double theta = 1.0;
      double inv_theta = 1.0;
      if constexpr (time_dependent)
      {
        theta = sweep_chunk.problem_.GetTheta();
        inv_theta = 1.0 / theta;
      }

      for (std::size_t i = 0; i < cell_num_nodes; ++i)
      {
        const std::size_t imap = i * sweep_chunk.groupset_angle_group_stride_ +
                                 direction_num * sweep_chunk.groupset_group_stride_;

        for (std::size_t gsg = 0; gsg < gs_size; ++gsg)
        {
          const double psi_sol = b[gsg](i);
          if constexpr (time_dependent)
          {
            const double psi_old_val = psi_old ? psi_old[imap + gsg] : 0.0;
            psi_new[imap + gsg] = inv_theta * (psi_sol + (theta - 1.0) * psi_old_val);
          }
          else
            psi_new[imap + gsg] = psi_sol;
        }
      }
    }

    for (std::size_t f = 0; f < cell_num_faces; ++f)
    {
      if (face_orientations[f] != FaceOrientation::OUTGOING)
        continue;

      const auto& face = faces[f];
      const bool is_local_face = face.is_local;
      const bool is_boundary_face = not face.has_neighbor;
      const bool is_reflecting_boundary_face =
        (is_boundary_face and angle_set.GetBoundaries()[face.neighbor_id]->IsReflecting());
      const bool is_delayed_local_outgoing =
        is_local_face and
        common_data.IsDelayedLocalOutgoingFace(cell_local_id, static_cast<unsigned int>(f));
      std::uint32_t delayed_local_cell_local_id = 0;
      unsigned int delayed_local_face_id = 0;
      if (is_delayed_local_outgoing)
      {
        const auto& face_nodal_mapping =
          common_data.GetFaceNodalMapping(cell_local_id, static_cast<unsigned int>(f));
        delayed_local_cell_local_id =
          cell.faces[f].GetNeighborLocalID(fluds.GetSPDS().GetGrid().get());
        delayed_local_face_id = static_cast<unsigned int>(face_nodal_mapping.associated_face_);
      }
      const auto* IntF_shapeI = sweep_data.GetFaceShapeIntegrals(face);
      auto* face_outflow = sweep_chunk.workspace_.outflow_by_face[f];

      const std::size_t num_face_nodes = face.num_nodes;
      const auto* face_nodes = sweep_data.GetFaceNodes(face);
      double* psi_nonlocal_outgoing = nullptr;
      if (not is_boundary_face and not is_local_face)
        psi_nonlocal_outgoing = sweep_chunk.workspace_.outgoing_psi_by_face[f];

      for (std::size_t fi = 0; fi < num_face_nodes; ++fi)
      {
        const int i = face_nodes[fi];

        if (face_outflow != nullptr)
          for (std::size_t gsg = 0; gsg < gs_size; ++gsg)
            face_outflow[gsg] += wt * face_mu_values[f] * b[gsg](i) * IntF_shapeI[fi];

        double* psi = nullptr;
        if (is_delayed_local_outgoing)
          psi = fluds.DelayedLocalOutgoingPsi(delayed_local_cell_local_id,
                                              delayed_local_face_id,
                                              static_cast<unsigned int>(fi),
                                              as_ss_idx);
        else if (is_local_face)
          psi = fluds.OutgoingPsi(
            cell_local_id, static_cast<unsigned int>(f), static_cast<unsigned int>(fi), as_ss_idx);
        else if (not is_boundary_face)
          psi = fluds.NLOutgoingPsi(psi_nonlocal_outgoing, fi, as_ss_idx);
        else if (is_reflecting_boundary_face)
          psi = angle_set.PsiReflected(face.neighbor_id, direction_num, cell_local_id, f, fi);

        if (psi != nullptr)
          for (std::size_t gsg = 0; gsg < gs_size; ++gsg)
            psi[gsg] = b[gsg](i);
      }
    }
  }

  QueueNonlocalOutgoingPsi(sweep_chunk.workspace_, *sweep_chunk.async_comm_);
}

/**
 * Sweep one host CBC cell using a fixed-node-count dense-kernel path.
 * \tparam NumNodes Number of cell nodes.
 * \tparam time_dependent Whether transient time terms are assembled.
 */
template <unsigned int NumNodes, bool time_dependent, class SweepChunkT>
void CBC_Sweep_FixedN(SweepChunkT& sweep_chunk, AngleSet& angle_set);

} // namespace opensn
