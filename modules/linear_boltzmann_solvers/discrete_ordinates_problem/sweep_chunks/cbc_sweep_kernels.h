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
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep_chunks/sweep_chunk.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep_chunks/avx_sweep_chunk_utils.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/psi_storage/cpu_psi_local_storage.h"
#include "framework/utils/error.h"
#include <algorithm>
#include <span>

namespace opensn
{

/// Staged outgoing nonlocal CBC face psi.
struct OutgoingFacePsi
{
  /// Downstream incoming face slot.
  std::size_t incoming_face_slot = CBC_FLUDSCommonData::INVALID_FACE_SLOT;
  /// SPDS successor peer index.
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
  std::vector<OutgoingFacePsi*> outgoing_psi_by_face;
  std::size_t num_nonlocal_outgoing_psi = 0;
  /// Solution of the fixed-node-count kernels, group-major: one scratch block in the CBC kernels.
  std::vector<double> rhs_values;
  std::vector<double> sigma_t_group_block;
  std::vector<std::size_t> moment_dof_map;
  /// Angular source of one direction at the nodes of the cell, node-major then group: one scratch
  /// block in the CBC kernels.
  std::vector<double> nodal_angular_source;
  std::vector<double> face_mu_values;
  /// Angular flux of each incoming face node of the cell, in face order, for all groups.
  std::vector<const double*> upwind_psi;
  /// Destination of the angular flux of each outgoing face node of the cell, in face order, for
  /// all groups, or nullptr.
  std::vector<double*> downwind_psi;
  /// Matrices of the generic kernel, of the largest cell size.
  DenseMatrix<double> generic_matrix;
  DenseMatrix<double> generic_system;
  /// Solution of the generic kernel, one vector of the largest cell size for each group of a block.
  std::vector<Vector<double>> generic_rhs;
  std::vector<double> generic_source;
};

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

    const auto psi_index = workspace.num_nonlocal_outgoing_psi++;
    if (psi_index == nonlocal_outgoing_psi.size())
      nonlocal_outgoing_psi.emplace_back();

    auto& outgoing_psi = nonlocal_outgoing_psi[psi_index];
    outgoing_psi.incoming_face_slot =
      common_data.OutgoingFaceSlot(cell_local_id, static_cast<unsigned int>(f));
    outgoing_psi.peer_index =
      common_data.OutgoingPeerIndex(cell_local_id, static_cast<unsigned int>(f));
    const auto psi_size = cell_mapping.GetNumFaceNodes(f) * group_angle_stride;
    if (outgoing_psi.data.size() != psi_size)
      outgoing_psi.data.resize(psi_size);
    outgoing_psi_by_face[f] = &outgoing_psi;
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
      outgoing_psi.incoming_face_slot,
      std::span<const double>(outgoing_psi.data.data(), outgoing_psi.data.size()));
  }
}

/**
 * Sweep one host CBC cell using the generic dense-kernel path. The groups of the groupset are
 * processed in scratch blocks of ComputeScratchBlockSize groups, so the workspace holds one block.
 * \tparam time_dependent Whether transient time terms are assembled.
 */
template <bool time_dependent, class SweepChunkT>
inline void
CBC_Sweep_Generic(SweepChunkT& sweep_chunk, AngleSet& angle_set)
{
  const auto& groupset = sweep_chunk.groupset_;
  const auto gs_size = groupset.GetNumGroups();
  const auto gs_gi = groupset.first_group;
  const std::size_t block_size = ComputeScratchBlockSize(sweep_chunk.group_block_size_, gs_size);
  OpenSnLogicalErrorIf(block_size == 0, "CBC_Sweep_Generic: the scratch block size is zero.");
  const auto num_angles_in_as = angle_set.GetNumAngles();
  const auto group_angle_stride = gs_size * num_angles_in_as;
  const auto& cell = *sweep_chunk.cell_;
  const auto cell_local_id = cell.local_id;
  const auto& cell_mapping = sweep_chunk.discretization_.GetCellMapping(cell);
  const auto& cell_transport_view = sweep_chunk.cell_transport_views_[cell_local_id];
  auto& cell_outflow_view = sweep_chunk.cell_outflow_views_[cell_local_id];
  const std::size_t cell_num_faces = cell.faces.size();
  const std::size_t cell_num_nodes = cell_mapping.GetNumNodes();
  const auto unit_mats = sweep_chunk.unit_cell_matrices_[cell_local_id];
  auto& fluds = *sweep_chunk.fluds_;
  const auto& common_data = fluds.GetCommonData();
  const auto& G = unit_mats.intV_shapeI_gradshapeJ;
  const auto& M = unit_mats.intV_shapeI_shapeJ;
  const auto& M_surf = unit_mats.intS_shapeFI_shapeFJ;
  const auto& IntS_shapeI = unit_mats.intS_shapeFI;
  const auto& m2d_op = groupset.quadrature->GetMomentToDiscreteOperator();
  const auto& d2m_op = groupset.quadrature->GetDiscreteToMomentOperator();

  // The scratch is reused across cells. Its matrices and vectors have the largest cell size.
  auto& workspace = sweep_chunk.workspace_;
  const std::size_t max_n = sweep_chunk.max_num_cell_dofs_;
  if (workspace.generic_matrix.Rows() < max_n)
  {
    workspace.generic_matrix = DenseMatrix<double>(max_n, max_n);
    workspace.generic_system = DenseMatrix<double>(max_n, max_n);
    workspace.generic_rhs.clear();
  }
  if (workspace.generic_rhs.size() < block_size or
      (not workspace.generic_rhs.empty() and workspace.generic_rhs.front().size() < max_n))
    workspace.generic_rhs.assign(block_size, Vector<double>(max_n, 0.0));
  workspace.generic_source.resize(max_n);
  auto& Amat = workspace.generic_matrix;
  auto& Atemp = workspace.generic_system;
  auto& b = workspace.generic_rhs;
  auto& source = workspace.generic_source;
  auto& face_mu_values = workspace.face_mu_values;
  face_mu_values.resize(cell_num_faces);
  auto& upwind_psi = workspace.upwind_psi;
  auto& downwind_psi = workspace.downwind_psi;
  auto& nodal_angular_source = workspace.nodal_angular_source;
  nodal_angular_source.resize(cell_num_nodes * block_size);

  const auto& face_orientations = angle_set.GetSPDS().GetCellFaceOrientations()[cell_local_id];
  const auto& sigma_t = sweep_chunk.xs_.at(cell.block_id)->GetSigmaTotal();

  std::vector<double> tau_gsg;
  if constexpr (time_dependent)
  {
    const auto& inv_velg = sweep_chunk.xs_.at(cell.block_id)->GetInverseVelocity();
    const double theta = sweep_chunk.problem_.GetTheta();
    const double inv_theta = 1.0 / theta;
    const double dt = sweep_chunk.problem_.GetTimeStep();
    const double inv_dt = 1.0 / dt;

    tau_gsg.assign(gs_size, 0.0);
    for (std::size_t gsg = 0; gsg < gs_size; ++gsg)
      tau_gsg[gsg] = inv_velg[gs_gi + gsg] * inv_theta * inv_dt;
  }

  // Angular flux the sweep writes, or nullptr. A time-dependent sweep writes it only on the last
  // sweep of a step, in place over psi_old, unless it uses deterministic sweeps.
  PsiLocalStorage* psi_store = sweep_chunk.GetAngularFluxStore();
  CpuPsiLocalStorage* destination_psi =
    psi_store != nullptr ? &AsCpuPsiLocalStorage(*psi_store) : nullptr;

  const auto& as_angle_indices = angle_set.GetAngleIndices();
  PrepareNonlocalOutgoingPsi(workspace,
                             fluds,
                             cell,
                             cell_local_id,
                             cell_mapping,
                             cell_transport_view,
                             group_angle_stride,
                             face_orientations);

  for (std::size_t as_ss_idx = 0; as_ss_idx < num_angles_in_as; ++as_ss_idx)
  {
    const auto direction_num = as_angle_indices[as_ss_idx];
    const auto& omega = groupset.quadrature->GetOmega(direction_num);
    const auto wt = groupset.quadrature->GetWeight(direction_num);

    // psi_old of this cell and direction, group-major: group g at node i is g * N + i.
    const double* psi_old = nullptr;
    if constexpr (time_dependent)
      psi_old = sweep_chunk.psi_old_.GetCellAngleData(cell_local_id, direction_num, groupset.id);

    for (std::size_t i = 0; i < cell_num_nodes; ++i)
      for (std::size_t j = 0; j < cell_num_nodes; ++j)
        Amat(i, j) = omega.Dot(G(i, j));

    for (std::size_t f = 0; f < cell_num_faces; ++f)
      face_mu_values[f] = omega.Dot(cell.faces[f].normal);

    // Add the incoming face terms to Amat and find the upwind angular flux of each face node.
    upwind_psi.clear();
    for (std::size_t f = 0; f < cell_num_faces; ++f)
    {
      if (face_orientations[f] != FaceOrientation::INCOMING)
        continue;

      const auto& face = cell.faces[f];
      const bool is_local_face = cell_transport_view.IsFaceLocal(f);
      const bool is_boundary_face = not face.has_neighbor;
      const auto* face_nodal_mapping =
        is_boundary_face
          ? nullptr
          : &common_data.GetFaceNodalMapping(cell_local_id, static_cast<unsigned int>(f));
      const auto incoming_nonlocal_slot =
        (is_boundary_face or is_local_face)
          ? CBC_FLUDSCommonData::INVALID_FACE_SLOT
          : common_data.IncomingFaceSlot(cell_local_id, static_cast<unsigned int>(f));

      const std::size_t num_face_nodes = cell_mapping.GetNumFaceNodes(f);
      for (std::size_t fj = 0; fj < num_face_nodes; ++fj)
      {
        const double* psi = nullptr;
        if (is_local_face)
          psi = fluds.UpwindPsi(*cell_transport_view.FaceNeighbor(f),
                                face_nodal_mapping->cell_node_mapping_[fj],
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
        upwind_psi.push_back(psi);
      }

      for (std::size_t fi = 0; fi < num_face_nodes; ++fi)
      {
        const int i = cell_mapping.MapFaceNode(f, fi);
        for (std::size_t fj = 0; fj < num_face_nodes; ++fj)
        {
          const int j = cell_mapping.MapFaceNode(f, fj);
          Amat(i, j) += -face_mu_values[f] * M_surf[f](fi, fj);
        }
      }
    }

    // Find where the angular flux of each outgoing face node goes, or nullptr for a boundary that
    // does not reflect.
    downwind_psi.clear();
    for (std::size_t f = 0; f < cell_num_faces; ++f)
    {
      if (face_orientations[f] != FaceOrientation::OUTGOING)
        continue;

      const auto& face = cell.faces[f];
      const bool is_local_face = cell_transport_view.IsFaceLocal(f);
      const bool is_boundary_face = not face.has_neighbor;
      const bool is_reflecting_boundary_face =
        (is_boundary_face and angle_set.GetBoundaries()[face.neighbor_id]->IsReflecting());

      const std::size_t num_face_nodes = cell_mapping.GetNumFaceNodes(f);
      std::vector<double>* psi_nonlocal_outgoing = nullptr;
      if (not is_boundary_face and not is_local_face)
        psi_nonlocal_outgoing = &workspace.outgoing_psi_by_face[f]->data;

      for (std::size_t fi = 0; fi < num_face_nodes; ++fi)
      {
        const int i = cell_mapping.MapFaceNode(f, fi);
        double* psi = nullptr;
        if (is_local_face)
          psi = fluds.OutgoingPsi(cell, i, as_ss_idx);
        else if (not is_boundary_face)
          psi = fluds.NLOutgoingPsi(psi_nonlocal_outgoing, fi, as_ss_idx);
        else if (is_reflecting_boundary_face)
          psi = angle_set.PsiReflected(face.neighbor_id, direction_num, cell_local_id, f, fi);
        downwind_psi.push_back(psi);
      }
    }

    const auto dir_moment_offset =
      static_cast<std::size_t>(direction_num) * static_cast<std::size_t>(sweep_chunk.num_moments_);
    const double* m2d_row = m2d_op.data() + dir_moment_offset;
    const double* d2m_row = d2m_op.data() + dir_moment_offset;

    // Group-major like psi_old. It can be psi_old: a block writes only its own groups, after
    // it has read them.
    double* psi_new =
      destination_psi != nullptr
        ? destination_psi->GetCellAngleData(cell_local_id, direction_num, groupset.id)
        : nullptr;

    for (std::size_t g0 = 0; g0 < gs_size; g0 += block_size)
    {
      const std::size_t g1 = std::min<std::size_t>(g0 + block_size, gs_size);
      const std::size_t block_len = g1 - g0;

      for (std::size_t rel = 0; rel < block_len; ++rel)
        for (std::size_t i = 0; i < cell_num_nodes; ++i)
          b[rel](i) = 0.0;

      // Upwind angular flux.
      std::size_t upwind_base = 0;
      for (std::size_t f = 0; f < cell_num_faces; ++f)
      {
        if (face_orientations[f] != FaceOrientation::INCOMING)
          continue;

        const std::size_t num_face_nodes = cell_mapping.GetNumFaceNodes(f);
        for (std::size_t fi = 0; fi < num_face_nodes; ++fi)
        {
          const int i = cell_mapping.MapFaceNode(f, fi);
          for (std::size_t fj = 0; fj < num_face_nodes; ++fj)
          {
            const double* psi = upwind_psi[upwind_base + fj];
            if (psi == nullptr)
              continue;

            const double mu_Nij = -face_mu_values[f] * M_surf[f](fi, fj);
            for (std::size_t rel = 0; rel < block_len; ++rel)
              b[rel](i) += psi[g0 + rel] * mu_Nij;
          }
        }
        upwind_base += num_face_nodes;
      }

      ComputeAngularSourceBlock(cell_transport_view,
                                cell_num_nodes,
                                sweep_chunk.num_moments_,
                                gs_gi,
                                g0,
                                g1,
                                m2d_row,
                                sweep_chunk.source_moments_,
                                nodal_angular_source.data());

      for (std::size_t gsg = g0; gsg < g1; ++gsg)
      {
        const std::size_t rel = gsg - g0;
        double sigma_tg = sigma_t[gs_gi + gsg];
        if constexpr (time_dependent)
          sigma_tg += tau_gsg[gsg];

        for (std::size_t i = 0; i < cell_num_nodes; ++i)
        {
          double temp_src = nodal_angular_source[i * block_len + rel];

          if constexpr (time_dependent)
          {
            if (sweep_chunk.include_rhs_time_term_ and psi_old)
              temp_src += tau_gsg[gsg] * psi_old[gsg * cell_num_nodes + i];
          }

          source[i] = temp_src;
        }

        for (std::size_t i = 0; i < cell_num_nodes; ++i)
        {
          double temp = 0.0;
          for (std::size_t j = 0; j < cell_num_nodes; ++j)
          {
            const double Mij = M(i, j);
            Atemp(i, j) = Amat(i, j) + Mij * sigma_tg;
            temp += Mij * source[j];
          }
          b[rel](i) += temp;
        }

        GaussElimination(Atemp, b[rel], static_cast<int>(cell_num_nodes));
      }

      for (unsigned int m = 0; m < sweep_chunk.num_moments_; ++m)
      {
        const auto wn_d2m = d2m_row[m];
        for (std::size_t i = 0; i < cell_num_nodes; ++i)
        {
          const auto ir = cell_transport_view.MapBlockDOF(i, m, gs_gi);
          for (std::size_t gsg = g0; gsg < g1; ++gsg)
            sweep_chunk.destination_phi_[ir + gsg] += wn_d2m * b[gsg - g0](i);
        }
      }

      if (psi_new != nullptr)
      {
        double theta = 1.0;
        double inv_theta = 1.0;
        if constexpr (time_dependent)
        {
          theta = sweep_chunk.problem_.GetTheta();
          inv_theta = 1.0 / theta;
        }

        for (std::size_t gsg = g0; gsg < g1; ++gsg)
        {
          for (std::size_t i = 0; i < cell_num_nodes; ++i)
          {
            const std::size_t k = gsg * cell_num_nodes + i;
            const double psi_sol = b[gsg - g0](i);
            if constexpr (time_dependent)
            {
              const double psi_old_val = psi_old ? psi_old[k] : 0.0;
              psi_new[k] = inv_theta * (psi_sol + (theta - 1.0) * psi_old_val);
            }
            else
              psi_new[k] = psi_sol;
          }
        }
      }

      // Outflow and downwind angular flux.
      std::size_t downwind_index = 0;
      for (std::size_t f = 0; f < cell_num_faces; ++f)
      {
        if (face_orientations[f] != FaceOrientation::OUTGOING)
          continue;

        const auto& IntF_shapeI = IntS_shapeI[f];
        const std::size_t num_face_nodes = cell_mapping.GetNumFaceNodes(f);
        for (std::size_t fi = 0; fi < num_face_nodes; ++fi)
        {
          const int i = cell_mapping.MapFaceNode(f, fi);

          for (std::size_t gsg = g0; gsg < g1; ++gsg)
            cell_outflow_view.Add(
              f, gs_gi + gsg, wt * face_mu_values[f] * b[gsg - g0](i) * IntF_shapeI(fi));

          double* psi = downwind_psi[downwind_index++];
          if (psi != nullptr)
            for (std::size_t gsg = g0; gsg < g1; ++gsg)
              psi[gsg] = b[gsg - g0](i);
        }
      }
    }
  }

  QueueNonlocalOutgoingPsi(workspace, *sweep_chunk.async_comm_);
}

/**
 * Sweep one host CBC cell using a fixed-node-count dense-kernel path.
 * \tparam NumNodes Number of cell nodes.
 * \tparam time_dependent Whether transient time terms are assembled.
 */
template <unsigned int NumNodes, bool time_dependent, class SweepChunkT>
void CBC_Sweep_FixedN(SweepChunkT& sweep_chunk, AngleSet& angle_set);

} // namespace opensn
