// SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep_chunks/cbc_sweep_chunk.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep_chunks/cbc_sweep_chunk_td.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep_chunks/cbc_sweep_kernels.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep_chunks/avx_sweep_chunk_utils.h"
#include "caliper/cali.h"
#include <algorithm>
#include <array>
#include <vector>

namespace opensn
{

template <unsigned int NumNodes, bool time_dependent, class SweepChunkT>
void
CBC_Sweep_FixedN(SweepChunkT& sweep_chunk, AngleSet& angle_set)
{
  CALI_CXX_MARK_SCOPE("CBC_Sweep_FixedN");

  static_assert(NumNodes >= 2 and NumNodes <= 8);

  const auto& groupset = sweep_chunk.groupset_;
  const auto gs_size = groupset.GetNumGroups();
  const auto gs_gi = groupset.first_group;
  const auto block_size = ComputeScratchBlockSize(sweep_chunk.group_block_size_, gs_size);
  const auto num_angles_in_as = angle_set.GetNumAngles();
  const auto group_angle_stride = gs_size * num_angles_in_as;
  const auto& cell = *sweep_chunk.cell_;
  const auto cell_local_id = cell.local_id;
  const auto& cell_mapping = sweep_chunk.discretization_.GetCellMapping(cell);
  const auto& cell_transport_view = sweep_chunk.cell_transport_views_[cell_local_id];
  auto& cell_outflow_view = sweep_chunk.cell_outflow_views_[cell_local_id];
  const std::size_t cell_num_faces = cell.faces.size();
  const auto unit_mats = sweep_chunk.unit_cell_matrices_[cell_local_id];
  auto& fluds = *sweep_chunk.fluds_;
  const auto& common_data = fluds.GetCommonData();
  const auto& G = unit_mats.intV_shapeI_gradshapeJ;
  const auto& M = unit_mats.intV_shapeI_shapeJ;
  const auto& M_surf = unit_mats.intS_shapeFI_shapeFJ;
  const auto& IntS_shapeI = unit_mats.intS_shapeFI;
  const auto& m2d_op = groupset.quadrature->GetMomentToDiscreteOperator();
  const auto& d2m_op = groupset.quadrature->GetDiscreteToMomentOperator();

  const auto& face_orientations = angle_set.GetSPDS().GetCellFaceOrientations()[cell_local_id];
  const auto& sigma_t = sweep_chunk.xs_.at(cell.block_id)->GetSigmaTotal();

  constexpr std::size_t matrix_size =
    static_cast<std::size_t>(NumNodes) * static_cast<std::size_t>(NumNodes);
  constexpr auto Idx = [](std::size_t i, std::size_t j) -> std::size_t { return i * NumNodes + j; };

  std::array<double, matrix_size> mass_matrix{};
  PRAGMA_UNROLL
  for (std::size_t i = 0; i < NumNodes; ++i)
  {
    PRAGMA_UNROLL
    for (std::size_t j = 0; j < NumNodes; ++j)
      mass_matrix[Idx(i, j)] = M(i, j);
  }

  // Scratch of one block of groups, reused across cells: the solution b[k * N + i] of group g0 + k
  // at node i, and the angular source nodal_angular_source[i * block_len + k].
  auto& workspace = sweep_chunk.workspace_;
  std::array<double, matrix_size> Amat{};
  auto& b = workspace.rhs_values;
  b.resize(static_cast<std::size_t>(block_size) * NumNodes);
  auto& sigma_block = workspace.sigma_t_group_block;
  sigma_block.reserve(block_size);
  auto& face_mu_values = workspace.face_mu_values;
  face_mu_values.resize(cell_num_faces);
  auto& nodal_angular_source = workspace.nodal_angular_source;
  nodal_angular_source.resize(static_cast<std::size_t>(NumNodes) * block_size);
  auto& upwind_psi = workspace.upwind_psi;
  auto& downwind_psi = workspace.downwind_psi;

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

    PRAGMA_UNROLL
    for (std::size_t i = 0; i < NumNodes; ++i)
    {
      PRAGMA_UNROLL
      for (std::size_t j = 0; j < NumNodes; ++j)
        Amat[Idx(i, j)] = omega.Dot(G(i, j));
    }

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

      const auto Ms_f = M_surf[f];
      const std::size_t num_face_nodes = cell_mapping.GetNumFaceNodes(f);
      const double mu_f = -face_mu_values[f];

      for (std::size_t fj = 0; fj < num_face_nodes; ++fj)
      {
        const int j = cell_mapping.MapFaceNode(f, fj);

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

        for (std::size_t fi = 0; fi < num_face_nodes; ++fi)
        {
          const int i = cell_mapping.MapFaceNode(f, fi);
          Amat[Idx(i, j)] += mu_f * Ms_f(fi, fj);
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
    const double* __restrict m2d_row = m2d_op.data() + dir_moment_offset;
    const double* __restrict d2m_row = d2m_op.data() + dir_moment_offset;

    // The storage holds a cell and direction group-major, like b. It can be psi_old, so it is not
    // restrict: a block writes only its own groups, after it has read them.
    double* psi_new =
      destination_psi != nullptr
        ? destination_psi->GetCellAngleData(cell_local_id, direction_num, groupset.id)
        : nullptr;

    for (unsigned int g0 = 0; g0 < gs_size; g0 += block_size)
    {
      const auto g1 = std::min(g0 + block_size, gs_size);
      const auto block_len = g1 - g0;
      sigma_block.resize(block_len);
      std::fill_n(b.begin(), static_cast<std::size_t>(block_len) * NumNodes, 0.0);

      // Upwind angular flux.
      std::size_t upwind_index = 0;
      for (std::size_t f = 0; f < cell_num_faces; ++f)
      {
        if (face_orientations[f] != FaceOrientation::INCOMING)
          continue;

        const auto Ms_f = M_surf[f];
        const std::size_t num_face_nodes = cell_mapping.GetNumFaceNodes(f);
        const double mu_f = -face_mu_values[f];

        for (std::size_t fj = 0; fj < num_face_nodes; ++fj)
        {
          const double* psi = upwind_psi[upwind_index++];
          if (not psi)
            continue;
          psi += g0;

          for (std::size_t fi = 0; fi < num_face_nodes; ++fi)
          {
            const int i = cell_mapping.MapFaceNode(f, fi);
            const double mu_Nij = mu_f * Ms_f(fi, fj);
            for (std::size_t rel = 0; rel < block_len; ++rel)
              b[rel * NumNodes + i] += psi[rel] * mu_Nij;
          }
        }
      }

      ComputeAngularSourceBlock(cell_transport_view,
                                NumNodes,
                                sweep_chunk.num_moments_,
                                gs_gi,
                                g0,
                                g1,
                                m2d_row,
                                sweep_chunk.source_moments_,
                                nodal_angular_source.data());

      for (unsigned int gsg = g0; gsg < g1; ++gsg)
      {
        const std::size_t rel = gsg - g0;
        double sigma_tg = sigma_t[gs_gi + gsg];
        if constexpr (time_dependent)
          sigma_tg += tau_gsg[gsg];
        sigma_block[rel] = sigma_tg;

        auto* __restrict bg = &b[rel * NumNodes];
        std::array<double, NumNodes> nodal_source{};
        PRAGMA_UNROLL
        for (std::size_t i = 0; i < NumNodes; ++i)
          nodal_source[i] = nodal_angular_source[i * block_len + rel];

        if constexpr (time_dependent)
        {
          if (sweep_chunk.include_rhs_time_term_ and psi_old)
          {
            const double tau = tau_gsg[gsg];
            const double* __restrict psi_old_g = psi_old + static_cast<std::size_t>(gsg) * NumNodes;
            for (std::size_t j = 0; j < NumNodes; ++j)
              nodal_source[j] += tau * psi_old_g[j];
          }
        }

        PRAGMA_UNROLL
        for (std::size_t i = 0; i < NumNodes; ++i)
        {
          double value = 0.0;
          const auto* row = &mass_matrix[Idx(i, 0)];
          PRAGMA_UNROLL
          for (std::size_t j = 0; j < NumNodes; ++j)
            value += row[j] * nodal_source[j];
          bg[i] += value;
        }
      }

      std::size_t k = 0;

      for (; k + Simd::size <= block_len; k += Simd::size)
        detail::SimdBatchSolve<NumNodes>(
          Amat.data(), mass_matrix.data(), &sigma_block[k], &b[k * NumNodes]);

      for (; k < block_len; ++k)
      {
        const double sigma_tg = sigma_block[k];

        std::array<double, matrix_size> A{};
        PRAGMA_UNROLL
        for (std::size_t i = 0; i < NumNodes; ++i)
        {
          PRAGMA_UNROLL
          for (std::size_t j = 0; j < NumNodes; ++j)
            A[Idx(i, j)] = Amat[Idx(i, j)] + sigma_tg * mass_matrix[Idx(i, j)];
        }

        auto* __restrict bg = &b[k * NumNodes];

        for (std::size_t pivot = 0; pivot < NumNodes; ++pivot)
        {
          const double inv = 1.0 / A[Idx(pivot, pivot)];
          for (std::size_t row = pivot + 1; row < NumNodes; ++row)
          {
            const double factor = A[Idx(row, pivot)] * inv;
            bg[row] -= factor * bg[pivot];
            PRAGMA_UNROLL
            for (std::size_t col = pivot + 1; col < NumNodes; ++col)
              A[Idx(row, col)] -= factor * A[Idx(pivot, col)];
          }
        }

        for (std::size_t pivot = NumNodes; pivot-- > 0;)
        {
          PRAGMA_UNROLL
          for (std::size_t col = pivot + 1; col < NumNodes; ++col)
            bg[pivot] -= A[Idx(pivot, col)] * bg[col];
          bg[pivot] /= A[Idx(pivot, pivot)];
        }
      }

      // Add the angular flux to the flux moments of each node for the block's groups. The moments
      // of a node are contiguous in memory, so this writes them in order.
      for (std::size_t i = 0; i < NumNodes; ++i)
      {
        for (unsigned int m = 0; m < sweep_chunk.num_moments_; ++m)
        {
          const double w = d2m_row[m];
          double* __restrict phi =
            &sweep_chunk.destination_phi_[cell_transport_view.MapBlockDOF(i, m, gs_gi) + g0];
          for (unsigned int rel = 0; rel < block_len; ++rel)
            phi[rel] += w * b[static_cast<std::size_t>(rel) * NumNodes + i];
        }
      }

      if (psi_new != nullptr)
      {
        const std::size_t block_offset = static_cast<std::size_t>(g0) * NumNodes;
        const std::size_t num_values = static_cast<std::size_t>(block_len) * NumNodes;
        if constexpr (time_dependent)
        {
          const double theta = sweep_chunk.problem_.GetTheta();
          const double inv_theta = 1.0 / theta;
          for (std::size_t v = 0; v < num_values; ++v)
          {
            const double psi_old_val = psi_old ? psi_old[block_offset + v] : 0.0;
            psi_new[block_offset + v] = inv_theta * (b[v] + (theta - 1.0) * psi_old_val);
          }
        }
        else
          std::copy_n(b.data(), num_values, psi_new + block_offset);
      }

      // Outflow and downwind angular flux.
      std::size_t downwind_index = 0;
      for (std::size_t f = 0; f < cell_num_faces; ++f)
      {
        if (face_orientations[f] != FaceOrientation::OUTGOING)
          continue;

        const auto IntF_shapeI = IntS_shapeI[f];
        const std::size_t num_face_nodes = cell_mapping.GetNumFaceNodes(f);
        const double mu_wt_f = wt * face_mu_values[f];

        for (std::size_t fi = 0; fi < num_face_nodes; ++fi)
        {
          const int i = cell_mapping.MapFaceNode(f, fi);

          const double flux_i = mu_wt_f * IntF_shapeI(fi);
          for (std::size_t rel = 0; rel < block_len; ++rel)
            cell_outflow_view.Add(f, gs_gi + g0 + rel, flux_i * b[rel * NumNodes + i]);

          double* psi = downwind_psi[downwind_index++];
          if (psi != nullptr)
          {
            psi += g0;
            for (std::size_t rel = 0; rel < block_len; ++rel)
              psi[rel] = b[rel * NumNodes + i];
          }
        }
      }
    }
  }

  QueueNonlocalOutgoingPsi(workspace, *sweep_chunk.async_comm_);
}

template <unsigned int NumNodes>
void
CBCSweepChunk::Sweep_FixedN(AngleSet& angle_set)
{
  CALI_CXX_MARK_SCOPE("Sweep_FixedN");

  CBC_Sweep_FixedN<NumNodes, false>(*this, angle_set);
}

template void CBC_Sweep_FixedN<2, false>(CBCSweepChunk&, AngleSet&);
template void CBC_Sweep_FixedN<3, false>(CBCSweepChunk&, AngleSet&);
template void CBC_Sweep_FixedN<4, false>(CBCSweepChunk&, AngleSet&);
template void CBC_Sweep_FixedN<5, false>(CBCSweepChunk&, AngleSet&);
template void CBC_Sweep_FixedN<6, false>(CBCSweepChunk&, AngleSet&);
template void CBC_Sweep_FixedN<7, false>(CBCSweepChunk&, AngleSet&);
template void CBC_Sweep_FixedN<8, false>(CBCSweepChunk&, AngleSet&);

template void CBC_Sweep_FixedN<2, true>(CBCSweepChunkTD&, AngleSet&);
template void CBC_Sweep_FixedN<3, true>(CBCSweepChunkTD&, AngleSet&);
template void CBC_Sweep_FixedN<4, true>(CBCSweepChunkTD&, AngleSet&);
template void CBC_Sweep_FixedN<5, true>(CBCSweepChunkTD&, AngleSet&);
template void CBC_Sweep_FixedN<6, true>(CBCSweepChunkTD&, AngleSet&);
template void CBC_Sweep_FixedN<7, true>(CBCSweepChunkTD&, AngleSet&);
template void CBC_Sweep_FixedN<8, true>(CBCSweepChunkTD&, AngleSet&);

template void CBCSweepChunk::Sweep_FixedN<2>(AngleSet&);
template void CBCSweepChunk::Sweep_FixedN<3>(AngleSet&);
template void CBCSweepChunk::Sweep_FixedN<4>(AngleSet&);
template void CBCSweepChunk::Sweep_FixedN<5>(AngleSet&);
template void CBCSweepChunk::Sweep_FixedN<6>(AngleSet&);
template void CBCSweepChunk::Sweep_FixedN<7>(AngleSet&);
template void CBCSweepChunk::Sweep_FixedN<8>(AngleSet&);

} // namespace opensn
