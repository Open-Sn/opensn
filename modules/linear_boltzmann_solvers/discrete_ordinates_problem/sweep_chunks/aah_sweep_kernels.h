// SPDX-FileCopyrightText: 2025 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#pragma once

#include "framework/data_types/dense_matrix.h"
#include "framework/data_types/vector.h"
#include "framework/mesh/mesh/mesh.h"
#include "framework/math/spatial_discretization/finite_element/unit_cell_matrix_store.h"
#include "framework/math/spatial_discretization/spatial_discretization.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/discrete_ordinates_problem.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep/fluds/aah_fluds.h"
#include "modules/linear_boltzmann_solvers/lbs_problem/lbs_structs.h"
#include "modules/linear_boltzmann_solvers/lbs_problem/lbs_view.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep_chunks/aah_sweep_chunk.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep_chunks/aah_cell_sweep_data.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/psi_storage/cpu_psi_local_storage.h"
#include "framework/utils/error.h"
#include <algorithm>

namespace opensn
{

struct AAHSweepData
{
  const std::shared_ptr<Mesh>& grid;
  const SpatialDiscretization& discretization;
  const UnitCellMatrixStore& unit_cell_matrices;
  const std::vector<CellLBSView>& cell_transport_views;
  std::vector<CellOutflowView>& cell_outflow_views;
  /// Groupset block of the source moments.
  std::span<const double> source_moments;
  const LBSGroupset& groupset;
  const BlockID2XSMap& xs;
  const unsigned int num_moments;
  const unsigned int max_num_cell_dofs;
  const unsigned int min_num_cell_dofs;
  const bool save_angular_flux;
  /// Groupset block of the scalar flux moments.
  std::span<double> destination_phi;
  /// Angular flux the sweep saves to; written only if save_angular_flux.
  CpuPsiLocalStorage& destination_psi;
  bool surface_source_active;
  bool include_rhs_time_term;
  DiscreteOrdinatesProblem& problem;
  const CpuPsiLocalStorage* psi_old; // nullptr for steady sweeps
  /// Groups of one SIMD group block (ComputeGroupBlockSize). The scratch of a kernel holds a whole
  /// number of group blocks (ComputeScratchBlockSize).
  unsigned int group_block_size;
  /**
   * Cell data of the fixed-N and unified kernels.
   * The time-dependent generic kernel reads the cells, their mappings, and their unit matrices
   * instead, and gets nullptr.
   */
  const AAHCellSweepData* cells;
  /// Where the fixed-N and unified kernels read the source moments and add the flux moments.
  SweepChunk::GroupsetMoments moments;
};

/**
 * Evaluates the angular source of direction m2d_row at every node of a cell for the groups
 * [g0, g1) of the groupset: entry i * (g1 - g0) + g - g0 of nodal_source receives the source of
 * group g at node i, from the groupset's source moments. This is ComputeAngularSourceBlock with the
 * moments located by `moments` instead of the cell's transport view.
 */
inline void
ComputeAngularSourceBlock(const SweepChunk::GroupsetMoments& moments,
                          std::size_t first_node,
                          std::size_t num_nodes,
                          unsigned int num_moments,
                          std::size_t g0,
                          std::size_t g1,
                          const double* m2d_row,
                          double* nodal_source)
{
  const std::size_t block_len = g1 - g0;
  std::fill_n(nodal_source, num_nodes * block_len, 0.0);
  for (std::size_t i = 0; i < num_nodes; ++i)
  {
    double* __restrict s_i = nodal_source + i * block_len;
    for (unsigned int m = 0; m < num_moments; ++m)
    {
      const double w = m2d_row[m];
      const double* __restrict q = moments.source + moments.Index(first_node + i, m) + g0;
      for (std::size_t k = 0; k < block_len; ++k)
        s_i[k] += w * q[k];
    }
  }
}

/**
 * Generic sweep kernel (scalar), parameterized by time dependence. It processes the groups of the
 * groupset in scratch blocks of ComputeScratchBlockSize groups, so its scratch holds one block.
 */
template <bool time_dependent>
inline void
AAH_Sweep_Generic(AAHSweepData& data, AngleSet& angle_set)
{
  const auto& groupset = data.groupset;
  const auto gs_size = groupset.GetNumGroups();
  const auto gs_gi = groupset.first_group;
  const auto block_size = ComputeScratchBlockSize(data.group_block_size, gs_size);
  OpenSnLogicalErrorIf(block_size == 0, "AAH_Sweep_Generic: the scratch block size is zero.");

  int deploc_face_counter = -1;
  int preloc_face_counter = -1;

  auto& fluds = dynamic_cast<AAH_FLUDS&>(angle_set.GetFLUDS());
  const auto& m2d_op = groupset.quadrature->GetMomentToDiscreteOperator();
  const auto& d2m_op = groupset.quadrature->GetDiscreteToMomentOperator();

  DenseMatrix<double> Amat(data.max_num_cell_dofs, data.max_num_cell_dofs);
  DenseMatrix<double> Atemp(data.max_num_cell_dofs, data.max_num_cell_dofs);
  // Solution of group g0 + k of a block, at the cell's nodes.
  std::vector<Vector<double>> b(block_size, Vector<double>(data.max_num_cell_dofs, 0.0));
  std::vector<double> source(data.max_num_cell_dofs);
  std::vector<double> nodal_source(static_cast<size_t>(data.max_num_cell_dofs) * block_size);
  // Angular flux of each incoming face node, and destination of each outgoing face node, in face
  // order. Both point to all the groups of the groupset.
  std::vector<const double*> upwind_psi;
  std::vector<double*> downwind_psi;

  const auto& spds = angle_set.GetSPDS();
  const auto& spls = spds.GetLocalSubgrid();
  const size_t num_spls = spls.size();

  for (size_t spls_index = 0; spls_index < num_spls; ++spls_index)
  {
    const auto cell_local_id = spls[spls_index];
    auto& cell = data.grid->GetLocalCell(cell_local_id);
    const auto& cell_transport_view = data.cell_transport_views[cell_local_id];
    auto& cell_outflow_view = data.cell_outflow_views[cell_local_id];
    const auto& cell_mapping = data.discretization.GetCellMapping(cell);
    const size_t cell_num_faces = cell.faces.size();
    const size_t cell_num_nodes = cell_mapping.GetNumNodes();

    const auto& face_orientations = spds.GetCellFaceOrientations()[cell_local_id];
    std::vector<double> face_mu_values(cell_num_faces);

    const auto& xs = data.xs.at(cell.block_id);
    const auto& sigma_t = xs->GetSigmaTotal();

    std::vector<double> tau_gsg;
    if constexpr (time_dependent)
    {
      const auto& inv_velg = data.xs.at(cell.block_id)->GetInverseVelocity();
      const double theta = data.problem.GetTheta();
      const double inv_theta = 1.0 / theta;
      const double dt = data.problem.GetTimeStep();
      const double inv_dt = 1.0 / dt;
      tau_gsg.assign(gs_size, 0.0);
      for (size_t gsg = 0; gsg < gs_size; ++gsg)
        tau_gsg[gsg] = inv_velg[gs_gi + gsg] * inv_theta * inv_dt;
    }

    const auto unit_matrices = data.unit_cell_matrices[cell_local_id];
    const auto& G = unit_matrices.intV_shapeI_gradshapeJ;
    const auto& M = unit_matrices.intV_shapeI_shapeJ;
    const auto& M_surf = unit_matrices.intS_shapeFI_shapeFJ;
    const auto& IntS_shapeI = unit_matrices.intS_shapeFI;

    const int ni_deploc_face_counter = deploc_face_counter;
    const int ni_preloc_face_counter = preloc_face_counter;
    const std::vector<std::uint32_t>& as_angle_indices = angle_set.GetAngleIndices();

    for (size_t as_ss_idx = 0; as_ss_idx < as_angle_indices.size(); ++as_ss_idx)
    {
      const auto direction_num = as_angle_indices[as_ss_idx];
      const auto omega = groupset.quadrature->GetOmega(direction_num);
      const auto wt = groupset.quadrature->GetWeight(direction_num);

      deploc_face_counter = ni_deploc_face_counter;
      preloc_face_counter = ni_preloc_face_counter;

      for (size_t i = 0; i < cell_num_nodes; ++i)
        for (size_t j = 0; j < cell_num_nodes; ++j)
          Amat(i, j) = omega.Dot(G(i, j));

      for (size_t f = 0; f < cell_num_faces; ++f)
        face_mu_values[f] = omega.Dot(cell.faces[f].normal);

      // Add the incoming face terms to Amat and find the upwind angular flux of each face node.
      // The face counters advance in the face order that AAH_FLUDS assigned its slots in.
      upwind_psi.clear();
      int in_face_counter = -1;
      for (size_t f = 0; f < cell_num_faces; ++f)
      {
        if (face_orientations[f] != FaceOrientation::INCOMING)
          continue;

        auto& cell_face = cell.faces[f];
        const bool is_local_face = cell_transport_view.IsFaceLocal(f);
        const bool is_boundary_face = not cell_face.has_neighbor;

        if (is_local_face)
          ++in_face_counter;
        else if (not is_boundary_face)
          ++preloc_face_counter;

        const size_t num_face_nodes = cell_mapping.GetNumFaceNodes(f);
        for (size_t fj = 0; fj < num_face_nodes; ++fj)
        {
          const double* psi = nullptr;
          if (is_local_face)
            psi = fluds.UpwindPsi(spls_index, in_face_counter, fj, 0, as_ss_idx);
          else if (not is_boundary_face)
            psi = fluds.NLUpwindPsi(preloc_face_counter, fj, 0, as_ss_idx);
          else
            psi = angle_set.PsiBoundary(cell_face.neighbor_id,
                                        direction_num,
                                        cell_local_id,
                                        f,
                                        fj,
                                        0,
                                        data.surface_source_active);
          upwind_psi.push_back(psi);
        }

        for (size_t fi = 0; fi < num_face_nodes; ++fi)
        {
          const int i = cell_mapping.MapFaceNode(f, fi);
          for (size_t fj = 0; fj < num_face_nodes; ++fj)
          {
            const int j = cell_mapping.MapFaceNode(f, fj);
            Amat(i, j) += -face_mu_values[f] * M_surf[f](fi, fj);
          }
        }
      }

      // Find where the angular flux of each outgoing face node goes, or nullptr for a boundary
      // that does not reflect.
      downwind_psi.clear();
      int out_face_counter = -1;
      for (size_t f = 0; f < cell_num_faces; ++f)
      {
        if (face_orientations[f] != FaceOrientation::OUTGOING)
          continue;

        ++out_face_counter;
        const auto& face = cell.faces[f];
        const bool is_local_face = cell_transport_view.IsFaceLocal(f);
        const bool is_boundary_face = not face.has_neighbor;
        const bool is_reflecting_boundary_face =
          (is_boundary_face and angle_set.GetBoundaries()[face.neighbor_id]->IsReflecting());

        if (not is_boundary_face and not is_local_face)
          ++deploc_face_counter;

        const size_t num_face_nodes = cell_mapping.GetNumFaceNodes(f);
        for (size_t fi = 0; fi < num_face_nodes; ++fi)
        {
          double* psi = nullptr;
          if (is_local_face)
            psi = fluds.OutgoingPsi(spls_index, out_face_counter, fi, as_ss_idx);
          else if (not is_boundary_face)
            psi = fluds.NLOutgoingPsi(deploc_face_counter, fi, as_ss_idx);
          else if (is_reflecting_boundary_face)
            psi = angle_set.PsiReflected(face.neighbor_id, direction_num, cell_local_id, f, fi);
          downwind_psi.push_back(psi);
        }
      }

      // psi_old of this cell and direction, group-major: group g at node i is g * N + i.
      const double* psi_old =
        (time_dependent and data.psi_old)
          ? data.psi_old->GetCellAngleData(cell_local_id, direction_num, groupset.id)
          : nullptr;
      // Group-major like the solution. It can be psi_old: a block writes only its own
      // groups, after it has read them.
      double* psi_new =
        data.save_angular_flux
          ? data.destination_psi.GetCellAngleData(cell_local_id, direction_num, groupset.id)
          : nullptr;
      const double* m2d_row = m2d_op.data() + direction_num * static_cast<size_t>(data.num_moments);
      const double* d2m_row = d2m_op.data() + direction_num * static_cast<size_t>(data.num_moments);

      for (size_t g0 = 0; g0 < gs_size; g0 += block_size)
      {
        const size_t g1 = std::min<size_t>(g0 + block_size, gs_size);
        const size_t block_len = g1 - g0;

        for (size_t rel = 0; rel < block_len; ++rel)
          for (size_t i = 0; i < cell_num_nodes; ++i)
            b[rel](i) = 0.0;

        // Upwind angular flux.
        std::size_t upwind_base = 0;
        for (size_t f = 0; f < cell_num_faces; ++f)
        {
          if (face_orientations[f] != FaceOrientation::INCOMING)
            continue;

          const size_t num_face_nodes = cell_mapping.GetNumFaceNodes(f);
          for (size_t fi = 0; fi < num_face_nodes; ++fi)
          {
            const int i = cell_mapping.MapFaceNode(f, fi);
            for (size_t fj = 0; fj < num_face_nodes; ++fj)
            {
              const double* psi = upwind_psi[upwind_base + fj];
              if (not psi)
                continue;

              const double mu_Nij = -face_mu_values[f] * M_surf[f](fi, fj);
              for (size_t rel = 0; rel < block_len; ++rel)
                b[rel](i) += psi[g0 + rel] * mu_Nij;
            }
          }
          upwind_base += num_face_nodes;
        }

        ComputeAngularSourceBlock(cell_transport_view,
                                  cell_num_nodes,
                                  data.num_moments,
                                  gs_gi,
                                  g0,
                                  g1,
                                  m2d_row,
                                  data.source_moments,
                                  nodal_source.data());

        for (size_t gsg = g0; gsg < g1; ++gsg)
        {
          const size_t rel = gsg - g0;
          double sigma_tg = sigma_t[gs_gi + gsg];
          if constexpr (time_dependent)
            sigma_tg += tau_gsg[gsg];

          for (size_t i = 0; i < cell_num_nodes; ++i)
          {
            double temp_src = nodal_source[i * block_len + rel];

            if constexpr (time_dependent)
            {
              if (data.include_rhs_time_term and psi_old)
                temp_src += tau_gsg[gsg] * psi_old[gsg * cell_num_nodes + i];
            }

            source[i] = temp_src;
          }

          for (size_t i = 0; i < cell_num_nodes; ++i)
          {
            double temp = 0.0;
            for (size_t j = 0; j < cell_num_nodes; ++j)
            {
              const double Mij = M(i, j);
              Atemp(i, j) = Amat(i, j) + Mij * sigma_tg;
              temp += Mij * source[j];
            }
            b[rel](i) += temp;
          }

          GaussElimination(Atemp, b[rel], cell_num_nodes);
        }

        for (unsigned int m = 0; m < data.num_moments; ++m)
        {
          const auto wn_d2m = d2m_row[m];
          for (size_t i = 0; i < cell_num_nodes; ++i)
          {
            const size_t ir = cell_transport_view.MapBlockDOF(i, m, gs_gi);
            for (size_t gsg = g0; gsg < g1; ++gsg)
              data.destination_phi[ir + gsg] += wn_d2m * b[gsg - g0](i);
          }
        }

        if (psi_new)
        {
          double theta = 1.0;
          double inv_theta = 1.0;
          if constexpr (time_dependent)
          {
            theta = data.problem.GetTheta();
            inv_theta = 1.0 / theta;
          }

          for (size_t gsg = g0; gsg < g1; ++gsg)
          {
            for (size_t i = 0; i < cell_num_nodes; ++i)
            {
              const size_t k = gsg * cell_num_nodes + i;
              const double psi_sol = b[gsg - g0](i);
              if constexpr (time_dependent)
              {
                const double psi_old_val = psi_old ? psi_old[k] : 0.0;
                psi_new[k] = inv_theta * (psi_sol + (theta - 1.0) * psi_old_val);
              }
              else
              {
                psi_new[k] = psi_sol;
              }
            }
          }
        }

        // Outflow and downwind angular flux.
        std::size_t downwind_index = 0;
        for (size_t f = 0; f < cell_num_faces; ++f)
        {
          if (face_orientations[f] != FaceOrientation::OUTGOING)
            continue;

          const auto& IntF_shapeI = IntS_shapeI[f];
          const size_t num_face_nodes = cell_mapping.GetNumFaceNodes(f);
          for (size_t fi = 0; fi < num_face_nodes; ++fi)
          {
            const int i = cell_mapping.MapFaceNode(f, fi);

            for (size_t gsg = g0; gsg < g1; ++gsg)
              cell_outflow_view.Add(
                f, gs_gi + gsg, wt * face_mu_values[f] * b[gsg - g0](i) * IntF_shapeI(fi));

            double* psi = downwind_psi[downwind_index++];
            if (psi)
            {
              for (size_t gsg = g0; gsg < g1; ++gsg)
                psi[gsg] = b[gsg - g0](i);
            }
          }
        }
      }
    }
  }
}

/**
 * Per-cell dispatch sweep kernel (steady-state only). Unlike Sweep_FixedN<N>, which specializes
 * an entire mesh sweep at compile time and requires every cell to share the same node count N in
 * [2, 8], this kernel picks a solve strategy independently for each cell: SimdBatchSolve<N>
 * (compile-time N) when this cell's own node count is in [2, 8], else the runtime-N
 * SimdBatchSolveDynamic, with a scalar GaussEliminateDynamic tail for any group-block
 * remainder that doesn't fill a whole SIMD lane group. This replaces AAH_Sweep_Generic<false> as
 * the fallback used whenever Sweep_FixedN<N>'s whole-mesh restriction doesn't apply -- meshes with
 * mixed cell topologies, or a uniform N outside [2, 8] -- turning what used to be an
 * all-or-nothing option (one stray cell forces the entire mesh to the fully scalar generic kernel)
 * into a per-cell solve decision.
 *
 * FLUDS slot indexing invariant: deploc_face_counter/preloc_face_counter must be incremented in
 * exactly the same per-cell, per-face order as AAH_Sweep_Generic/AAH_Sweep_FixedN, since
 * AAH_FLUDS::SlotDynamics allocated FLUDS slots assuming that exact traversal order.
 */
inline void
AAH_Sweep_Unified(AAHSweepData& data, AngleSet& angle_set)
{
  const auto& groupset = data.groupset;
  const auto gs_size = groupset.GetNumGroups();
  const auto gs_gi = groupset.first_group;
  const auto block_size = ComputeScratchBlockSize(data.group_block_size, gs_size);

  int deploc_face_counter = -1;
  int preloc_face_counter = -1;

  auto& fluds = dynamic_cast<AAH_FLUDS&>(angle_set.GetFLUDS());
  const auto& m2d_op = groupset.quadrature->GetMomentToDiscreteOperator();
  const auto& d2m_op = groupset.quadrature->GetDiscreteToMomentOperator();

  // Scratch of one block of groups: the solution b[k * N + i] of group g0 + k at node i, and the
  // angular source nodal_source[i * block_len + k].
  const size_t max_n = data.max_num_cell_dofs;
  std::vector<double> Amat(max_n * max_n, 0.0);
  std::vector<double> mass_matrix(max_n * max_n, 0.0);
  std::vector<double> b(static_cast<size_t>(block_size) * max_n, 0.0);
  std::vector<double> sigma_block;
  sigma_block.reserve(block_size);
  std::vector<double> A_scratch(max_n * max_n * Simd::size, 0.0);
  std::vector<double> rhs_scratch(max_n * Simd::size, 0.0);
  std::vector<double> nodal_source(max_n * block_size, 0.0);
  std::vector<double> face_mu_values;
  // Angular flux of each incoming face node, and destination of each outgoing face node, in face
  // order. Both point to all the groups of the groupset.
  std::vector<const double*> upwind_psi;
  std::vector<double*> downwind_psi;

  const auto& spds = angle_set.GetSPDS();
  const auto& spls = spds.GetLocalSubgrid();
  const size_t num_spls = spls.size();

  for (size_t spls_index = 0; spls_index < num_spls; ++spls_index)
  {
    const auto cell_local_id = spls[spls_index];
    const auto& cell_data = data.cells->GetCell(cell_local_id);
    const auto* faces = data.cells->GetFaces(cell_data);
    const auto& cell_transport_view = data.cell_transport_views[cell_local_id];
    auto& cell_outflow_view = data.cell_outflow_views[cell_local_id];
    const size_t cell_num_faces = cell_data.num_faces;
    const size_t N = cell_data.num_nodes;
    const auto Idx = [N](size_t i, size_t j) { return i * N + j; };

    const auto& face_orientations = spds.GetCellFaceOrientations()[cell_local_id];
    // Reused across cells via resize() rather than a fresh heap allocation every cell.
    face_mu_values.resize(cell_num_faces);

    const auto& sigma_t = cell_transport_view.GetXS().GetSigmaTotal();

    const Vector3* G = data.cells->GetGradientMatrix(cell_data);
    const double* M = data.cells->GetMassMatrix(cell_data);

    for (size_t i = 0; i < N; ++i)
      for (size_t j = 0; j < N; ++j)
        mass_matrix[Idx(i, j)] = M[Idx(i, j)];

    const int ni_deploc_face_counter = deploc_face_counter;
    const int ni_preloc_face_counter = preloc_face_counter;
    const std::vector<std::uint32_t>& as_angle_indices = angle_set.GetAngleIndices();

    for (size_t as_ss_idx = 0; as_ss_idx < as_angle_indices.size(); ++as_ss_idx)
    {
      const auto direction_num = as_angle_indices[as_ss_idx];
      const auto omega = groupset.quadrature->GetOmega(direction_num);
      const auto wt = groupset.quadrature->GetWeight(direction_num);

      deploc_face_counter = ni_deploc_face_counter;
      preloc_face_counter = ni_preloc_face_counter;

      for (size_t i = 0; i < N; ++i)
        for (size_t j = 0; j < N; ++j)
          Amat[Idx(i, j)] = omega.Dot(G[Idx(i, j)]);

      for (size_t f = 0; f < cell_num_faces; ++f)
        face_mu_values[f] = omega.Dot(faces[f].normal);

      // Add the incoming face terms to Amat and find the upwind angular flux of each face node.
      // The face counters advance in the face order that AAH_FLUDS assigned its slots in.
      upwind_psi.clear();
      int in_face_counter = -1;
      for (size_t f = 0; f < cell_num_faces; ++f)
      {
        if (face_orientations[f] != FaceOrientation::INCOMING)
          continue;

        const auto& cell_face = faces[f];
        const bool is_local_face = cell_face.is_local;
        const bool is_boundary_face = not cell_face.has_neighbor;

        if (is_local_face)
          ++in_face_counter;
        else if (not is_boundary_face)
          ++preloc_face_counter;

        const size_t num_face_nodes = cell_face.num_nodes;
        const int* face_nodes = data.cells->GetFaceNodes(cell_face);
        const double* face_mass = data.cells->GetFaceMassMatrix(cell_face);
        for (size_t fj = 0; fj < num_face_nodes; ++fj)
        {
          const double* psi = nullptr;
          if (is_local_face)
            psi = fluds.UpwindPsi(spls_index, in_face_counter, fj, 0, as_ss_idx);
          else if (not is_boundary_face)
            psi = fluds.NLUpwindPsi(preloc_face_counter, fj, 0, as_ss_idx);
          else
            psi = angle_set.PsiBoundary(cell_face.neighbor_id,
                                        direction_num,
                                        cell_local_id,
                                        f,
                                        fj,
                                        0,
                                        data.surface_source_active);
          upwind_psi.push_back(psi);
        }

        for (size_t fi = 0; fi < num_face_nodes; ++fi)
        {
          const int i = face_nodes[fi];
          for (size_t fj = 0; fj < num_face_nodes; ++fj)
          {
            const int j = face_nodes[fj];
            Amat[Idx(i, j)] += -face_mu_values[f] * face_mass[fi * num_face_nodes + fj];
          }
        }
      }

      // Find where the angular flux of each outgoing face node goes, or nullptr for a boundary
      // that does not reflect.
      downwind_psi.clear();
      int out_face_counter = -1;
      for (size_t f = 0; f < cell_num_faces; ++f)
      {
        if (face_orientations[f] != FaceOrientation::OUTGOING)
          continue;

        ++out_face_counter;
        const auto& face = faces[f];
        const bool is_local_face = face.is_local;
        const bool is_boundary_face = not face.has_neighbor;
        const bool is_reflecting_boundary_face =
          (is_boundary_face and angle_set.GetBoundaries()[face.neighbor_id]->IsReflecting());

        if (not is_boundary_face and not is_local_face)
          ++deploc_face_counter;

        const size_t num_face_nodes = face.num_nodes;
        for (size_t fi = 0; fi < num_face_nodes; ++fi)
        {
          double* psi = nullptr;
          if (is_local_face)
            psi = fluds.OutgoingPsi(spls_index, out_face_counter, fi, as_ss_idx);
          else if (not is_boundary_face)
            psi = fluds.NLOutgoingPsi(deploc_face_counter, fi, as_ss_idx);
          else if (is_reflecting_boundary_face)
            psi = angle_set.PsiReflected(face.neighbor_id, direction_num, cell_local_id, f, fi);
          downwind_psi.push_back(psi);
        }
      }

      const auto dir_moment_offset =
        static_cast<size_t>(direction_num) * static_cast<size_t>(data.num_moments);
      const double* m2d_row = m2d_op.data() + dir_moment_offset;
      const double* d2m_row = d2m_op.data() + dir_moment_offset;

      // The solution is group-major, b[g * N + i], as is the cell's block of the storage.
      double* cell_psi_data =
        data.save_angular_flux
          ? data.destination_psi.GetCellAngleData(
              static_cast<std::uint32_t>(cell_local_id), direction_num, groupset.id)
          : nullptr;

      for (unsigned int g0 = 0; g0 < gs_size; g0 += block_size)
      {
        const auto g1 = std::min(g0 + block_size, gs_size);
        const auto block_len = g1 - g0;
        sigma_block.resize(block_len);
        std::fill_n(b.begin(), static_cast<size_t>(block_len) * N, 0.0);

        // Upwind angular flux.
        std::size_t upwind_base = 0;
        for (size_t f = 0; f < cell_num_faces; ++f)
        {
          if (face_orientations[f] != FaceOrientation::INCOMING)
            continue;

          const auto& cell_face = faces[f];
          const size_t num_face_nodes = cell_face.num_nodes;
          const int* face_nodes = data.cells->GetFaceNodes(cell_face);
          const double* face_mass = data.cells->GetFaceMassMatrix(cell_face);
          for (size_t fi = 0; fi < num_face_nodes; ++fi)
          {
            const int i = face_nodes[fi];
            for (size_t fj = 0; fj < num_face_nodes; ++fj)
            {
              const double* psi = upwind_psi[upwind_base + fj];
              if (not psi)
                continue;

              const double mu_Nij = -face_mu_values[f] * face_mass[fi * num_face_nodes + fj];
              for (size_t rel = 0; rel < block_len; ++rel)
                b[rel * N + i] += psi[g0 + rel] * mu_Nij;
            }
          }
          upwind_base += num_face_nodes;
        }

        ComputeAngularSourceBlock(data.moments,
                                  cell_data.first_node,
                                  N,
                                  data.num_moments,
                                  g0,
                                  g1,
                                  m2d_row,
                                  nodal_source.data());

        for (unsigned int gsg = g0; gsg < g1; ++gsg)
        {
          const size_t rel = gsg - g0;
          sigma_block[rel] = sigma_t[gs_gi + gsg];

          double* __restrict bg = &b[rel * N];
          for (size_t i = 0; i < N; ++i)
          {
            double value = 0.0;
            for (size_t j = 0; j < N; ++j)
              value += mass_matrix[Idx(i, j)] * nodal_source[j * block_len + rel];
            bg[i] += value;
          }
        }

        size_t k = 0;

        detail::DispatchSimdGroupBlock(N,
                                       block_len,
                                       k,
                                       Amat.data(),
                                       mass_matrix.data(),
                                       sigma_block.data(),
                                       b.data(),
                                       A_scratch.data(),
                                       rhs_scratch.data());

        for (; k < block_len; ++k)
          detail::GaussEliminateDynamic(static_cast<int>(N),
                                        Amat.data(),
                                        mass_matrix.data(),
                                        sigma_block[k],
                                        &b[k * N],
                                        A_scratch.data());

        // Add the angular flux to the flux moments of each node for the block's groups. The
        // moments of a node are contiguous in memory, so this writes them in order.
        for (size_t i = 0; i < N; ++i)
        {
          for (unsigned int m = 0; m < data.num_moments; ++m)
          {
            const double w = d2m_row[m];
            double* __restrict phi =
              &data.moments.phi[data.moments.Index(cell_data.first_node + i, m) + g0];
            for (unsigned int rel = 0; rel < block_len; ++rel)
              phi[rel] += w * b[static_cast<size_t>(rel) * N + i];
          }
        }

        if (cell_psi_data)
          std::copy_n(b.data(),
                      static_cast<size_t>(block_len) * N,
                      cell_psi_data + static_cast<size_t>(g0) * N);

        // Outflow and downwind angular flux.
        std::size_t downwind_index = 0;
        for (size_t f = 0; f < cell_num_faces; ++f)
        {
          if (face_orientations[f] != FaceOrientation::OUTGOING)
            continue;

          const auto& face = faces[f];
          const double* face_shape = data.cells->GetFaceShapeIntegrals(face);
          const int* face_nodes = data.cells->GetFaceNodes(face);
          const size_t num_face_nodes = face.num_nodes;
          for (size_t fi = 0; fi < num_face_nodes; ++fi)
          {
            const int i = face_nodes[fi];

            for (size_t rel = 0; rel < block_len; ++rel)
              cell_outflow_view.Add(
                f, gs_gi + g0 + rel, wt * face_mu_values[f] * b[rel * N + i] * face_shape[fi]);

            double* psi = downwind_psi[downwind_index++];
            if (psi)
            {
              psi += g0;
              for (size_t rel = 0; rel < block_len; ++rel)
                psi[rel] = b[rel * N + i];
            }
          }
        }
      }
    }
  }
}

// Fixed-N kernel (scalar/AVX) is specialized in aah_avx_sweep_chunk.cc.
template <unsigned int NumNodes, bool time_dependent>
void AAH_Sweep_FixedN(AAHSweepData& data, AngleSet& angle_set);

} // namespace opensn
