// SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#pragma once

#include "framework/data_types/dense_matrix.h"
#include "framework/data_types/vector.h"
#include "framework/mesh/mesh/cell.h"
#include "framework/math/spatial_discretization/spatial_discretization.h"
#include "framework/simd/simd_allocator.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/discrete_ordinates_problem.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep/communicators/cbc_async_comm.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep/fluds/cbc_fluds.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep_chunks/aah_cell_sweep_data.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep_chunks/avx_sweep_chunk_utils.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep_chunks/sweep_chunk.h"
#include <algorithm>
#include <array>
#include <span>
#include <type_traits>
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
  SimdVector<double> data;
};

/// Reusable host CBC sweep workspace.
struct CBCSweepWorkspace
{
  /// Staged nonlocal outgoing face psi.
  std::vector<OutgoingFacePsi> nonlocal_outgoing_psi;
  /// First group of the first direction and node on each outgoing neighbor face.
  std::vector<double*> outgoing_psi_by_face;
  /// Outflow pointers by outgoing face, starting at the first group in the groupset.
  std::vector<double*> outflow_by_face;
  /// Number of active entries in `nonlocal_outgoing_psi`.
  std::size_t num_nonlocal_outgoing_psi = 0;
  /// Right-hand side storage for the fixed-node kernel.
  SimdVector<double> rhs_values;
  /// Total cross section plus tau of each group for the fixed-node transient kernel.
  SimdVector<double> transient_sigma_total;
  /// Map of moment degrees of freedom for the fixed-node kernel.
  std::vector<std::size_t> moment_dof_map;
  /// Angular source of one direction at the nodes of the cell, node-major then group.
  SimdVector<double> nodal_angular_source;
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
 * Angular terms of a host CBC sweep in Cartesian geometry: there are none.
 *
 * The CBC kernels get an angular-terms object from GetCBCAngularTerms(sweep_chunk). It adds the
 * terms that couple the directions of a cell, for example the angular-derivative terms of
 * curvilinear geometry. The kernels call it as follows, for each cell:
 * - BeginCell(cell_local_id, cell) before the first direction.
 * - BeginDirection(direction, omega, weight) at the start of each direction. If it returns false,
 *   the kernel does not solve this direction. SetUnsolvedFlux then sets the cell flux.
 * - AddAngularTerms(A, b, ...) after A = omega . G and b = 0, before the face terms.
 * - HasBoundaryInflow(cell_local_id, f) for each incoming boundary face. If it returns false, the
 *   face has no inflow.
 * - AddsMoments(weight). If it returns false, the direction adds nothing to the flux moments.
 * - EndDirection(b, ...) after the outgoing faces, with the cell flux of the direction.
 * The fixed-node kernel uses node-major b (entry i * num_groups + g). The generic kernel uses one
 * vector for each group. This type does nothing, so the kernels compute the Cartesian sweep.
 */
struct CBCNoAngularTerms
{
  void BeginCell(std::uint32_t /*cell_local_id*/, const AAHCellSweepData::Cell& /*cell*/) {}
  bool BeginDirection(unsigned int /*direction*/, const Vector3& /*omega*/, double /*weight*/)
  {
    return true;
  }
  void AddAngularTerms(double* /*A*/,
                       double* /*b*/,
                       std::size_t /*num_nodes*/,
                       std::size_t /*num_groups*/)
  {
  }
  void AddAngularTerms(DenseMatrix<double>& /*A*/,
                       std::vector<Vector<double>>& /*b*/,
                       std::size_t /*num_nodes*/,
                       std::size_t /*num_groups*/)
  {
  }
  bool HasBoundaryInflow(std::uint32_t /*cell_local_id*/, std::size_t /*f*/) const { return true; }
  bool AddsMoments(double /*weight*/) const { return true; }
  void SetUnsolvedFlux(double* /*b*/, std::size_t /*num_nodes*/, std::size_t /*num_groups*/) {}
  void SetUnsolvedFlux(std::vector<Vector<double>>& /*b*/,
                       std::size_t /*num_nodes*/,
                       std::size_t /*num_groups*/)
  {
  }
  void EndDirection(const double* /*b*/, std::size_t /*num_nodes*/, std::size_t /*num_groups*/) {}
  void EndDirection(const std::vector<Vector<double>>& /*b*/,
                    std::size_t /*num_nodes*/,
                    std::size_t /*num_groups*/)
  {
  }
};

/**
 * Angular terms of a sweep chunk. This default gives CBCNoAngularTerms. A sweep chunk with angular
 * terms supplies an overload for its type that returns a reference to its terms.
 *
 * The kernels get the terms with this function and not as an argument. Thus the Cartesian kernels
 * have the same arguments as kernels without angular terms.
 */
template <class SweepChunkT>
CBCNoAngularTerms
GetCBCAngularTerms(SweepChunkT& /*sweep_chunk*/)
{
  return {};
}

/**
 * Set the outflow pointers and prepare nonlocal angular flux storage for one cell.
 * Only use outflow pointers for outgoing faces. FLUDS supplies storage for delayed nonlocal faces.
 * The workspace provides send buffers for ordinary nonlocal faces.
 *
 * \param workspace Storage and face pointers for this sweep chunk.
 * \param fluds FLUDS for this angle set.
 * \param cell Cell that produces the face values.
 * \param faces Face data in cell-face order.
 * \param group_angle_stride Number of angular flux values per face node.
 * \param face_orientations Orientations for this angle set, in the same order as faces.
 * \param outflow_bank Outflow bank of the problem. It tells which faces can have outflow storage.
 * \param cell_outflow_view Writable view of this cell's outflow values. Only faces that can have
 * storage read it.
 * \param first_group First energy group in the groupset.
 */
inline void
PrepareOutgoingFaces(CBCSweepWorkspace& workspace,
                     CBC_FLUDS& fluds,
                     const Cell& cell,
                     std::span<const AAHCellSweepData::Face> faces,
                     std::size_t group_angle_stride,
                     std::span<const FaceOrientation> face_orientations,
                     const OutflowBank& outflow_bank,
                     CellOutflowView& cell_outflow_view,
                     unsigned int first_group)
{
  const auto cell_local_id = cell.local_id;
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

    const auto& face = faces[f];
    workspace.outflow_by_face[f] = outflow_bank.StoresOutflow(face.has_neighbor)
                                     ? cell_outflow_view.GetFaceOutflow(f, first_group)
                                     : nullptr;
    if (not face.has_neighbor)
      continue;

    if (face.is_local)
    {
      if (common_data.IsDelayedLocalOutgoingFace(cell_local_id, f))
      {
        const auto& mapping = common_data.GetFaceNodalMapping(cell_local_id, f);
        const auto downwind = cell.faces[f].GetNeighborLocalID(fluds.GetSPDS().GetGrid().get());
        outgoing_psi_by_face[f] =
          fluds.DelayedLocalOutgoingPsi(downwind, mapping.associated_face_, 0, 0);
      }
      else
        outgoing_psi_by_face[f] = fluds.OutgoingPsi(cell_local_id, f, 0, 0);
      continue;
    }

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

/// First group at node zero of an incoming neighbor face, for one direction.
struct CBCIncomingFace
{
  const double* values = nullptr;
  // Ordinary and delayed local banks use upwind node order. Delayed remote banks use
  // downwind node order because the sender permutes the face before posting it.
  const short* node_mapping = nullptr;

  const double* Node(std::size_t node, std::size_t stride) const
  {
    return values ? values + (node_mapping ? node_mapping[node] : node) * stride : nullptr;
  }
};

inline CBCIncomingFace
GetCBCIncomingFace(CBC_FLUDS& fluds,
                   std::uint32_t cell,
                   unsigned int f,
                   const AAHCellSweepData::Face& face,
                   std::size_t direction)
{
  if (not face.has_neighbor)
    return {};
  const auto& common = fluds.GetCommonData();
  if (not face.is_local and common.IsDelayedNonlocalIncomingFace(cell, f))
    return {
      fluds.DelayedNLUpwindPsi(common.GetDelayedNonlocalFaceByLocalFace(cell, f), 0, direction),
      nullptr};

  const auto* mapping = common.GetFaceNodalMapping(cell, f).face_node_mapping_.data();
  if (not face.is_local)
    return {fluds.NLUpwindPsi(common.IncomingFaceSlot(cell, f), 0, direction), mapping};
  if (common.IsDelayedLocalIncomingFace(cell, f))
    return {fluds.DelayedUpwindPsi(cell, f, 0, direction), mapping};
  return {fluds.UpwindPsi(cell, f, 0, direction), mapping};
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
 * The angular terms come from GetCBCAngularTerms(sweep_chunk).
 */
template <bool time_dependent, class SweepChunkT>
void
CBC_Sweep_Generic(SweepChunkT& sweep_chunk, AngleSet& angle_set)
{
  auto&& angular_terms = GetCBCAngularTerms(sweep_chunk);
  // The Cartesian sweep has no angular terms. It skips the hooks at compile time, so its code is
  // the same as code without them.
  constexpr bool has_angular_terms =
    not std::is_same_v<std::remove_cvref_t<decltype(angular_terms)>, CBCNoAngularTerms>;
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
  // M q of this sweep, if the chunk uses it. See SweepChunk::EnableMassWeightedSource().
  const auto mass_source = sweep_chunk.GetMassWeightedSource();
  const bool mass_weighted = mass_source.source != nullptr;
  auto& cell_outflow_view = sweep_chunk.cell_outflow_views_[cell_local_id];
  const std::size_t cell_num_nodes = cell_data.num_nodes;
  auto& fluds = *sweep_chunk.fluds_;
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

  // The sweep data stores the cell faces in the same order as the SPDS orientations.
  const auto face_orientations = angle_set.GetSPDS().GetCellFaceOrientations().GetAll().subspan(
    cell_data.face_offset, cell_num_faces);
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
                       cell,
                       faces,
                       group_angle_stride,
                       face_orientations,
                       sweep_chunk.outflow_bank_,
                       cell_outflow_view,
                       gs_gi);
  if constexpr (has_angular_terms)
    angular_terms.BeginCell(cell_local_id, cell_data);

  for (std::size_t as_ss_idx = 0; as_ss_idx < num_angles_in_as; ++as_ss_idx)
  {
    const auto direction_num = as_angle_indices[as_ss_idx];
    const auto& omega = groupset.quadrature->GetOmega(direction_num);
    const auto wt = groupset.quadrature->GetWeight(direction_num);
    const bool solve_direction =
      has_angular_terms ? angular_terms.BeginDirection(direction_num, omega, wt) : true;

    for (std::size_t gsg = 0; gsg < gs_size; ++gsg)
      for (std::size_t i = 0; i < cell_num_nodes; ++i)
        b[gsg](i) = 0.0;

    for (std::size_t i = 0; i < cell_num_nodes; ++i)
      for (std::size_t j = 0; j < cell_num_nodes; ++j)
        Amat(i, j) = omega.Dot(G[i * cell_num_nodes + j]);
    if constexpr (has_angular_terms)
      angular_terms.AddAngularTerms(Amat, b, cell_num_nodes, gs_size);

    for (std::size_t f = 0; f < cell_num_faces; ++f)
      face_mu_values[f] = omega.Dot(faces[f].normal);

    for (std::size_t f = 0; f < cell_num_faces; ++f)
    {
      if (face_orientations[f] != FaceOrientation::INCOMING)
        continue;

      const auto& face = faces[f];
      const bool is_boundary_face = not face.has_neighbor;
      const auto incoming = GetCBCIncomingFace(fluds, cell_local_id, f, face, as_ss_idx);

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

          const double* psi = incoming.Node(fj, group_angle_stride);
          if (is_boundary_face and
              (not has_angular_terms or angular_terms.HasBoundaryInflow(cell_local_id, f)))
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
    if (not solve_direction)
      angular_terms.SetUnsolvedFlux(b, cell_num_nodes, gs_size);
    else
      ComputeAngularSource(mass_weighted ? mass_source : moments,
                           cell_data.first_node,
                           cell_num_nodes,
                           sweep_chunk.num_moments_,
                           gs_size,
                           m2d_row,
                           nodal_angular_source.data());

    // With the mass-weighted source, the angular source already has the factor M. Then only the
    // time history term of a transient needs the product with M here.
    bool add_history = false;
    if constexpr (time_dependent)
      add_history = sweep_chunk.include_rhs_time_term_ and psi_old != nullptr;
    const bool apply_mass = (not mass_weighted) or add_history;

    for (unsigned int gsg = 0; gsg < gs_size and solve_direction; ++gsg)
    {
      double sigma_tg = sigma_t[gs_gi + gsg];
      if constexpr (time_dependent)
        sigma_tg += tau_gsg[gsg];

      for (std::size_t i = 0; i < cell_num_nodes and apply_mass; ++i)
      {
        double temp_src = mass_weighted ? 0.0 : nodal_angular_source[i * gs_size + gsg];

        if constexpr (time_dependent)
        {
          const std::size_t imap = i * sweep_chunk.groupset_angle_group_stride_ +
                                   direction_num * sweep_chunk.groupset_group_stride_;
          if (add_history)
            temp_src += tau_gsg[gsg] * psi_old[imap + gsg];
        }

        source[i] = temp_src;
      }

      for (std::size_t i = 0; i < cell_num_nodes; ++i)
      {
        double temp = mass_weighted ? nodal_angular_source[i * gs_size + gsg] : 0.0;
        for (std::size_t j = 0; j < cell_num_nodes; ++j)
        {
          const double Mij = M[i * cell_num_nodes + j];
          Atemp(i, j) = Amat(i, j) + Mij * sigma_tg;
          if (apply_mass)
            temp += Mij * source[j];
        }
        b[gsg](i) += temp;
      }

      GaussElimination(Atemp, b[gsg], static_cast<int>(cell_num_nodes));
    }

    for (unsigned int m = 0;
         m < sweep_chunk.num_moments_ and (not has_angular_terms or angular_terms.AddsMoments(wt));
         ++m)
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
      const bool is_boundary_face = not face.has_neighbor;
      const bool is_reflecting_boundary_face =
        (is_boundary_face and angle_set.GetBoundaries()[face.neighbor_id]->IsReflecting());
      const auto* IntF_shapeI = sweep_data.GetFaceShapeIntegrals(face);
      auto* face_outflow = sweep_chunk.workspace_.outflow_by_face[f];

      const std::size_t num_face_nodes = face.num_nodes;
      const auto* face_nodes = sweep_data.GetFaceNodes(face);
      auto* outgoing = sweep_chunk.workspace_.outgoing_psi_by_face[f];

      for (std::size_t fi = 0; fi < num_face_nodes; ++fi)
      {
        const int i = face_nodes[fi];

        if (face_outflow != nullptr)
          for (std::size_t gsg = 0; gsg < gs_size; ++gsg)
            face_outflow[gsg] += wt * face_mu_values[f] * b[gsg](i) * IntF_shapeI[fi];

        double* psi = nullptr;
        if (outgoing)
          psi = outgoing + fi * group_angle_stride + as_ss_idx * gs_size;
        else if (is_reflecting_boundary_face)
          psi = angle_set.PsiReflected(face.neighbor_id, direction_num, cell_local_id, f, fi);

        if (psi != nullptr)
          for (std::size_t gsg = 0; gsg < gs_size; ++gsg)
            psi[gsg] = b[gsg](i);
      }
    }

    if constexpr (has_angular_terms)

      angular_terms.EndDirection(b, cell_num_nodes, gs_size);
  }

  QueueNonlocalOutgoingPsi(sweep_chunk.workspace_, *sweep_chunk.async_comm_);
}

/**
 * Sweep one host CBC cell using a fixed-node-count dense-kernel path.
 * \tparam NumNodes Number of cell nodes.
 * \tparam time_dependent Whether transient time terms are assembled.
 * The angular terms come from GetCBCAngularTerms(sweep_chunk).
 */
template <unsigned int NumNodes, bool time_dependent, class SweepChunkT>
void
CBC_Sweep_FixedN(SweepChunkT& sweep_chunk, AngleSet& angle_set)
{
  static_assert(NumNodes >= 2 and NumNodes <= 8);
  auto&& angular_terms = GetCBCAngularTerms(sweep_chunk);
  // The Cartesian sweep has no angular terms. It skips the hooks at compile time, so its code is
  // the same as code without them.
  constexpr bool has_angular_terms =
    not std::is_same_v<std::remove_cvref_t<decltype(angular_terms)>, CBCNoAngularTerms>;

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
  // M q of this sweep, if the chunk uses it. See SweepChunk::EnableMassWeightedSource().
  const auto mass_source = sweep_chunk.GetMassWeightedSource();
  const bool mass_weighted = mass_source.source != nullptr;
  auto& cell_outflow_view = sweep_chunk.cell_outflow_views_[cell_local_id];
  auto& fluds = *sweep_chunk.fluds_;
  const auto* G = sweep_data.GetGradientMatrix(cell_data);
  const auto* M = sweep_data.GetMassMatrix(cell_data);
  const auto& m2d_op = groupset.quadrature->GetMomentToDiscreteOperator();
  const auto& d2m_op = groupset.quadrature->GetDiscreteToMomentOperator();

  // The sweep data stores the cell faces in the same order as the SPDS orientations.
  const auto face_orientations = angle_set.GetSPDS().GetCellFaceOrientations().GetAll().subspan(
    cell_data.face_offset, cell_num_faces);
  const auto& sigma_t = sweep_chunk.xs_.at(cell.block_id)->GetSigmaTotal();

  constexpr std::size_t matrix_size =
    static_cast<std::size_t>(NumNodes) * static_cast<std::size_t>(NumNodes);
  constexpr auto Idx = [](std::size_t i, std::size_t j) -> std::size_t { return i * NumNodes + j; };

  auto& moment_dof_map = sweep_chunk.workspace_.moment_dof_map;
  moment_dof_map.resize(static_cast<std::size_t>(sweep_chunk.num_moments_) * NumNodes);
  for (unsigned int m = 0; m < sweep_chunk.num_moments_; ++m)
  {
    PRAGMA_UNROLL
    for (std::size_t i = 0; i < NumNodes; ++i)
      moment_dof_map[static_cast<std::size_t>(m) * NumNodes + i] =
        moments.Index(cell_data.first_node + i, m);
  }

  std::array<double, matrix_size> Amat{};
  auto& b = sweep_chunk.workspace_.rhs_values;
  b.resize(static_cast<std::size_t>(gs_size) * NumNodes);
  auto& sigma_tau = sweep_chunk.workspace_.transient_sigma_total;
  auto& face_mu_values = sweep_chunk.workspace_.face_mu_values;
  face_mu_values.resize(cell_num_faces);

  auto& tau_gsg = sweep_chunk.workspace_.transient_coefficients;
  if constexpr (time_dependent)
  {
    const auto& inv_velg = sweep_chunk.xs_.at(cell.block_id)->GetInverseVelocity();
    const double theta = sweep_chunk.problem_.GetTheta();
    const double inv_theta = 1.0 / theta;
    const double dt = sweep_chunk.problem_.GetTimeStep();
    const double inv_dt = 1.0 / dt;

    tau_gsg.resize(gs_size);
    sigma_tau.resize(gs_size);
    for (std::size_t gsg = 0; gsg < gs_size; ++gsg)
    {
      tau_gsg[gsg] = inv_velg[gs_gi + gsg] * inv_theta * inv_dt;
      sigma_tau[gsg] = sigma_t[gs_gi + gsg] + tau_gsg[gsg];
    }
  }

  const double* psi_old = nullptr;
  if constexpr (time_dependent)
    psi_old =
      &sweep_chunk
         .psi_old_[sweep_chunk.discretization_.MapDOFLocal(cell, 0, groupset.psi_uk_man_, 0, 0)];

  const auto& as_angle_indices = angle_set.GetAngleIndices();
  PrepareOutgoingFaces(sweep_chunk.workspace_,
                       fluds,
                       cell,
                       faces,
                       group_angle_stride,
                       face_orientations,
                       sweep_chunk.outflow_bank_,
                       cell_outflow_view,
                       gs_gi);
  if constexpr (has_angular_terms)
    angular_terms.BeginCell(cell_local_id, cell_data);

  for (std::size_t as_ss_idx = 0; as_ss_idx < num_angles_in_as; ++as_ss_idx)
  {
    const auto direction_num = as_angle_indices[as_ss_idx];
    const auto& omega = groupset.quadrature->GetOmega(direction_num);
    const auto wt = groupset.quadrature->GetWeight(direction_num);
    const bool solve_direction =
      has_angular_terms ? angular_terms.BeginDirection(direction_num, omega, wt) : true;

    std::fill(b.begin(), b.end(), 0.0);

    PRAGMA_UNROLL
    for (std::size_t i = 0; i < NumNodes; ++i)
    {
      PRAGMA_UNROLL
      for (std::size_t j = 0; j < NumNodes; ++j)
        Amat[Idx(i, j)] = omega.Dot(G[Idx(i, j)]);
    }
    if constexpr (has_angular_terms)
      angular_terms.AddAngularTerms(Amat.data(), b.data(), NumNodes, gs_size);

    for (std::size_t f = 0; f < cell_num_faces; ++f)
      face_mu_values[f] = omega.Dot(faces[f].normal);

    for (std::size_t f = 0; f < cell_num_faces; ++f)
    {
      if (face_orientations[f] != FaceOrientation::INCOMING)
        continue;

      const auto& face = faces[f];
      const bool is_boundary_face = not face.has_neighbor;
      const auto incoming = GetCBCIncomingFace(fluds, cell_local_id, f, face, as_ss_idx);

      const auto* face_mass = sweep_data.GetFaceMassMatrix(face);
      const std::size_t num_face_nodes = face.num_nodes;
      const auto* face_nodes = sweep_data.GetFaceNodes(face);
      const double mu_f = -face_mu_values[f];

      for (std::size_t fj = 0; fj < num_face_nodes; ++fj)
      {
        const int j = face_nodes[fj];

        const double* psi = incoming.Node(fj, group_angle_stride);
        if (is_boundary_face and
            (not has_angular_terms or angular_terms.HasBoundaryInflow(cell_local_id, f)))
          psi = angle_set.PsiBoundary(face.neighbor_id,
                                      direction_num,
                                      cell_local_id,
                                      f,
                                      fj,
                                      0,
                                      sweep_chunk.IsSurfaceSourceActive());

        for (std::size_t fi = 0; fi < num_face_nodes; ++fi)
        {
          const int i = face_nodes[fi];
          const double mu_Nij = mu_f * face_mass[fi * num_face_nodes + fj];
          Amat[Idx(i, j)] += mu_Nij;

          if (not psi)
            continue;

          detail::AddScaledGroups(gs_size, mu_Nij, psi, &b[i * gs_size]);
        }
      }
    }

    const auto dir_moment_offset =
      static_cast<std::size_t>(direction_num) * static_cast<std::size_t>(sweep_chunk.num_moments_);
    const double* __restrict m2d_row = m2d_op.data() + dir_moment_offset;
    const double* __restrict d2m_row = d2m_op.data() + dir_moment_offset;

    auto& nodal_angular_source = sweep_chunk.workspace_.nodal_angular_source;
    nodal_angular_source.resize(static_cast<std::size_t>(NumNodes) * gs_size);
    if (not solve_direction)
      angular_terms.SetUnsolvedFlux(b.data(), NumNodes, gs_size);
    else
      ComputeAngularSource(mass_weighted ? mass_source : moments,
                           cell_data.first_node,
                           NumNodes,
                           sweep_chunk.num_moments_,
                           gs_size,
                           m2d_row,
                           nodal_angular_source.data());

    for (unsigned int g0 = 0; g0 < gs_size and solve_direction; g0 += sweep_chunk.group_block_size_)
    {
      const auto g1 = std::min(g0 + sweep_chunk.group_block_size_, gs_size);
      const auto block_len = g1 - g0;
      // A transient adds tau to sigma_t.
      // The solve reads the cross sections of the block with SIMD loads. Thus point it to the
      // stored values. A copy made just before the solve uses narrow stores, and a wide load cannot
      // get its data from narrow stores.
      const double* sigma_block = &sigma_t[gs_gi + g0];
      if constexpr (time_dependent)
        sigma_block = &sigma_tau[g0];

      for (unsigned int gsg = g0; gsg < g1 and not mass_weighted; ++gsg)
      {
        auto* __restrict bg = &b[gsg];
        std::array<double, NumNodes> nodal_source{};
        PRAGMA_UNROLL
        for (std::size_t i = 0; i < NumNodes; ++i)
          nodal_source[i] = nodal_angular_source[i * gs_size + gsg];

        if constexpr (time_dependent)
        {
          if (sweep_chunk.include_rhs_time_term_ and psi_old)
          {
            const double tau = tau_gsg[gsg];
            for (std::size_t j = 0; j < NumNodes; ++j)
            {
              const std::size_t imap = j * sweep_chunk.groupset_angle_group_stride_ +
                                       direction_num * sweep_chunk.groupset_group_stride_;
              nodal_source[j] += tau * psi_old[imap + gsg];
            }
          }
        }

        PRAGMA_UNROLL
        for (std::size_t i = 0; i < NumNodes; ++i)
        {
          double value = 0.0;
          const auto* row = &M[Idx(i, 0)];
          PRAGMA_UNROLL
          for (std::size_t j = 0; j < NumNodes; ++j)
            value += row[j] * nodal_source[j];
          bg[i * gs_size] += value;
        }
      }

      if (mass_weighted)
      {
        // The angular source already has the factor M. Only the time history term of a
        // transient needs the product with M. Compute it for Simd::size groups at a time.
        if constexpr (time_dependent)
          if (sweep_chunk.include_rhs_time_term_ and psi_old)
          {
            const auto AddHistory = [&]<std::size_t Width>(std::size_t first_group)
                                      __attribute__((always_inline))
            {
              std::array<std::array<double, Width>, NumNodes> history{};
              PRAGMA_UNROLL
              for (std::size_t j = 0; j < NumNodes; ++j)
              {
                const double* psi_old_j = psi_old + j * sweep_chunk.groupset_angle_group_stride_ +
                                          direction_num * sweep_chunk.groupset_group_stride_;
                for (std::size_t lane = 0; lane < Width; ++lane)
                  history[j][lane] = tau_gsg[first_group + lane] * psi_old_j[first_group + lane];
              }

              PRAGMA_UNROLL
              for (std::size_t i = 0; i < NumNodes; ++i)
              {
                std::array<double, Width> value{};
                const auto* row = &M[Idx(i, 0)];
                PRAGMA_UNROLL
                for (std::size_t j = 0; j < NumNodes; ++j)
                  for (std::size_t lane = 0; lane < Width; ++lane)
                    value[lane] += row[j] * history[j][lane];
                for (std::size_t lane = 0; lane < Width; ++lane)
                  b[i * gs_size + first_group + lane] += value[lane];
              }
            };

            std::size_t first = g0;
            for (; first + Simd::size <= g1; first += Simd::size)
              AddHistory.template operator()<Simd::size>(first);
            for (; first < g1; ++first)
              AddHistory.template operator()<1>(first);
          }

        // With a = 1 the helper adds the values. It uses full-width stores, thus the solve below
        // can load each block from the store queue.
        PRAGMA_UNROLL
        for (std::size_t i = 0; i < NumNodes; ++i)
          detail::AddScaledGroups(
            block_len, 1.0, &nodal_angular_source[i * gs_size + g0], &b[i * gs_size + g0]);
      }

      std::size_t k = 0;

      for (; k + Simd::size <= block_len; k += Simd::size)
        detail::CBCSimdBatchSolve<NumNodes>(Amat.data(), M, &sigma_block[k], &b[g0 + k], gs_size);

      for (; k < block_len; ++k)
      {
        const std::size_t gsg = g0 + k;
        const double sigma_tg = sigma_block[k];

        std::array<double, matrix_size> A{};
        PRAGMA_UNROLL
        for (std::size_t i = 0; i < NumNodes; ++i)
        {
          PRAGMA_UNROLL
          for (std::size_t j = 0; j < NumNodes; ++j)
            A[Idx(i, j)] = Amat[Idx(i, j)] + sigma_tg * M[Idx(i, j)];
        }

        auto* __restrict bg = &b[gsg];

        for (std::size_t pivot = 0; pivot < NumNodes; ++pivot)
        {
          const double inv = 1.0 / A[Idx(pivot, pivot)];
          for (std::size_t row = pivot + 1; row < NumNodes; ++row)
          {
            const double factor = A[Idx(row, pivot)] * inv;
            bg[row * gs_size] -= factor * bg[pivot * gs_size];
            PRAGMA_UNROLL
            for (std::size_t col = pivot + 1; col < NumNodes; ++col)
              A[Idx(row, col)] -= factor * A[Idx(pivot, col)];
          }
        }

        for (std::size_t pivot = NumNodes; pivot-- > 0;)
        {
          PRAGMA_UNROLL
          for (std::size_t col = pivot + 1; col < NumNodes; ++col)
            bg[pivot * gs_size] -= A[Idx(pivot, col)] * bg[col * gs_size];
          bg[pivot * gs_size] /= A[Idx(pivot, pivot)];
        }
      }
    }

    if (not has_angular_terms or angular_terms.AddsMoments(wt))
      detail::AccumulateNodeMajorMoments<NumNodes>(gs_size,
                                                   0,
                                                   gs_size,
                                                   sweep_chunk.num_moments_,
                                                   moment_dof_map.data(),
                                                   d2m_row,
                                                   b.data(),
                                                   moments.phi);

    if (sweep_chunk.SaveAngularFluxEnabled())
    {
      auto* psi_new = &sweep_chunk.destination_psi_[sweep_chunk.discretization_.MapDOFLocal(
        cell, 0, groupset.psi_uk_man_, 0, 0)];

      double theta = 1.0;
      double inv_theta = 1.0;
      if constexpr (time_dependent)
      {
        theta = sweep_chunk.problem_.GetTheta();
        inv_theta = 1.0 / theta;
      }

      PRAGMA_UNROLL
      for (std::size_t i = 0; i < NumNodes; ++i)
      {
        const std::size_t imap = i * sweep_chunk.groupset_angle_group_stride_ +
                                 direction_num * sweep_chunk.groupset_group_stride_;

        for (std::size_t gsg = 0; gsg < gs_size; ++gsg)
        {
          const double psi_sol = b[i * gs_size + gsg];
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
      const bool is_boundary_face = not face.has_neighbor;
      const bool is_reflecting_boundary_face =
        (is_boundary_face and angle_set.GetBoundaries()[face.neighbor_id]->IsReflecting());
      const auto* IntF_shapeI = sweep_data.GetFaceShapeIntegrals(face);
      auto* face_outflow = sweep_chunk.workspace_.outflow_by_face[f];

      const std::size_t num_face_nodes = face.num_nodes;
      const auto* face_nodes = sweep_data.GetFaceNodes(face);
      auto* outgoing = sweep_chunk.workspace_.outgoing_psi_by_face[f];

      for (std::size_t fi = 0; fi < num_face_nodes; ++fi)
      {
        const int i = face_nodes[fi];

        if (face_outflow != nullptr)
        {
          const double flux_i = (wt * face_mu_values[f]) * IntF_shapeI[fi];
          for (std::size_t gsg = 0; gsg < gs_size; ++gsg)
            face_outflow[gsg] += flux_i * b[i * gs_size + gsg];
        }

        double* psi = nullptr;
        if (outgoing)
          psi = outgoing + fi * group_angle_stride + as_ss_idx * gs_size;
        else if (is_reflecting_boundary_face)
          psi = angle_set.PsiReflected(face.neighbor_id, direction_num, cell_local_id, f, fi);

        if (psi != nullptr)
          detail::CopyGroups(gs_size, &b[i * gs_size], psi);
      }
    }

    if constexpr (has_angular_terms)

      angular_terms.EndDirection(b.data(), NumNodes, gs_size);
  }

  QueueNonlocalOutgoingPsi(sweep_chunk.workspace_, *sweep_chunk.async_comm_);
}

/**
 * Select the fixed-node kernel for a host CBC cell.
 *
 * Uniform meshes select once at setup. Mixed meshes select for each cell. Both use the
 * scalar kernel for node counts without a fixed-node kernel.
 */
template <class Kernel, class FixedKernel>
Kernel
SelectCBCSweepKernel(unsigned int num_nodes, Kernel scalar, FixedKernel fixed)
{
  constexpr unsigned int first_fixed_nodes = 2;
  static constexpr std::array kernels = {
    fixed.template operator()<2>(),
    fixed.template operator()<3>(),
    fixed.template operator()<4>(),
    fixed.template operator()<5>(),
    fixed.template operator()<6>(),
    fixed.template operator()<7>(),
    fixed.template operator()<8>()
  };
  return num_nodes >= first_fixed_nodes and num_nodes - first_fixed_nodes < kernels.size()
           ? kernels[num_nodes - first_fixed_nodes]
           : scalar;
}

} // namespace opensn
