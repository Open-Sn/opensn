// SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#pragma once

#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/discrete_ordinates_problem.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/psi_storage/cpu_psi_local_storage.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep_chunks/csda_sweep_helper.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep_chunks/sweep_chunk.h"
#include "framework/data_types/dense_matrix.h"
#include "framework/data_types/vector.h"
#include "framework/mesh/mesh/mesh.h"
#include <algorithm>
#include <cstddef>
#include <vector>

namespace opensn
{

/**
 * Host CSDA sweep chunk.
 *
 * This class solves the angular flux and the energy slope of one cell. A derived class visits the
 * cells in its sweep order and tells SweepCell() where the values on interior faces are stored.
 */
class CSDASweepChunk : public SweepChunk
{
public:
  CSDASweepChunk(DiscreteOrdinatesProblem& problem, LBSGroupset& groupset);

  void ZeroDestinationPhi() override;
  void SetDestinationsFromAngularFlux(const AngleAggregation& angle_agg) override;

protected:
  /**
   * Solve one cell for all directions of the angle set.
   *
   * `face_values` locates the values on the faces of this cell that have a neighbor. Its functions
   * take the face index and the index of the direction in the angle set. Each returns a pointer to
   * the first group of the groupset.
   * - IncomingPsi(f, fj, n) and IncomingSlope(f, n) return the upwind values. The slope is constant
   *   on a cell, so it has no face node. A null pointer means zero.
   * - OutgoingPsi(f, fi, n) and OutgoingSlope(f, fi, n) return the storage for the values of this
   *   cell.
   *
   * The kernel reads all incoming values of a direction before it writes the outgoing values.
   *
   * \param angle_set Angle set of the sweep.
   * \param cell Local cell with known upwind values.
   * \param face_values Storage of the face values.
   */
  template <class FaceValues>
  void SweepCell(AngleSet& angle_set, const Cell& cell, FaceValues& face_values);

  DiscreteOrdinatesProblem& problem_;

private:
  std::vector<double>& destination_phi_e_;
  /// Energy-slope angular flux by (local cell, direction, groupset group), stored only for
  /// SetDestinationsFromAngularFlux.
  std::vector<double> psi_e_;
  EnergyGroupStructure energy_;
  std::vector<bool> charged_groups_;

  /// Streaming matrix of the current direction.
  DenseMatrix<double> Amat_;
  /// Matrix of the current direction and group, without the energy slope.
  DenseMatrix<double> Atemp_;
  /// Matrix of the current direction and group, with the energy slope as the last unknown.
  DenseMatrix<double> Aext_;
  /// Right-hand side, then angular flux, by groupset group.
  std::vector<Vector<double>> b_;
  Vector<double> b_ext_;
  std::vector<double> nodal_source_;
  std::vector<double> face_mu_values_;
  /// Energy slope by groupset group.
  std::vector<double> psiE_gsg_;
  /// First group of the upwind angular flux at each node of the current face, or null for zero.
  std::vector<const double*> upwind_psi_;
  /// First group of the upwind energy slope on each face, or null for a zero slope.
  std::vector<const double*> upwind_slopes_;
};

template <class FaceValues>
void
CSDASweepChunk::SweepCell(AngleSet& angle_set, const Cell& cell, FaceValues& face_values)
{
  const auto gs_size = groupset_.GetNumGroups();
  const auto gs_gi = groupset_.first_group;
  const auto& m2d_op = groupset_.quadrature->GetMomentToDiscreteOperator();
  const auto& d2m_op = groupset_.quadrature->GetDiscreteToMomentOperator();

  const auto cell_local_id = cell.local_id;
  const auto& cell_transport_view = cell_transport_views_[cell_local_id];
  auto& cell_outflow_view = cell_outflow_views_[cell_local_id];
  const auto& cell_mapping = discretization_.GetCellMapping(cell);
  const size_t cell_num_faces = cell.faces.size();
  const size_t cell_num_nodes = cell_mapping.GetNumNodes();

  const auto& face_orientations = angle_set.GetSPDS().GetCellFaceOrientations()[cell_local_id];
  face_mu_values_.resize(cell_num_faces);

  const auto& xs = xs_.at(cell.block_id);
  const auto& sigma_t = xs->GetSigmaTotal();
  const auto csda_data = MakeCSDAMaterialData(*xs, energy_);

  const auto& unit_mats = unit_cell_matrices_[cell_local_id];
  const auto& G = unit_mats.intV_shapeI_gradshapeJ;
  const auto& M = unit_mats.intV_shapeI_shapeJ;
  const auto& v = unit_mats.intV_shapeI;
  const auto& M_surf = unit_mats.intS_shapeI_shapeJ;
  const auto& int_f_shape_i = unit_mats.intS_shapeI;

  double cell_volume = 0.0;
  for (size_t i = 0; i < cell_num_nodes; ++i)
    cell_volume += v(i);

  const std::vector<std::uint32_t>& as_angle_indices = angle_set.GetAngleIndices();
  for (size_t as_ss_idx = 0; as_ss_idx < as_angle_indices.size(); ++as_ss_idx)
  {
    const auto direction_num = as_angle_indices[as_ss_idx];
    const auto omega = groupset_.quadrature->GetOmega(direction_num);
    const auto wt = groupset_.quadrature->GetWeight(direction_num);

    std::fill(psiE_gsg_.begin(), psiE_gsg_.end(), 0.0);

    for (size_t gsg = 0; gsg < gs_size; ++gsg)
      for (size_t i = 0; i < cell_num_nodes; ++i)
        b_[gsg](i) = 0.0;

    for (size_t i = 0; i < cell_num_nodes; ++i)
      for (size_t j = 0; j < cell_num_nodes; ++j)
        Amat_(i, j) = omega.Dot(G(i, j));

    for (size_t f = 0; f < cell_num_faces; ++f)
      face_mu_values_[f] = omega.Dot(cell.faces[f].normal);

    // Incoming faces
    upwind_slopes_.assign(cell_num_faces, nullptr);
    for (size_t f = 0; f < cell_num_faces; ++f)
    {
      if (face_orientations[f] != FaceOrientation::INCOMING)
        continue;

      const auto& face = cell.faces[f];
      const size_t num_face_nodes = cell_mapping.GetNumFaceNodes(f);
      upwind_psi_.resize(num_face_nodes);
      for (size_t fj = 0; fj < num_face_nodes; ++fj)
        upwind_psi_[fj] =
          face.has_neighbor
            ? face_values.IncomingPsi(f, fj, as_ss_idx)
            : angle_set.PsiBoundary(
                face.neighbor_id, direction_num, cell_local_id, f, fj, 0, surface_source_active_);

      for (size_t fi = 0; fi < num_face_nodes; ++fi)
      {
        const int i = cell_mapping.MapFaceNode(f, fi);
        for (size_t fj = 0; fj < num_face_nodes; ++fj)
        {
          const int j = cell_mapping.MapFaceNode(f, fj);
          const double mu_Nij = -face_mu_values_[f] * M_surf[f](i, j);
          Amat_(i, j) += mu_Nij;

          const double* psi = upwind_psi_[fj];
          if (not psi)
            continue;

          for (size_t gsg = 0; gsg < gs_size; ++gsg)
            b_[gsg](i) += psi[gsg] * mu_Nij;
        }
      }

      if (face.has_neighbor)
        upwind_slopes_[f] = face_values.IncomingSlope(f, as_ss_idx);
      else if (angle_set.GetBoundaries().at(face.neighbor_id)->IsReflecting())
        upwind_slopes_[f] =
          angle_set.PsiBoundaryE(face.neighbor_id, direction_num, cell_local_id, f, 0, 0);
    }

    const double* m2d_row = m2d_op.data() + direction_num * static_cast<size_t>(num_moments_);
    const double* d2m_row = d2m_op.data() + direction_num * static_cast<size_t>(num_moments_);

    ComputeAngularSource(cell_transport_view,
                         cell_num_nodes,
                         num_moments_,
                         gs_gi,
                         gs_size,
                         m2d_row,
                         source_moments_,
                         nodal_source_.data());

    for (size_t gsg = 0; gsg < gs_size; ++gsg)
    {
      const double sigma_tg = sigma_t[gs_gi + gsg];

      if (charged_groups_[gs_gi + gsg])
      {
        const CSDALocalSolveContext csda_ctx{gsg,
                                             gs_gi,
                                             sigma_tg,
                                             cell_volume,
                                             &Amat_,
                                             &M,
                                             &v,
                                             &cell_mapping,
                                             &face_orientations,
                                             &face_mu_values_,
                                             &int_f_shape_i,
                                             &upwind_slopes_,
                                             &csda_data,
                                             &Aext_,
                                             &b_ext_,
                                             &psiE_gsg_};
        SolveCSDALocalSystem(
          csda_ctx,
          [this, gs_size, gsg](size_t j) { return nodal_source_[j * gs_size + gsg]; },
          [this](size_t gg, size_t j) { return b_[gg](j); },
          [this](size_t gg, size_t i, double value) { b_[gg](i) = value; });
      }
      else
      {
        for (size_t i = 0; i < cell_num_nodes; ++i)
        {
          double temp = 0.0;
          for (size_t j = 0; j < cell_num_nodes; ++j)
          {
            const double Mij = M(i, j);
            Atemp_(i, j) = Amat_(i, j) + Mij * sigma_tg;
            temp += Mij * nodal_source_[j * gs_size + gsg];
          }
          b_[gsg](i) += temp;
        }

        GaussElimination(Atemp_, b_[gsg], cell_num_nodes);
      }
    }

    for (unsigned int m = 0; m < num_moments_; ++m)
    {
      const auto wn_d2m = d2m_row[m];
      for (size_t i = 0; i < cell_num_nodes; ++i)
      {
        const size_t ir = cell_transport_view.MapBlockDOF(i, m, gs_gi);
        for (size_t gsg = 0; gsg < gs_size; ++gsg)
          destination_phi_[ir + gsg] += wn_d2m * b_[gsg](i);
      }
    }

    const double wn_d2m = d2m_row[0];
    const size_t cell_g_map = cell_local_id * static_cast<size_t>(problem_.GetNumGroups()) + gs_gi;
    for (size_t gsg = 0; gsg < gs_size; ++gsg)
      destination_phi_e_[cell_g_map + gsg] += wn_d2m * psiE_gsg_[gsg];
    if (not psi_e_.empty())
      std::copy(
        psiE_gsg_.begin(),
        psiE_gsg_.end(),
        psi_e_.begin() +
          static_cast<std::ptrdiff_t>(
            (cell_local_id * groupset_.quadrature->GetNumAngles() + direction_num) * gs_size));

    if (SaveAngularFluxEnabled())
    {
      // Group-major: group g at node i is g * N + i.
      double* psi_new = AsCpuPsiLocalStorage(destination_psi_)
                          .GetCellAngleData(cell_local_id, direction_num, groupset_.id);
      for (size_t gsg = 0; gsg < gs_size; ++gsg)
        for (size_t i = 0; i < cell_num_nodes; ++i)
          psi_new[gsg * cell_num_nodes + i] = b_[gsg](i);
    }

    // Outgoing faces
    for (size_t f = 0; f < cell_num_faces; ++f)
    {
      if (face_orientations[f] != FaceOrientation::OUTGOING)
        continue;

      const auto& face = cell.faces[f];
      const bool is_reflecting_boundary_face =
        not face.has_neighbor and angle_set.GetBoundaries()[face.neighbor_id]->IsReflecting();
      const auto& int_f_shape_i_face = int_f_shape_i[f];

      const size_t num_face_nodes = cell_mapping.GetNumFaceNodes(f);
      for (size_t fi = 0; fi < num_face_nodes; ++fi)
      {
        const int i = cell_mapping.MapFaceNode(f, fi);

        for (size_t gsg = 0; gsg < gs_size; ++gsg)
          cell_outflow_view.Add(
            f, gs_gi + gsg, wt * face_mu_values_[f] * b_[gsg](i) * int_f_shape_i_face(i));

        double* psi = nullptr;
        double* slope = nullptr;
        if (face.has_neighbor)
        {
          psi = face_values.OutgoingPsi(f, fi, as_ss_idx);
          slope = face_values.OutgoingSlope(f, fi, as_ss_idx);
        }
        else if (is_reflecting_boundary_face)
        {
          psi = angle_set.PsiReflected(face.neighbor_id, direction_num, cell_local_id, f, fi);
          slope = angle_set.PsiReflectedE(face.neighbor_id, direction_num, cell_local_id, f, fi);
        }
        else
          continue;

        for (size_t gsg = 0; gsg < gs_size; ++gsg)
          psi[gsg] = b_[gsg](i);
        std::copy(psiE_gsg_.begin(), psiE_gsg_.end(), slope);
      }
    }
  }
}

} // namespace opensn
