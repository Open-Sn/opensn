// SPDX-FileCopyrightText: 2024 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#include "modules/linear_boltzmann_solvers/discrete_ordinates_curvilinear_problem/discrete_ordinates_curvilinear_problem.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_curvilinear_problem/sweep_chunks/aah_sweep_chunk_rz.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_curvilinear_problem/sweep_chunks/curvilinear_sweep_chunk_utils.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep/fluds/aah_fluds.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep_chunks/avx_sweep_chunk_utils.h"
#include "modules/linear_boltzmann_solvers/lbs_problem/groupset/lbs_groupset.h"
#include "framework/math/spatial_discretization/spatial_discretization.h"
#include "framework/math/quadratures/angular/curvilinear_product_quadrature.h"
#include "framework/mesh/mesh/mesh.h"
#include "framework/runtime.h"
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <stdexcept>

namespace opensn
{
namespace
{

// The radial coordinate r is x in RZ geometry.
constexpr std::size_t radial_coordinate = 0;

const CurvilinearProductQuadrature&
RequireRZProductQuadrature(const LBSGroupset& groupset)
{
  const auto* quadrature = dynamic_cast<const GLCProductQuadrature2DRZ*>(groupset.quadrature.get());
  if (quadrature == nullptr)
    throw std::invalid_argument("AAHSweepChunkRZ::AAHSweepChunkRZ: the groupset quadrature must be "
                                "a GLCProductQuadrature2DRZ");
  return *quadrature;
}

} // namespace

AAHSweepChunkRZ::AAHSweepChunkRZ(DiscreteOrdinatesProblem& problem, LBSGroupset& groupset)
  : SweepChunk(problem.GetPhiNewLocal(),
               problem.GetPsiNewLocal()[groupset.id],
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
    outflow_bank_(problem.GetOutflowBank()),
    curvilinear_quadrature_(RequireRZProductQuadrature(groupset)),
    secondary_unit_cell_matrices_(dynamic_cast<const DiscreteOrdinatesCurvilinearProblem&>(problem)
                                    .GetSecondaryUnitCellMatrices()),
    unknown_manager_(),
    psi_sweep_(),
    direction_polar_level_(groupset.quadrature->GetNumAngles(), 0),
    group_block_size_(ComputeGroupBlockSize(groupset.GetNumGroups())),
    zero_radius_boundary_faces_(FindZeroRadiusBoundaryFaces(*grid_, radial_coordinate)),
    upwind_psi_(max_num_cell_dofs_, nullptr),
    sweep_impl_(&AAHSweepChunkRZ::Sweep_Generic)
{
  //  configure unknown manager for quantities that depend on polar level
  const auto& direction_map = curvilinear_quadrature_.GetDirectionMap();
  const std::size_t dir_map_size = direction_map.size();
  for (std::size_t m = 0; m < dir_map_size; ++m)
    unknown_manager_.AddUnknown(UnknownType::VECTOR_N, groupset_.GetNumGroups());

  //  allocate storage for sweeping dependency
  const auto n_dof = discretization_.GetNumLocalDOFs(unknown_manager_);
  psi_sweep_.assign(n_dof, 0.0);

  //  initialise mappings from direction linear index
  for (const auto& [polar_level, direction_indices] : direction_map)
    for (const auto direction_index : direction_indices)
      direction_polar_level_[direction_index] = polar_level;

  if (min_num_cell_dofs_ == max_num_cell_dofs_)
  {
    switch (min_num_cell_dofs_)
    {
      case 2:
        sweep_impl_ = &AAHSweepChunkRZ::Sweep_FixedN<2>;
        break;
      case 3:
        sweep_impl_ = &AAHSweepChunkRZ::Sweep_FixedN<3>;
        break;
      case 4:
        sweep_impl_ = &AAHSweepChunkRZ::Sweep_FixedN<4>;
        break;
      case 5:
        sweep_impl_ = &AAHSweepChunkRZ::Sweep_FixedN<5>;
        break;
      case 6:
        sweep_impl_ = &AAHSweepChunkRZ::Sweep_FixedN<6>;
        break;
      case 7:
        sweep_impl_ = &AAHSweepChunkRZ::Sweep_FixedN<7>;
        break;
      case 8:
        sweep_impl_ = &AAHSweepChunkRZ::Sweep_FixedN<8>;
        break;
      default:
        break;
    }
  }
  EnableMassWeightedSource(problem.GetMassWeightedSourceStorage(), opensn_num_threads);
}

void
AAHSweepChunkRZ::Sweep(AngleSet& angle_set)
{
  (this->*sweep_impl_)(angle_set);
}

void
AAHSweepChunkRZ::Sweep_Generic(AngleSet& angle_set)
{
  const auto gs_size = groupset_.GetNumGroups();
  const auto gs_gi = groupset_.first_group;

  int deploc_face_counter = -1;
  int preloc_face_counter = -1;

  auto& fluds = dynamic_cast<AAH_FLUDS&>(angle_set.GetFLUDS());
  const auto& m2d_op = groupset_.quadrature->GetMomentToDiscreteOperator();
  const auto& d2m_op = groupset_.quadrature->GetDiscreteToMomentOperator();

  DenseMatrix<double> Amat(max_num_cell_dofs_, max_num_cell_dofs_);
  DenseMatrix<double> Atemp(max_num_cell_dofs_, max_num_cell_dofs_);
  std::vector<Vector<double>> b(groupset_.GetNumGroups(), Vector<double>(max_num_cell_dofs_));
  std::vector<double> nodal_source(static_cast<size_t>(max_num_cell_dofs_) * gs_size);
  // M q of this sweep, if the chunk uses it. See SweepChunk::EnableMassWeightedSource().
  const auto mass_source = GetMassWeightedSource();
  const bool mass_weighted = mass_source.source != nullptr;
  std::vector<double> face_mu_values;
  std::vector<std::uint64_t> polar_dof_map(max_num_cell_dofs_);

  // Loop over each cell
  const auto& spds = angle_set.GetSPDS();
  const auto& spls = spds.GetLocalSubgrid();
  const std::size_t num_spls = spls.size();
  for (std::size_t spls_index = 0; spls_index < num_spls; ++spls_index)
  {
    auto cell_local_id = spls[spls_index];
    const auto& cell = grid_->GetLocalCell(cell_local_id);
    const auto& cell_mapping = discretization_.GetCellMapping(cell);
    const auto& cell_transport_view = cell_transport_views_[cell_local_id];
    auto& cell_outflow_view = cell_outflow_views_[cell_local_id];
    auto cell_num_faces = cell.faces.size();
    auto cell_num_nodes = cell_mapping.GetNumNodes();

    const auto& face_orientations = spds.GetCellFaceOrientations()[cell_local_id];
    face_mu_values.resize(cell_num_faces);

    const auto& sigma_t = cell_transport_view.GetXS().GetSigmaTotal();

    // Get cell matrices
    const auto& G = unit_cell_matrices_[cell_local_id].intV_shapeI_gradshapeJ;
    const auto& M = unit_cell_matrices_[cell_local_id].intV_shapeI_shapeJ;
    const auto& M_surf = unit_cell_matrices_[cell_local_id].intS_shapeI_shapeJ;
    const auto& Maux = secondary_unit_cell_matrices_[cell_local_id].intV_shapeI_shapeJ;

    // Loop over angles in set (as = angleset, ss = subset)
    const auto ni_deploc_face_counter = deploc_face_counter;
    const auto ni_preloc_face_counter = preloc_face_counter;
    const std::vector<std::uint32_t>& as_angle_indices = angle_set.GetAngleIndices();
    for (std::size_t as_ss_idx = 0; as_ss_idx < as_angle_indices.size(); ++as_ss_idx)
    {
      const auto direction_num = as_angle_indices[as_ss_idx];
      const auto& omega = groupset_.quadrature->GetOmega(direction_num);
      const auto wt = groupset_.quadrature->GetWeight(direction_num);

      // A zero-weight direction has no angular term. With sigma_t = 0 its cell matrix A gives
      // v^T A v = 1/2 int_S r |omega.n| v^2 dS - 1/2 omega.x int_V v^2 dV. For the starting
      // direction (omega.x < 0) this is positive, thus A is nonsingular. For the final direction
      // (omega.x > 0) A is singular if the only inflow face of the cell is on the axis, where
      // r = 0: then A 1 = 0. Thus the sweep does not solve for the final direction. Its flux is
      // the angular-edge flux psi_{Q+1/2} that the recursion gives after the last weighted
      // direction, as for the final direction in 1D spherical geometry.
      const bool final_direction = wt == 0.0 and omega.x > 0.0;

      const auto polar_level = direction_polar_level_[direction_num];
      const auto fac_diamond_difference =
        curvilinear_quadrature_.GetDiamondDifferenceFactor()[direction_num];
      const auto fac_streaming_operator =
        curvilinear_quadrature_.GetStreamingOperatorFactor()[direction_num];

      deploc_face_counter = ni_deploc_face_counter;
      preloc_face_counter = ni_preloc_face_counter;

      // Reset right-hand side
      for (std::size_t gsg = 0; gsg < gs_size; ++gsg)
        for (std::size_t i = 0; i < cell_num_nodes; ++i)
          b[gsg](i) = 0.0;

      for (std::size_t i = 0; i < cell_num_nodes; ++i)
        polar_dof_map[i] = discretization_.MapDOFLocal(cell, i, unknown_manager_, polar_level, 0);

      for (std::size_t i = 0; i < cell_num_nodes; ++i)
      {
        for (std::size_t j = 0; j < cell_num_nodes; ++j)
        {
          const auto jr = polar_dof_map[j];
          for (std::size_t gsg = 0; gsg < gs_size; ++gsg)
            b[gsg](i) += fac_streaming_operator * Maux(i, j) * psi_sweep_[jr + gsg];
        }
      }

      for (std::size_t i = 0; i < cell_num_nodes; ++i)
        for (std::size_t j = 0; j < cell_num_nodes; ++j)
          Amat(i, j) = omega.Dot(G(i, j)) + fac_streaming_operator * Maux(i, j);

      // Update face orientations
      for (std::size_t f = 0; f < cell_num_faces; ++f)
        face_mu_values[f] = omega.Dot(cell.faces[f].normal);

      // Surface integrals
      int in_face_counter = -1;
      for (std::size_t f = 0; f < cell_num_faces; ++f)
      {
        if (face_orientations[f] != FaceOrientation::INCOMING)
          continue;

        const auto& cell_face = cell.faces[f];
        const bool is_local_face = cell_transport_view.IsFaceLocal(f);
        const bool is_boundary_face = not cell_face.has_neighbor;

        if (is_local_face)
          ++in_face_counter;
        else if (not is_boundary_face)
          ++preloc_face_counter;

        const auto& surface_matrix = M_surf[f];
        const std::size_t num_face_nodes = cell_mapping.GetNumFaceNodes(f);
        const double mu_f = -face_mu_values[f];

        // A face on the axis has no inflow. An inner annulus boundary at r > 0 receives its
        // prescribed boundary flux.
        const bool incident_on_symmetric_boundary =
          is_boundary_face and zero_radius_boundary_faces_[cell_local_id][f];

        // The upwind psi of a face node depends only on fj. Get it one time for each fj.
        for (std::size_t fj = 0; fj < num_face_nodes; ++fj)
        {
          const double* psi = nullptr;
          if (is_local_face)
            psi = fluds.UpwindPsi(spls_index, in_face_counter, fj, 0, as_ss_idx);
          else if (not is_boundary_face)
            psi = fluds.NLUpwindPsi(preloc_face_counter, fj, 0, as_ss_idx);
          else if (not incident_on_symmetric_boundary)
            psi = angle_set.PsiBoundary(cell_face.neighbor_id,
                                        direction_num,
                                        cell_local_id,
                                        f,
                                        fj,
                                        0,
                                        IsSurfaceSourceActive());
          upwind_psi_[fj] = psi;
        }

        for (std::size_t fi = 0; fi < num_face_nodes; ++fi)
        {
          const int i = cell_mapping.MapFaceNode(f, fi);
          for (std::size_t fj = 0; fj < num_face_nodes; ++fj)
          {
            const int j = cell_mapping.MapFaceNode(f, fj);
            const double* psi = upwind_psi_[fj];

            const double mu_Nij = mu_f * surface_matrix(i, j);
            Amat(i, j) += mu_Nij;

            if (not psi)
              continue;

            for (std::size_t gsg = 0; gsg < gs_size; ++gsg)
              b[gsg](i) += psi[gsg] * mu_Nij;
          } // for face node j
        } // for face node i
      } // for f

      const auto row_offset =
        static_cast<std::size_t>(direction_num) * static_cast<std::size_t>(num_moments_);
      const double* m2d_row = m2d_op.data() + row_offset;
      const double* d2m_row = d2m_op.data() + row_offset;

      for (std::size_t gsg = 0; gsg < gs_size and final_direction; ++gsg)
        for (std::size_t i = 0; i < cell_num_nodes; ++i)
          b[gsg](i) = psi_sweep_[polar_dof_map[i] + gsg];

      // Angular source M_n^T * q_moms, or M_n^T * (M q_moms), at the cell nodes for all groups.
      if (not final_direction and mass_weighted)
        ComputeAngularSource(mass_source,
                             MassWeightedSourceNode(cell_transport_view),
                             cell_num_nodes,
                             num_moments_,
                             gs_size,
                             m2d_row,
                             nodal_source.data());
      else if (not final_direction)
        ComputeAngularSource(cell_transport_view,
                             cell_num_nodes,
                             num_moments_,
                             gs_gi,
                             gs_size,
                             m2d_row,
                             source_moments_,
                             nodal_source.data());

      // Looping over groups, assembling mass terms
      for (std::size_t gsg = 0; gsg < gs_size and not final_direction; ++gsg)
      {
        double sigma_tg = sigma_t[gs_gi + gsg];

        // Mass matrix and source
        // Atemp = Amat + sigma_tgr * M
        // b += M * q
        for (std::size_t i = 0; i < cell_num_nodes; ++i)
        {
          double temp = mass_weighted ? nodal_source[i * gs_size + gsg] : 0.0;
          for (std::size_t j = 0; j < cell_num_nodes; ++j)
          {
            const double Mij = M(i, j);
            Atemp(i, j) = Amat(i, j) + Mij * sigma_tg;
            if (not mass_weighted)
              temp += Mij * nodal_source[j * gs_size + gsg];
          }
          b[gsg](i) += temp;
        }

        // Solve system
        GaussElimination(Atemp, b[gsg], static_cast<int>(cell_num_nodes));
      } // for gsg

      // Update phi. Zero-weight directions add nothing to the flux moments.
      for (unsigned int m = 0; m < num_moments_ and wt != 0.0; ++m)
      {
        const double wn_d2m = d2m_row[m];
        for (std::size_t i = 0; i < cell_num_nodes; ++i)
        {
          const auto ir = cell_transport_view.MapBlockDOF(i, m, gs_gi);
          for (std::size_t gsg = 0; gsg < gs_size; ++gsg)
            destination_phi_[ir + gsg] += wn_d2m * b[gsg](i);
        }
      }

      // Save angular flux during sweep
      if (SaveAngularFluxEnabled())
      {
        double* cell_psi_data =
          &destination_psi_[discretization_.MapDOFLocal(cell, 0, groupset_.psi_uk_man_, 0, 0)];

        for (std::size_t i = 0; i < cell_num_nodes; ++i)
        {
          const std::size_t imap =
            i * groupset_angle_group_stride_ + direction_num * groupset_group_stride_;
          for (std::size_t gsg = 0; gsg < gs_size; ++gsg)
            cell_psi_data[imap + gsg] = b[gsg](i);
        }
      }

      // For outgoing, non-boundary faces, copy angular flux to fluds and
      // accumulate outflow
      int out_face_counter = -1;
      for (std::size_t f = 0; f < cell_num_faces; ++f)
      {
        if (face_orientations[f] != FaceOrientation::OUTGOING)
          continue;

        out_face_counter++;
        const auto& face = cell.faces[f];
        const bool is_local_face = cell_transport_view.IsFaceLocal(f);
        const bool is_boundary_face = not face.has_neighbor;
        const bool has_outflow = outflow_bank_.StoresOutflow(face.has_neighbor);
        const bool is_reflecting_boundary_face =
          (is_boundary_face and angle_set.GetBoundaries()[face.neighbor_id]->IsReflecting());
        const auto& IntF_shapeI = unit_cell_matrices_[cell_local_id].intS_shapeI[f];

        if (not is_boundary_face and not is_local_face)
          ++deploc_face_counter;

        const double mu_wt_f = wt * face_mu_values[f];
        const std::size_t num_face_nodes = cell_mapping.GetNumFaceNodes(f);
        for (std::size_t fi = 0; fi < num_face_nodes; ++fi)
        {
          const int i = cell_mapping.MapFaceNode(f, fi);

          const double flux_i = mu_wt_f * IntF_shapeI(i);
          if (has_outflow)
            for (size_t gsg = 0; gsg < gs_size; ++gsg)
              cell_outflow_view.Add(f, gs_gi + gsg, flux_i * b[gsg](i));

          double* psi = nullptr;
          if (is_local_face)
            psi = fluds.OutgoingPsi(spls_index, out_face_counter, fi, as_ss_idx);
          else if (not is_boundary_face)
            psi = fluds.NLOutgoingPsi(deploc_face_counter, fi, as_ss_idx);
          else if (is_reflecting_boundary_face)
            psi = angle_set.PsiReflected(face.neighbor_id, direction_num, cell_local_id, f, fi);
          else
            continue;

          if (not is_boundary_face or is_reflecting_boundary_face)
          {
            for (std::size_t gsg = 0; gsg < gs_size; ++gsg)
              psi[gsg] = b[gsg](i);
          }
        } // for fi
      } // for face

      // Update sweeping dependency angular intensity for each polar level (incoming for next
      // interval)
      const auto f0 = 1 / fac_diamond_difference;
      const auto f1 = f0 - 1;
      for (std::size_t i = 0; i < cell_num_nodes; ++i)
      {
        const auto ir = polar_dof_map[i];
        for (std::size_t gsg = 0; gsg < gs_size; ++gsg)
          psi_sweep_[ir + gsg] = f0 * b[gsg](i) - f1 * psi_sweep_[ir + gsg];
      }
    } // for angleset/subset
  } // for cell
}

template <unsigned int NumNodes>
void
AAHSweepChunkRZ::Sweep_FixedN(AngleSet& angle_set)
{
  const auto gs_size = groupset_.GetNumGroups();
  const auto gs_gi = groupset_.first_group;

  int deploc_face_counter = -1;
  int preloc_face_counter = -1;

  auto& fluds = dynamic_cast<AAH_FLUDS&>(angle_set.GetFLUDS());
  const auto& m2d_op = groupset_.quadrature->GetMomentToDiscreteOperator();
  const auto& d2m_op = groupset_.quadrature->GetDiscreteToMomentOperator();

  constexpr std::size_t matrix_size = static_cast<std::size_t>(NumNodes) * NumNodes;
  constexpr auto idx = [](std::size_t i, std::size_t j) -> std::size_t { return i * NumNodes + j; };

  // Keep the right-hand side in node-major order. The groups of each node are contiguous for SIMD
  // loads and stores.
  SimdVector<double> b(static_cast<std::size_t>(gs_size) * NumNodes, 0.0);
  std::vector<double> face_mu_values;
  SimdVector<double> nodal_source(static_cast<std::size_t>(NumNodes) * gs_size);
  // M q of this sweep, if the chunk uses it. See SweepChunk::EnableMassWeightedSource().
  const auto mass_source = GetMassWeightedSource();
  const bool mass_weighted = mass_source.source != nullptr;
  std::vector<std::size_t> moment_dof_map(static_cast<std::size_t>(num_moments_) * NumNodes);

  const auto& spds = angle_set.GetSPDS();
  const auto& spls = spds.GetLocalSubgrid();
  const std::size_t num_spls = spls.size();
  for (std::size_t spls_index = 0; spls_index < num_spls; ++spls_index)
  {
    const auto cell_local_id = spls[spls_index];
    const auto& cell = grid_->GetLocalCell(cell_local_id);
    const auto& cell_mapping = discretization_.GetCellMapping(cell);
    const auto& cell_transport_view = cell_transport_views_[cell_local_id];
    auto& cell_outflow_view = cell_outflow_views_[cell_local_id];
    const auto cell_num_faces = cell.faces.size();

    const auto& face_orientations = spds.GetCellFaceOrientations()[cell_local_id];
    face_mu_values.resize(cell_num_faces);

    const auto& sigma_t = cell_transport_view.GetXS().GetSigmaTotal();

    const auto& G = unit_cell_matrices_[cell_local_id].intV_shapeI_gradshapeJ;
    const auto& M = unit_cell_matrices_[cell_local_id].intV_shapeI_shapeJ;
    const auto& M_surf = unit_cell_matrices_[cell_local_id].intS_shapeI_shapeJ;
    const auto& Maux = secondary_unit_cell_matrices_[cell_local_id].intV_shapeI_shapeJ;

    std::array<double, matrix_size> mass_matrix{};
    std::array<double, matrix_size> aux_matrix{};
    PRAGMA_UNROLL
    for (std::size_t i = 0; i < NumNodes; ++i)
    {
      PRAGMA_UNROLL
      for (std::size_t j = 0; j < NumNodes; ++j)
      {
        mass_matrix[idx(i, j)] = M(i, j);
        aux_matrix[idx(i, j)] = Maux(i, j);
      }
    }

    for (unsigned int m = 0; m < num_moments_; ++m)
    {
      PRAGMA_UNROLL
      for (std::size_t i = 0; i < NumNodes; ++i)
        moment_dof_map[static_cast<std::size_t>(m) * NumNodes + i] =
          cell_transport_view.MapBlockDOF(i, m, gs_gi);
    }

    const auto ni_deploc_face_counter = deploc_face_counter;
    const auto ni_preloc_face_counter = preloc_face_counter;
    const auto& as_angle_indices = angle_set.GetAngleIndices();
    for (std::size_t as_ss_idx = 0; as_ss_idx < as_angle_indices.size(); ++as_ss_idx)
    {
      const auto direction_num = as_angle_indices[as_ss_idx];
      const auto& omega = groupset_.quadrature->GetOmega(direction_num);
      const auto wt = groupset_.quadrature->GetWeight(direction_num);

      // A zero-weight direction has no angular term. With sigma_t = 0 its cell matrix A gives
      // v^T A v = 1/2 int_S r |omega.n| v^2 dS - 1/2 omega.x int_V v^2 dV. For the starting
      // direction (omega.x < 0) this is positive, thus A is nonsingular. For the final direction
      // (omega.x > 0) A is singular if the only inflow face of the cell is on the axis, where
      // r = 0: then A 1 = 0. Thus the sweep does not solve for the final direction. Its flux is
      // the angular-edge flux psi_{Q+1/2} that the recursion gives after the last weighted
      // direction, as for the final direction in 1D spherical geometry.
      const bool final_direction = wt == 0.0 and omega.x > 0.0;

      const auto polar_level = direction_polar_level_[direction_num];
      const auto fac_diamond_difference =
        curvilinear_quadrature_.GetDiamondDifferenceFactor()[direction_num];
      const auto fac_streaming_operator =
        curvilinear_quadrature_.GetStreamingOperatorFactor()[direction_num];

      deploc_face_counter = ni_deploc_face_counter;
      preloc_face_counter = ni_preloc_face_counter;

      std::fill(b.begin(), b.end(), 0.0);

      std::array<std::uint64_t, NumNodes> polar_dof_map{};
      PRAGMA_UNROLL
      for (std::size_t i = 0; i < NumNodes; ++i)
        polar_dof_map[i] = discretization_.MapDOFLocal(cell, i, unknown_manager_, polar_level, 0);

      std::array<double, matrix_size> Amat{};
      PRAGMA_UNROLL
      for (std::size_t i = 0; i < NumNodes; ++i)
      {
        PRAGMA_UNROLL
        for (std::size_t j = 0; j < NumNodes; ++j)
        {
          const auto jr = polar_dof_map[j];
          const double streaming = fac_streaming_operator * aux_matrix[idx(i, j)];
          detail::AddScaledGroups(gs_size, streaming, &psi_sweep_[jr], &b[i * gs_size]);

          Amat[idx(i, j)] = omega.Dot(G(i, j)) + streaming;
        }
      }

      for (std::size_t f = 0; f < cell_num_faces; ++f)
        face_mu_values[f] = omega.Dot(cell.faces[f].normal);

      std::array<const double*, NumNodes> upwind_psi{};
      int in_face_counter = -1;
      for (std::size_t f = 0; f < cell_num_faces; ++f)
      {
        if (face_orientations[f] != FaceOrientation::INCOMING)
          continue;

        const auto& cell_face = cell.faces[f];
        const bool is_local_face = cell_transport_view.IsFaceLocal(f);
        const bool is_boundary_face = not cell_face.has_neighbor;

        if (is_local_face)
          ++in_face_counter;
        else if (not is_boundary_face)
          ++preloc_face_counter;

        // A face on the axis has no inflow. An inner annulus boundary at r > 0 receives its
        // prescribed boundary flux.
        const bool incident_on_symmetric_boundary =
          is_boundary_face and zero_radius_boundary_faces_[cell_local_id][f];
        const auto& surface_matrix = M_surf[f];
        const std::size_t num_face_nodes = cell_mapping.GetNumFaceNodes(f);
        const double mu_f = -face_mu_values[f];

        // The upwind psi of a face node depends only on fj. Get it one time for each fj.
        for (std::size_t fj = 0; fj < num_face_nodes; ++fj)
        {
          const double* psi = nullptr;
          if (is_local_face)
            psi = fluds.UpwindPsi(spls_index, in_face_counter, fj, 0, as_ss_idx);
          else if (not is_boundary_face)
            psi = fluds.NLUpwindPsi(preloc_face_counter, fj, 0, as_ss_idx);
          else if (not incident_on_symmetric_boundary)
          {
            psi = angle_set.PsiBoundary(cell_face.neighbor_id,
                                        direction_num,
                                        cell_local_id,
                                        f,
                                        fj,
                                        0,
                                        IsSurfaceSourceActive());
          }
          upwind_psi[fj] = psi;
        }

        for (std::size_t fi = 0; fi < num_face_nodes; ++fi)
        {
          const int i = cell_mapping.MapFaceNode(f, fi);
          for (std::size_t fj = 0; fj < num_face_nodes; ++fj)
          {
            const int j = cell_mapping.MapFaceNode(f, fj);
            const double* psi = upwind_psi[fj];

            const double mu_Nij = mu_f * surface_matrix(i, j);
            Amat[idx(i, j)] += mu_Nij;

            if (psi != nullptr)
              detail::AddScaledGroups(
                gs_size, mu_Nij, psi, &b[static_cast<std::size_t>(i) * gs_size]);
          }
        }
      }

      const auto row_offset =
        static_cast<std::size_t>(direction_num) * static_cast<std::size_t>(num_moments_);
      const double* __restrict m2d_row = m2d_op.data() + row_offset;
      const double* __restrict d2m_row = d2m_op.data() + row_offset;

      if (final_direction)
      {
        PRAGMA_UNROLL
        for (std::size_t i = 0; i < NumNodes; ++i)
          detail::CopyGroups(gs_size, &psi_sweep_[polar_dof_map[i]], &b[i * gs_size]);
      }

      // Angular source M_n^T * q_moms, or M_n^T * (M q_moms), at the cell nodes for all groups.
      if (not final_direction and mass_weighted)
        ComputeAngularSource(mass_source,
                             MassWeightedSourceNode(cell_transport_view),
                             NumNodes,
                             num_moments_,
                             gs_size,
                             m2d_row,
                             nodal_source.data());
      else if (not final_direction)
        ComputeAngularSource(cell_transport_view,
                             NumNodes,
                             num_moments_,
                             gs_gi,
                             gs_size,
                             m2d_row,
                             source_moments_,
                             nodal_source.data());

      for (unsigned int g0 = 0; g0 < gs_size and not final_direction; g0 += group_block_size_)
      {
        const auto g1 = std::min(g0 + group_block_size_, gs_size);
        const auto block_len = g1 - g0;
        // Read the cross sections of the block in place. The sweep does not write sigma_t, so the
        // SIMD loads of the solve do not wait for narrow stores of a copy.
        const double* sigma_block = &sigma_t[gs_gi + g0];

        if (mass_weighted)
        {
          // The angular source already has the factor M. With a = 1 the helper adds the values.
          PRAGMA_UNROLL
          for (std::size_t i = 0; i < NumNodes; ++i)
            detail::AddScaledGroups(
              block_len, 1.0, &nodal_source[i * gs_size + g0], &b[i * gs_size + g0]);
        }
        else
          detail::AddNodeMajorMassSource<NumNodes>(
            mass_matrix.data(), nodal_source.data(), gs_size, g0, g1, b.data());

        std::size_t k = 0;
        for (; k + Simd::size <= block_len; k += Simd::size)
          detail::CBCSimdBatchSolve<NumNodes>(
            Amat.data(), mass_matrix.data(), sigma_block + k, &b[g0 + k], gs_size);

        for (; k < block_len; ++k)
          detail::ScalarSolve<NumNodes>(
            Amat.data(), mass_matrix.data(), sigma_block[k], &b[g0 + k], gs_size);

        // Zero-weight directions add nothing to the flux moments.
        if (wt != 0.0)
          detail::AccumulateNodeMajorMoments<NumNodes>(gs_size,
                                                       g0,
                                                       g1,
                                                       num_moments_,
                                                       moment_dof_map.data(),
                                                       d2m_row,
                                                       b.data(),
                                                       destination_phi_.data());
      }

      if (SaveAngularFluxEnabled())
      {
        double* cell_psi_data =
          &destination_psi_[discretization_.MapDOFLocal(cell, 0, groupset_.psi_uk_man_, 0, 0)];
        PRAGMA_UNROLL
        for (std::size_t i = 0; i < NumNodes; ++i)
        {
          const std::size_t imap =
            i * groupset_angle_group_stride_ + direction_num * groupset_group_stride_;
          for (std::size_t gsg = 0; gsg < gs_size; ++gsg)
            cell_psi_data[imap + gsg] = b[i * gs_size + gsg];
        }
      }

      int out_face_counter = -1;
      for (std::size_t f = 0; f < cell_num_faces; ++f)
      {
        if (face_orientations[f] != FaceOrientation::OUTGOING)
          continue;

        ++out_face_counter;
        const auto& face = cell.faces[f];
        const bool is_local_face = cell_transport_view.IsFaceLocal(f);
        const bool is_boundary_face = not face.has_neighbor;
        const bool has_outflow = outflow_bank_.StoresOutflow(face.has_neighbor);
        const bool is_reflecting_boundary_face =
          (is_boundary_face and angle_set.GetBoundaries()[face.neighbor_id]->IsReflecting());
        const auto& IntF_shapeI = unit_cell_matrices_[cell_local_id].intS_shapeI[f];

        if (not is_boundary_face and not is_local_face)
          ++deploc_face_counter;

        const double mu_wt_f = wt * face_mu_values[f];
        const std::size_t num_face_nodes = cell_mapping.GetNumFaceNodes(f);
        for (std::size_t fi = 0; fi < num_face_nodes; ++fi)
        {
          const int i = cell_mapping.MapFaceNode(f, fi);

          const double flux_i = mu_wt_f * IntF_shapeI(i);
          if (has_outflow)
            for (std::size_t gsg = 0; gsg < gs_size; ++gsg)
              cell_outflow_view.Add(
                f, gs_gi + gsg, flux_i * b[static_cast<std::size_t>(i) * gs_size + gsg]);

          double* psi = nullptr;
          if (is_local_face)
            psi = fluds.OutgoingPsi(spls_index, out_face_counter, fi, as_ss_idx);
          else if (not is_boundary_face)
            psi = fluds.NLOutgoingPsi(deploc_face_counter, fi, as_ss_idx);
          else if (is_reflecting_boundary_face)
            psi = angle_set.PsiReflected(face.neighbor_id, direction_num, cell_local_id, f, fi);
          else
            continue;

          if (not is_boundary_face or is_reflecting_boundary_face)
            detail::CopyGroups(gs_size, &b[static_cast<std::size_t>(i) * gs_size], psi);
        }
      }

      const auto f0 = 1.0 / fac_diamond_difference;
      const auto f1 = f0 - 1.0;
      PRAGMA_UNROLL
      for (std::size_t i = 0; i < NumNodes; ++i)
      {
        detail::AdvanceAngularEdgeFlux(
          gs_size, f0, f1, &b[i * gs_size], &psi_sweep_[polar_dof_map[i]]);
      }
    }
  }
}

template void AAHSweepChunkRZ::Sweep_FixedN<2>(AngleSet&);
template void AAHSweepChunkRZ::Sweep_FixedN<3>(AngleSet&);
template void AAHSweepChunkRZ::Sweep_FixedN<4>(AngleSet&);
template void AAHSweepChunkRZ::Sweep_FixedN<5>(AngleSet&);
template void AAHSweepChunkRZ::Sweep_FixedN<6>(AngleSet&);
template void AAHSweepChunkRZ::Sweep_FixedN<7>(AngleSet&);
template void AAHSweepChunkRZ::Sweep_FixedN<8>(AngleSet&);

} // namespace opensn
