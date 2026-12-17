// SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep_chunks/aah_cell_sweep_data.h"
#include "framework/math/spatial_discretization/finite_element/unit_cell_matrix_store.h"
#include "framework/math/spatial_discretization/spatial_discretization.h"
#include "framework/mesh/mesh/mesh.h"
#include "framework/utils/error.h"
#include "modules/linear_boltzmann_solvers/lbs_problem/lbs_view.h"
#include <string>

namespace opensn
{

AAHCellSweepData::AAHCellSweepData(const Mesh& grid,
                                   const SpatialDiscretization& discretization,
                                   const UnitCellMatrixStore& unit_cell_matrices,
                                   const std::vector<CellLBSView>& cell_transport_views)
{
  const auto num_cells = grid.GetLocalCellCount();
  OpenSnLogicalErrorIf(unit_cell_matrices.size() != num_cells,
                       "AAHCellSweepData: the unit cell matrix store has " +
                         std::to_string(unit_cell_matrices.size()) + " cells, but the grid has " +
                         std::to_string(num_cells) + " local cells.");

  // Size the arrays first, so that they are allocated once.
  std::size_t num_faces = 0, num_face_nodes = 0;
  for (std::size_t c = 0; c < num_cells; ++c)
  {
    const auto& cell = grid.GetLocalCell(c);
    const auto& mapping = discretization.GetCellMapping(cell);
    num_faces += cell.faces.size();
    for (std::size_t f = 0; f < cell.faces.size(); ++f)
      num_face_nodes += mapping.GetNumFaceNodes(f);
  }
  cells_.reserve(num_cells);
  faces_.reserve(num_faces);
  face_nodes_.reserve(num_face_nodes);

  for (std::size_t c = 0; c < num_cells; ++c)
  {
    const auto& cell = grid.GetLocalCell(c);
    const auto& mapping = discretization.GetCellMapping(cell);
    const auto& transport_view = cell_transport_views[c];
    const std::size_t n = mapping.GetNumNodes();
    const auto matrices = unit_cell_matrices[c];
    OpenSnLogicalErrorIf(matrices.intV_shapeI_shapeJ.Rows() != n or
                           matrices.intS_shapeFI_shapeFJ.size() != cell.faces.size(),
                         "AAHCellSweepData: the unit cell matrices of local cell " +
                           std::to_string(c) + " do not match its mapping.");

    Cell entry;
    entry.first_node = transport_view.GetFirstNode();
    entry.face_offset = faces_.size();
    entry.gradient_matrix = unit_cell_matrices.GetGradientMatrix(c);
    entry.mass_matrix = unit_cell_matrices.GetMassMatrix(c);
    entry.num_nodes = static_cast<std::uint32_t>(n);
    entry.num_faces = static_cast<std::uint32_t>(cell.faces.size());
    cells_.push_back(entry);

    for (std::size_t f = 0; f < cell.faces.size(); ++f)
    {
      const auto& cell_face = cell.faces[f];
      const std::size_t nf = mapping.GetNumFaceNodes(f);
      OpenSnLogicalErrorIf(matrices.intS_shapeFI_shapeFJ[f].Rows() != nf,
                           "AAHCellSweepData: the face integrals of local cell " +
                             std::to_string(c) + " do not match its mapping.");

      Face face;
      face.normal = cell_face.normal;
      face.neighbor_id = cell_face.neighbor_id;
      face.integrals = unit_cell_matrices.GetFaceMassMatrix(c, f);
      face.node_offset = face_nodes_.size();
      face.num_nodes = static_cast<std::uint32_t>(nf);
      face.has_neighbor = cell_face.has_neighbor;
      face.is_local = transport_view.IsFaceLocal(f);
      faces_.push_back(face);

      for (std::size_t fi = 0; fi < nf; ++fi)
        face_nodes_.push_back(mapping.MapFaceNode(f, fi));
    }
  }
}

} // namespace opensn
