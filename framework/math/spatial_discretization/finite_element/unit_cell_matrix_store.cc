// SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#include "framework/math/spatial_discretization/finite_element/unit_cell_matrix_store.h"
#include "framework/math/spatial_discretization/finite_element/unit_cell_matrices.h"
#include "framework/math/spatial_discretization/spatial_discretization.h"
#include "framework/mesh/mesh/mesh.h"
#include "framework/utils/error.h"
#include <stdexcept>
#include <string>
#include <utility>

namespace opensn
{

UnitCellMatrixStore::UnitCellMatrixStore(const SpatialDiscretization& sdm,
                                         const CoordinateSystemType coord_sys)
{
  Build(sdm, coord_sys);
}

void
UnitCellMatrixStore::Build(const SpatialDiscretization& sdm, const CoordinateSystemType coord_sys)
{
  OpenSnLogicalErrorIf(built_, "UnitCellMatrixStore: the store is already built.");

  const auto& grid = *sdm.GetGrid();
  const std::size_t num_cells = grid.GetLocalCellCount();

  // Size the arrays first, so that they are allocated once.
  std::size_t num_faces = 0, num_vectors = 0, num_scalars = 0, num_shapes = 0;
  for (std::size_t c = 0; c < num_cells; ++c)
  {
    const auto& cell = grid.GetLocalCell(c);
    const auto& mapping = sdm.GetCellMapping(cell);
    const std::size_t n = mapping.GetNumNodes();
    num_faces += cell.faces.size();
    num_vectors += n * n;
    num_scalars += n * n;
    num_shapes += n;
    for (std::size_t f = 0; f < cell.faces.size(); ++f)
    {
      const std::size_t nf = mapping.GetNumFaceNodes(f);
      num_scalars += nf * nf + nf;
    }
  }

  // Fill local arrays, one cell at a time, and publish them when they are complete.
  std::vector<CellRecord> cells;
  std::vector<UnitCellFaceRecord> faces;
  std::vector<Vector3> vectors;
  std::vector<double> scalars;
  std::vector<double> shape_integrals;
  cells.reserve(num_cells);
  faces.reserve(num_faces);
  vectors.reserve(num_vectors);
  scalars.reserve(num_scalars);
  shape_integrals.reserve(num_shapes);

  for (std::size_t c = 0; c < num_cells; ++c)
  {
    const auto& cell = grid.GetLocalCell(c);
    const auto& mapping = sdm.GetCellMapping(cell);
    const std::size_t n = mapping.GetNumNodes();
    const auto matrices = ComputeUnitCellIntegrals(sdm, cell, coord_sys);
    OpenSnLogicalErrorIf(matrices.intV_shapeI_gradshapeJ.Rows() != n or
                           matrices.intV_shapeI_shapeJ.Rows() != n or
                           matrices.intV_shapeI.size() != n or
                           matrices.intS_shapeFI_shapeFJ.size() != cell.faces.size() or
                           matrices.intS_shapeFI.size() != cell.faces.size(),
                         "UnitCellMatrixStore: the integrals of local cell " + std::to_string(c) +
                           " do not match its mapping.");

    CellRecord record;
    record.vector_offset = vectors.size();
    record.scalar_offset = scalars.size();
    record.shape_offset = shape_integrals.size();
    record.face_offset = faces.size();
    record.num_nodes = static_cast<std::uint32_t>(n);
    record.num_faces = static_cast<std::uint32_t>(cell.faces.size());
    cells.push_back(record);

    for (std::size_t i = 0; i < n; ++i)
      for (std::size_t j = 0; j < n; ++j)
        vectors.push_back(matrices.intV_shapeI_gradshapeJ(i, j));
    for (std::size_t i = 0; i < n; ++i)
      for (std::size_t j = 0; j < n; ++j)
        scalars.push_back(matrices.intV_shapeI_shapeJ(i, j));
    for (std::size_t i = 0; i < n; ++i)
      shape_integrals.push_back(matrices.intV_shapeI(i));

    for (std::size_t f = 0; f < cell.faces.size(); ++f)
    {
      const std::size_t nf = mapping.GetNumFaceNodes(f);
      const auto& face_mass = matrices.intS_shapeFI_shapeFJ[f];
      const auto& face_shape = matrices.intS_shapeFI[f];
      OpenSnLogicalErrorIf(face_mass.Rows() != nf or face_mass.Columns() != nf or
                             face_shape.size() != nf,
                           "UnitCellMatrixStore: the face integrals of local cell " +
                             std::to_string(c) + " do not match its mapping.");

      faces.push_back({scalars.size(), static_cast<std::uint32_t>(nf)});
      for (std::size_t fi = 0; fi < nf; ++fi)
        for (std::size_t fj = 0; fj < nf; ++fj)
          scalars.push_back(face_mass(fi, fj));
      for (std::size_t fi = 0; fi < nf; ++fi)
        scalars.push_back(face_shape(fi));
    }
  }

  cells_ = std::move(cells);
  faces_ = std::move(faces);
  vectors_ = std::move(vectors);
  scalars_ = std::move(scalars);
  shape_integrals_ = std::move(shape_integrals);
  built_ = true;
}

UnitCellMatricesView
UnitCellMatrixStore::at(const std::size_t cell_local_id) const
{
  if (cell_local_id >= cells_.size())
    throw std::out_of_range("UnitCellMatrixStore: local cell " + std::to_string(cell_local_id) +
                            " is out of range; the store has " + std::to_string(cells_.size()) +
                            " cells.");
  return MakeView(cell_local_id);
}

UnitCellMatricesView
UnitCellMatrixStore::MakeView(const std::size_t cell_local_id) const
{
  const auto& cell = cells_[cell_local_id];
  const std::size_t n = cell.num_nodes;
  const UnitCellFaceRecord* faces = faces_.data() + cell.face_offset;
  return {{vectors_.data() + cell.vector_offset, n, n},
          {scalars_.data() + cell.scalar_offset, n, n},
          {shape_integrals_.data() + cell.shape_offset, n},
          {scalars_.data(), faces, cell.num_faces},
          {scalars_.data(), faces, cell.num_faces}};
}

std::size_t
UnitCellMatrixStore::GetNumBytes() const
{
  return cells_.capacity() * sizeof(CellRecord) + faces_.capacity() * sizeof(UnitCellFaceRecord) +
         vectors_.capacity() * sizeof(Vector3) + scalars_.capacity() * sizeof(double) +
         shape_integrals_.capacity() * sizeof(double);
}

} // namespace opensn
