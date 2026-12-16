// SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#pragma once

#include "framework/data_types/dense_matrix.h"
#include "framework/data_types/vector.h"
#include "framework/data_types/vector3.h"
#include "framework/math/geometry.h"
#include <cassert>
#include <cstddef>
#include <cstdint>
#include <vector>

namespace opensn
{

class SpatialDiscretization;

/// Read-only view of a row-major matrix stored elsewhere.
template <typename T>
class UnitMatrixView
{
public:
  UnitMatrixView(const T* data, std::size_t rows, std::size_t cols)
    : data_(data), rows_(rows), cols_(cols)
  {
  }

  const T& operator()(std::size_t i, std::size_t j) const
  {
    assert(i < rows_ and j < cols_);
    return data_[i * cols_ + j];
  }

  std::size_t Rows() const { return rows_; }
  std::size_t Columns() const { return cols_; }
  /// Entry (i, j) is at index i * Columns() + j.
  const T* data() const { return data_; }

  /// An owning copy, for operations that need a DenseMatrix.
  DenseMatrix<T> ToDenseMatrix() const
  {
    DenseMatrix<T> matrix(rows_, cols_);
    for (std::size_t i = 0; i < rows_; ++i)
      for (std::size_t j = 0; j < cols_; ++j)
        matrix(i, j) = (*this)(i, j);
    return matrix;
  }

private:
  const T* data_;
  std::size_t rows_;
  std::size_t cols_;
};

/// Read-only view of a vector stored elsewhere.
class UnitVectorView
{
public:
  UnitVectorView(const double* data, std::size_t size) : data_(data), size_(size) {}

  double operator()(std::size_t i) const
  {
    assert(i < size_);
    return data_[i];
  }

  std::size_t size() const { return size_; }
  const double* data() const { return data_; }
  const double* begin() const { return data_; }
  const double* end() const { return data_ + size_; }

private:
  const double* data_;
  std::size_t size_;
};

/// Where the face integrals of one face are in the double array of a UnitCellMatrixStore.
struct UnitCellFaceRecord
{
  /// Start of the face mass matrix, which the face shape integrals follow.
  std::size_t scalar_offset = 0;
  /// Number of face nodes.
  std::uint32_t num_nodes = 0;
};

/// The face mass matrix view of each face of a cell, indexed by face.
class UnitFaceMassViews
{
public:
  UnitFaceMassViews(const double* scalars, const UnitCellFaceRecord* faces, std::size_t num_faces)
    : scalars_(scalars), faces_(faces), num_faces_(num_faces)
  {
  }

  UnitMatrixView<double> operator[](std::size_t f) const
  {
    assert(f < num_faces_);
    const auto& face = faces_[f];
    return {scalars_ + face.scalar_offset, face.num_nodes, face.num_nodes};
  }

  std::size_t size() const { return num_faces_; }

private:
  const double* scalars_;
  const UnitCellFaceRecord* faces_;
  std::size_t num_faces_;
};

/// The face shape integral view of each face of a cell, indexed by face.
class UnitFaceShapeViews
{
public:
  UnitFaceShapeViews(const double* scalars, const UnitCellFaceRecord* faces, std::size_t num_faces)
    : scalars_(scalars), faces_(faces), num_faces_(num_faces)
  {
  }

  UnitVectorView operator[](std::size_t f) const
  {
    assert(f < num_faces_);
    const auto& face = faces_[f];
    const std::size_t nf = face.num_nodes;
    return {scalars_ + face.scalar_offset + nf * nf, nf};
  }

  std::size_t size() const { return num_faces_; }

private:
  const double* scalars_;
  const UnitCellFaceRecord* faces_;
  std::size_t num_faces_;
};

/**
 * Read-only views of the integrals of one cell in a UnitCellMatrixStore, with the members, names,
 * shapes, and indexing of UnitCellMatrices: `intV_shapeI_shapeJ(i, j)`,
 * `intS_shapeFI_shapeFJ[f](fi, fj)`, `intS_shapeFI[f](fi)`, and so on. A view is valid while the
 * store exists.
 */
struct UnitCellMatricesView
{
  UnitMatrixView<Vector3> intV_shapeI_gradshapeJ;
  UnitMatrixView<double> intV_shapeI_shapeJ;
  UnitVectorView intV_shapeI;
  UnitFaceMassViews intS_shapeFI_shapeFJ;
  UnitFaceShapeViews intS_shapeFI;
};

/**
 * The unit cell matrices (see UnitCellMatrices) of every local cell, in a few contiguous arrays.
 *
 * Each cell's gradient matrix is in a Vector3 array. Its mass matrix, followed by the face mass
 * matrix and then the face shape integrals of each face, is in a double array. The volume shape
 * integrals are in a separate double array. Matrices are row major. The CPU AAH sweeps read the
 * first two arrays in this order through the raw accessors; other code reads the integrals through
 * operator[], with the names and indexing of UnitCellMatrices.
 *
 * The store is built once; it cannot be copied, moved, or built again, so pointers and views into
 * it stay valid while it exists.
 */
class UnitCellMatrixStore
{
public:
  UnitCellMatrixStore() = default;

  /// Builds the store of the local cells of the discretization's grid.
  explicit UnitCellMatrixStore(const SpatialDiscretization& sdm,
                               CoordinateSystemType coord_sys = CoordinateSystemType::CARTESIAN);

  UnitCellMatrixStore(const UnitCellMatrixStore&) = delete;
  UnitCellMatrixStore& operator=(const UnitCellMatrixStore&) = delete;
  UnitCellMatrixStore(UnitCellMatrixStore&&) = delete;
  UnitCellMatrixStore& operator=(UnitCellMatrixStore&&) = delete;
  ~UnitCellMatrixStore() = default;

  /**
   * Computes the unit cell matrices of every local cell of the discretization's grid, one cell at a
   * time, so that no second copy exists. Throws std::logic_error if the store is already built.
   * Not collective.
   */
  void Build(const SpatialDiscretization& sdm,
             CoordinateSystemType coord_sys = CoordinateSystemType::CARTESIAN);

  /// Whether Build has run.
  bool IsBuilt() const { return built_; }

  /// The number of cells, the local cell count of the grid.
  std::size_t size() const { return cells_.size(); }

  /// The integrals of a local cell.
  UnitCellMatricesView operator[](std::size_t cell_local_id) const
  {
    assert(cell_local_id < cells_.size());
    return MakeView(cell_local_id);
  }

  /// The integrals of a local cell, with a bounds check that throws std::out_of_range.
  UnitCellMatricesView at(std::size_t cell_local_id) const;

  /// The cell's gradient matrix, entry (i, j) at index i * n + j for n cell nodes.
  const Vector3* GetGradientMatrix(std::size_t cell_local_id) const
  {
    return &vectors_[cells_[cell_local_id].vector_offset];
  }

  /// The cell's mass matrix, entry (i, j) at index i * n + j.
  const double* GetMassMatrix(std::size_t cell_local_id) const
  {
    return &scalars_[cells_[cell_local_id].scalar_offset];
  }

  /// The face mass matrix of face f, entry (fi, fj) at index fi * nf + fj for nf face nodes,
  /// followed by the face shape integrals.
  const double* GetFaceMassMatrix(std::size_t cell_local_id, std::size_t f) const
  {
    return &scalars_[faces_[cells_[cell_local_id].face_offset + f].scalar_offset];
  }

  /// The face shape integrals of face f, one for each face node.
  const double* GetFaceShapeIntegrals(std::size_t cell_local_id, std::size_t f) const
  {
    const auto& face = faces_[cells_[cell_local_id].face_offset + f];
    return &scalars_[face.scalar_offset +
                     static_cast<std::size_t>(face.num_nodes) * face.num_nodes];
  }

  /// Bytes held by the arrays of the store.
  std::size_t GetNumBytes() const;

private:
  struct CellRecord
  {
    std::size_t vector_offset = 0;
    std::size_t scalar_offset = 0;
    std::size_t shape_offset = 0;
    std::size_t face_offset = 0;
    std::uint32_t num_nodes = 0;
    std::uint32_t num_faces = 0;
  };

  UnitCellMatricesView MakeView(std::size_t cell_local_id) const;

  bool built_ = false;
  std::vector<CellRecord> cells_;
  std::vector<UnitCellFaceRecord> faces_;
  std::vector<Vector3> vectors_;
  std::vector<double> scalars_;
  std::vector<double> shape_integrals_;
};

} // namespace opensn
