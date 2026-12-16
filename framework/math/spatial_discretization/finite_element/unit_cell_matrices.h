// SPDX-FileCopyrightText: 2025 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#pragma once

#include "framework/data_types/dense_matrix.h"
#include "framework/data_types/vector3.h"
#include "framework/math/geometry.h"
#include "framework/mesh/mesh/cell.h"
#include "framework/math/spatial_discretization/spatial_discretization.h"

namespace opensn
{

/**
 * Integrals of the finite-element shape functions of one cell that the transport sweeps and most
 * other operations use.
 *
 * Let \f$ b_i \f$ be the shape function of cell node \f$ i \f$ (\f$ 0 \le i < n \f$) and \f$ w \f$
 * the weight of the coordinate system: 1 in Cartesian geometry, \f$ r \f$ in RZ, and \f$ r^2 \f$ in
 * 1D spherical geometry. The weight omits the angular extent (\f$ 2\pi \f$ or \f$ 4\pi \f$).
 *
 * Face integrals are indexed by face node. Face node \f$ f_i \f$ of face \f$ f \f$
 * (\f$ 0 \le f_i < n_f \f$) is cell node `CellMapping::MapFaceNode(f, f_i)`. A shape function of a
 * cell node that is not on face \f$ f \f$ is zero on that face, so the face integrals of such
 * nodes are zero and are not stored.
 */
struct UnitCellMatrices
{
  /// \f$ \int_V w\, b_i \nabla b_j \, dV \f$, n x n, indexed by cell nodes (i, j).
  DenseMatrix<Vector3> intV_shapeI_gradshapeJ;
  /// \f$ \int_V w\, b_i b_j \, dV \f$, n x n, indexed by cell nodes (i, j).
  DenseMatrix<double> intV_shapeI_shapeJ;
  /// \f$ \int_V w\, b_i \, dV \f$, n, indexed by cell node i.
  Vector<double> intV_shapeI;

  /// For each face f, \f$ \int_{S_f} w\, b_{f_i} b_{f_j} \, dA \f$, n_f x n_f, indexed by face
  /// nodes (fi, fj).
  std::vector<DenseMatrix<double>> intS_shapeFI_shapeFJ;
  /// For each face f, \f$ \int_{S_f} w\, b_{f_i} \, dA \f$, n_f, indexed by face node fi.
  std::vector<Vector<double>> intS_shapeFI;
};

/**
 * Integrals of the shape-function gradients of one cell that only diffusion operators use, with
 * the notation of UnitCellMatrices.
 */
struct UnitCellDiffusionMatrices
{
  /// \f$ \int_V w\, \nabla b_i \cdot \nabla b_j \, dV \f$, n x n, indexed by cell nodes (i, j).
  DenseMatrix<double> intV_gradshapeI_gradshapeJ;
  /// For each face f, \f$ \int_{S_f} w\, b_{f_i} \nabla b_j \, dA \f$, n_f x n, indexed by face
  /// node fi and cell node j. The gradient of every cell node is nonzero on the face.
  std::vector<DenseMatrix<Vector3>> intS_shapeFI_gradshapeJ;
};

/// Compute the unit cell matrices of a cell.
UnitCellMatrices
ComputeUnitCellIntegrals(const SpatialDiscretization& sdm,
                         const Cell& cell,
                         CoordinateSystemType coord_sys = CoordinateSystemType::CARTESIAN);

/// Compute the gradient integrals of a cell that diffusion operators use.
UnitCellDiffusionMatrices
ComputeUnitCellDiffusionIntegrals(const SpatialDiscretization& sdm,
                                  const Cell& cell,
                                  CoordinateSystemType coord_sys = CoordinateSystemType::CARTESIAN);

/**
 * The face node of each cell node on face `face`, or -1 for a cell node that is not on the face:
 * the inverse of CellMapping::MapFaceNode. Use it to read face integrals in a loop over cell nodes.
 */
std::vector<int> MapCellNodesToFaceNodes(const CellMapping& cell_mapping, size_t face);

} // namespace opensn
