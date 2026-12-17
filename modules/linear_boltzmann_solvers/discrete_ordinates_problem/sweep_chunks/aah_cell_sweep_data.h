// SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#pragma once

#include "framework/data_types/vector3.h"
#include <cstddef>
#include <cstdint>
#include <vector>

namespace opensn
{

class Mesh;
class SpatialDiscretization;
class CellLBSView;
class UnitCellMatrixStore;

/**
 * Contiguous copies of the local cell topology that the CPU AAH sweep kernels read, with pointers
 * to the cell's integrals in the problem's unit cell matrix store.
 *
 * On an unstructured mesh every angle set holds one direction, so a sweep visits each cell once
 * per direction and reads its data from memory each time. Reading it from a few contiguous arrays
 * instead of the cell and its mapping, which are separate heap objects, takes fewer memory
 * accesses. The store keeps the integrals of all cells in contiguous arrays, in the order the
 * kernels read them, so this data does not copy them. The data depends only on the mesh and the
 * discretization, so the problem builds it once and every groupset shares it. It is valid while the
 * store it was built from exists.
 */
class AAHCellSweepData
{
public:
  /// A face of a cell.
  struct Face
  {
    /// Outward unit normal.
    Vector3 normal;
    /// Global id of the neighbor cell, or the boundary id of a boundary face.
    std::uint64_t neighbor_id = 0;
    /// The face's surface mass matrix, followed by its shape integrals, in the store.
    const double* integrals = nullptr;
    /// Start of the face's node mapping in the face-node array.
    std::size_t node_offset = 0;
    /// Number of nodes of the face.
    std::uint32_t num_nodes = 0;
    /// Whether the face has a neighbor cell, that is, is not on a boundary.
    bool has_neighbor = false;
    /// Whether the neighbor cell is on this rank.
    bool is_local = false;
  };

  /// A cell.
  struct Cell
  {
    /// Local node index of the cell's node 0 in the flux-moment layout.
    std::size_t first_node = 0;
    /// Start of the cell's faces in the face array.
    std::size_t face_offset = 0;
    /// The cell's gradient matrix in the store.
    const Vector3* gradient_matrix = nullptr;
    /// The cell's mass matrix in the store.
    const double* mass_matrix = nullptr;
    std::uint32_t num_nodes = 0;
    std::uint32_t num_faces = 0;
  };

  /// Builds the data of every local cell. The data points into unit_cell_matrices, which must
  /// outlive it.
  AAHCellSweepData(const Mesh& grid,
                   const SpatialDiscretization& discretization,
                   const UnitCellMatrixStore& unit_cell_matrices,
                   const std::vector<CellLBSView>& cell_transport_views);

  const Cell& GetCell(std::size_t cell_local_id) const { return cells_[cell_local_id]; }

  /// The cell's faces, in the order of the cell's faces.
  const Face* GetFaces(const Cell& cell) const { return &faces_[cell.face_offset]; }

  /// Entry (i, j) of the cell's integral of shape function i times the gradient of shape
  /// function j, at index i * num_nodes + j.
  const Vector3* GetGradientMatrix(const Cell& cell) const { return cell.gradient_matrix; }

  /// Entry (i, j) of the cell's mass matrix, at index i * num_nodes + j.
  const double* GetMassMatrix(const Cell& cell) const { return cell.mass_matrix; }

  /// The cell node of each face node.
  const int* GetFaceNodes(const Face& face) const { return &face_nodes_[face.node_offset]; }

  /// Entry (fi, fj) of the face's surface mass matrix between the cell nodes of face nodes fi and
  /// fj, at index fi * face.num_nodes + fj.
  const double* GetFaceMassMatrix(const Face& face) const { return face.integrals; }

  /// The face's integral of the shape function of the cell node of each face node.
  const double* GetFaceShapeIntegrals(const Face& face) const
  {
    return face.integrals + static_cast<std::size_t>(face.num_nodes) * face.num_nodes;
  }

private:
  std::vector<Cell> cells_;
  std::vector<Face> faces_;
  std::vector<int> face_nodes_;
};

} // namespace opensn
