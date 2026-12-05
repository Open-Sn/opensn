// SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#pragma once

#include "framework/mesh/mesh/cell.h"
#include "framework/mesh/mesh/mesh.h"
#include <cstddef>
#include <vector>

namespace opensn
{

/**
 * Check whether all vertices of a face have radial coordinate r = 0 exactly.
 * Such a face is on the symmetry axis (RZ) or is the center of a solid sphere. The radial weight of
 * the face integrals is zero at each point of the face, so the face has zero weighted area and no
 * inflow. A face that has a vertex at r > 0 has a nonzero weighted area and receives its boundary
 * condition, however small r is.
 *
 * \param grid Mesh that owns the face vertices.
 * \param face Cell face to check.
 * \param radial_coordinate Index of the radial coordinate in a vertex: 0 (x) in RZ geometry and 2
 *        (z) in 1D spherical geometry.
 * \return True if every vertex of the face has r = 0, otherwise false.
 */
inline bool
IsZeroRadiusFace(const Mesh& grid, const CellFace& face, std::size_t radial_coordinate)
{
  for (const auto vertex_id : face.vertex_ids)
    if (grid.GlobalVertex(vertex_id)[radial_coordinate] != 0.0)
      return false;
  return true;
}

/**
 * Find the boundary faces of the local cells that have all vertices at r = 0 exactly.
 * The sweep chunks call this function one time during construction. Thus a sweep reads a flag and
 * does not read the face vertices for each direction.
 *
 * \param grid Mesh that owns the local cells.
 * \param radial_coordinate Index of the radial coordinate in a vertex: 0 (x) in RZ geometry and 2
 *        (z) in 1D spherical geometry.
 * \return One flag vector for each local cell, indexed by cell local ID and then by face index. A
 *         flag is true if the face is a boundary face and IsZeroRadiusFace is true for it.
 */
inline std::vector<std::vector<bool>>
FindZeroRadiusBoundaryFaces(const Mesh& grid, std::size_t radial_coordinate)
{
  std::vector<std::vector<bool>> zero_radius_boundary_faces(grid.GetLocalCellCount());
  for (const auto& cell : grid.GetLocalCells())
  {
    auto& face_flags = zero_radius_boundary_faces[cell->local_id];
    face_flags.assign(cell->faces.size(), false);
    for (std::size_t f = 0; f < cell->faces.size(); ++f)
    {
      const auto& face = cell->faces[f];
      face_flags[f] = not face.has_neighbor and IsZeroRadiusFace(grid, face, radial_coordinate);
    }
  }
  return zero_radius_boundary_faces;
}

} // namespace opensn
