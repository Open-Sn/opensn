// SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#include "framework/mesh/raytrace/material_hull.h"
#include "framework/mesh/mesh/mesh.h"
#include "framework/mesh/mesh/cell.h"
#include "framework/utils/collective_error.h"
#include "framework/utils/error.h"
#include "framework/runtime.h"
#include <algorithm>
#include <array>
#include <cmath>
#include <functional>
#include <limits>
#include <utility>
#include <set>
#include <string>
#include <tuple>

namespace opensn
{

namespace
{

/// Number of coordinates and of integer attributes that describe one triangle in the gather.
constexpr std::size_t COORDS_PER_TRIANGLE = 9;
constexpr std::size_t KEYS_PER_TRIANGLE = 6;

/// Gathers the values of every rank, in rank order, on every rank. The local size must fit in an
/// int on every rank.
template <typename T>
std::vector<T>
GatherFromAllRanks(const std::vector<T>& local_values)
{
  const auto local_size = static_cast<int>(local_values.size());
  std::vector<int> sizes(mpi_comm.size(), 0);
  mpi_comm.all_gather(local_size, sizes);

  std::vector<int> displacements(mpi_comm.size(), 0);
  std::size_t total_size = 0;
  for (int rank = 0; rank < mpi_comm.size(); ++rank)
  {
    displacements[rank] = static_cast<int>(total_size);
    total_size += static_cast<std::size_t>(sizes[rank]);
    OpenSnLogicalErrorIf(total_size > static_cast<std::size_t>(std::numeric_limits<int>::max()),
                         "Material hull: The hull is too large to gather. Its entries exceed " +
                           std::to_string(std::numeric_limits<int>::max()) + ".");
  }

  // An allocation that fails on one rank is raised on every rank, so that none waits in the
  // gather below.
  std::vector<T> global_values;
  RunWithCollectiveErrors([&global_values, total_size]() { global_values.resize(total_size); });
  mpi_comm.all_gather(local_values, global_values, sizes, displacements);
  return global_values;
}

double
LongestEdge(const HullTriangle& triangle)
{
  const auto& v = triangle.vertices;
  return std::max({(v[1] - v[0]).Norm(), (v[2] - v[1]).Norm(), (v[0] - v[2]).Norm()});
}

/**
 * Squared sine of the angle at the first vertex below which the normal of a triangle is computed
 * with exact products. A cross product carries a round-off of about eps |ab| |ac| per component,
 * which tilts the normal by about eps / sin(angle) and moves the projection of a point at a
 * distance d from the vertex off the plane by d times that; at this sine, 1e-4, the tilt stays far
 * below the tolerance of FindTrianglesAt.
 */
constexpr double THIN_TRIANGLE_SINE_SQUARED = 1.0e-8;

/// a b - c d to within a few units in the last place (Kahan's difference of products).
double
DifferenceOfProducts(const double a, const double b, const double c, const double d)
{
  const double cd = c * d;
  // The rounding error of c d, recovered exactly.
  const double error = std::fma(-c, d, cd);
  return std::fma(a, b, -cd) + error;
}

/// Cross product with each component accurate to a few units in the last place.
Vector3
AccurateCross(const Vector3& u, const Vector3& v)
{
  return {DifferenceOfProducts(u.y, v.z, u.z, v.y),
          DifferenceOfProducts(u.z, v.x, u.x, v.z),
          DifferenceOfProducts(u.x, v.y, u.y, v.x)};
}

/// Point of the segment AB closest to P; A when the segment has zero length.
Vector3
ClosestPointOnSegment(const Vector3& P, const Vector3& A, const Vector3& B)
{
  const Vector3 ab = B - A;
  const double length_squared = ab.Dot(ab);
  if (length_squared == 0.0)
    return A;
  return A + std::clamp((P - A).Dot(ab) / length_squared, 0.0, 1.0) * ab;
}

} // namespace

std::shared_ptr<MaterialHull>
MaterialHull::Extract(const Mesh& grid, const FaceSelection selection)
{
  OpenSnInvalidArgumentIf(grid.GetDimension() != 3,
                          "Material hull: The mesh has dimension " +
                            std::to_string(grid.GetDimension()) + ". Expected 3.");

  // Block id that stands for the exterior while the materials are not yet indexed.
  constexpr std::uint64_t exterior_block = std::numeric_limits<std::uint64_t>::max();

  std::vector<double> local_coords;
  std::vector<std::uint64_t> local_keys;
  const auto Emit = [&local_coords, &local_keys](const Vector3& a,
                                                 const Vector3& b,
                                                 const Vector3& c,
                                                 const std::uint64_t back_block,
                                                 const std::uint64_t front_block,
                                                 const std::uint64_t boundary_id,
                                                 const std::uint64_t owner_cell,
                                                 const std::uint64_t face,
                                                 const std::uint64_t side)
  {
    for (const auto& vertex : {a, b, c})
      local_coords.insert(local_coords.end(), {vertex.x, vertex.y, vertex.z});
    local_keys.insert(local_keys.end(),
                      {back_block, front_block, boundary_id, owner_cell, face, side});
  };

  // The local faces are checked before any rank enters the gathers below, and a failure on one
  // rank is raised on every rank.
  RunWithCollectiveErrors(
    [&]()
    {
      for (const auto& cell : grid.GetLocalCells())
        for (std::size_t f = 0; f < cell->faces.size(); ++f)
        {
          const auto& face = cell->faces[f];
          std::uint64_t front_block = exterior_block;
          std::uint64_t boundary_id = NO_BOUNDARY;
          if (face.has_neighbor)
          {
            // A face between two cells is emitted by the cell with the lower global id, which is a
            // local cell on exactly one rank.
            if (cell->global_id > face.neighbor_id)
              continue;
            const auto& neighbor = grid.GetGlobalCell(face.neighbor_id);
            if (selection == FaceSelection::MATERIAL_INTERFACES and
                neighbor.block_id == cell->block_id)
              continue;
            front_block = neighbor.block_id;
          }
          else
            boundary_id = face.neighbor_id;

          // The face vertices are ordered counter-clockwise seen from outside the cell, so the
          // triangles below have the outward normal of the owner cell.
          const auto& vertex_ids = face.vertex_ids;
          const std::size_t num_vertices = vertex_ids.size();
          OpenSnLogicalErrorIf(num_vertices < 3,
                               "Material hull: Face " + std::to_string(f) + " of cell " +
                                 std::to_string(cell->global_id) + " has " +
                                 std::to_string(num_vertices) + " vertices. Expected at least 3.");
          // A face with three vertices is planar and is kept whole. Any other face gives one
          // triangle per edge around the face centroid: the side triangles of the piecewise-linear
          // discretization.
          if (num_vertices == 3)
            Emit(grid.GlobalVertex(vertex_ids[0]),
                 grid.GlobalVertex(vertex_ids[1]),
                 grid.GlobalVertex(vertex_ids[2]),
                 cell->block_id,
                 front_block,
                 boundary_id,
                 cell->global_id,
                 f,
                 0);
          else
            for (std::size_t side = 0; side < num_vertices; ++side)
              Emit(grid.GlobalVertex(vertex_ids[side]),
                   grid.GlobalVertex(vertex_ids[(side + 1) % num_vertices]),
                   face.centroid,
                   cell->block_id,
                   front_block,
                   boundary_id,
                   cell->global_id,
                   f,
                   side);
        }

      constexpr auto max_count = static_cast<std::size_t>(std::numeric_limits<int>::max());
      OpenSnLogicalErrorIf(local_coords.size() > max_count or local_keys.size() > max_count,
                           "Material hull: The local hull on rank " +
                             std::to_string(mpi_comm.rank()) + " is too large to gather.");
    });

  const auto coords = GatherFromAllRanks(local_coords);
  const auto keys = GatherFromAllRanks(local_keys);
  OpenSnInternalErrorIf(
    coords.size() % COORDS_PER_TRIANGLE != 0 or keys.size() % KEYS_PER_TRIANGLE != 0 or
      coords.size() / COORDS_PER_TRIANGLE != keys.size() / KEYS_PER_TRIANGLE,
    "Material hull: The gathered coordinates (" + std::to_string(coords.size()) + ") and keys (" +
      std::to_string(keys.size()) + ") do not describe the same triangles.");
  const std::size_t num_triangles = keys.size() / KEYS_PER_TRIANGLE;
  OpenSnLogicalErrorIf(num_triangles > std::numeric_limits<std::uint32_t>::max(),
                       "Material hull: The hull has " + std::to_string(num_triangles) +
                         " triangles. At most 2^32 - 1 are supported.");

  std::set<unsigned int> unique_block_ids;
  for (std::size_t t = 0; t < num_triangles; ++t)
    for (std::size_t k = 0; k < 2; ++k)
      if (const auto block = keys[t * KEYS_PER_TRIANGLE + k]; block != exterior_block)
        unique_block_ids.insert(static_cast<unsigned int>(block));
  std::vector<unsigned int> block_ids(unique_block_ids.begin(), unique_block_ids.end());

  const auto MaterialIndex = [&block_ids](const std::uint64_t block)
  {
    if (block == exterior_block)
      return static_cast<std::uint32_t>(block_ids.size());
    const auto it = std::lower_bound(block_ids.begin(), block_ids.end(), block);
    return static_cast<std::uint32_t>(it - block_ids.begin());
  };

  std::vector<HullTriangle> triangles(num_triangles);
  for (std::size_t t = 0; t < num_triangles; ++t)
  {
    auto& triangle = triangles[t];
    const double* xyz = &coords[t * COORDS_PER_TRIANGLE];
    for (std::size_t v = 0; v < 3; ++v)
      triangle.vertices[v] = Vector3(xyz[3 * v], xyz[3 * v + 1], xyz[3 * v + 2]);
    const std::uint64_t* key = &keys[t * KEYS_PER_TRIANGLE];
    triangle.back_material = MaterialIndex(key[0]);
    triangle.front_material = MaterialIndex(key[1]);
    triangle.boundary_id = key[2];
    triangle.owner_cell = key[3];
    triangle.face = static_cast<std::uint32_t>(key[4]);
    triangle.side = static_cast<std::uint32_t>(key[5]);
  }

  // The gather order depends on the partitioning; this order does not.
  std::sort(
    triangles.begin(),
    triangles.end(),
    [](const HullTriangle& a, const HullTriangle& b)
    { return std::tie(a.owner_cell, a.face, a.side) < std::tie(b.owner_cell, b.face, b.side); });

  return std::make_shared<MaterialHull>(std::move(triangles), std::move(block_ids));
}

MaterialHull::MaterialHull(std::vector<HullTriangle> triangles, std::vector<unsigned int> block_ids)
  : triangles_(std::move(triangles)), block_ids_(std::move(block_ids))
{
  OpenSnInvalidArgumentIf(std::adjacent_find(block_ids_.begin(),
                                             block_ids_.end(),
                                             std::greater_equal<>()) != block_ids_.end(),
                          "Material hull: The block IDs must be sorted and unique.");
  OpenSnInvalidArgumentIf(triangles_.size() > std::numeric_limits<std::uint32_t>::max(),
                          "Material hull: The hull has " + std::to_string(triangles_.size()) +
                            " triangles. At most 2^32 - 1 are supported.");

  Vector3 lower(std::numeric_limits<double>::max(),
                std::numeric_limits<double>::max(),
                std::numeric_limits<double>::max());
  Vector3 upper = -1.0 * lower;
  for (const auto& triangle : triangles_)
  {
    OpenSnInvalidArgumentIf(
      triangle.back_material > GetExteriorIndex() or triangle.front_material > GetExteriorIndex(),
      "Material hull: A triangle refers to material " +
        std::to_string(std::max(triangle.back_material, triangle.front_material)) +
        ", but the hull has " + std::to_string(block_ids_.size()) + " materials and the exterior.");
    for (const auto& vertex : triangle.vertices)
    {
      lower = Vector3(
        std::min(lower.x, vertex.x), std::min(lower.y, vertex.y), std::min(lower.z, vertex.z));
      upper = Vector3(
        std::max(upper.x, vertex.x), std::max(upper.y, vertex.y), std::max(upper.z, vertex.z));
    }
  }
  size_ = triangles_.empty() ? 0.0 : (upper - lower).Norm();
  sorted_by_face_ =
    std::is_sorted(triangles_.begin(),
                   triangles_.end(),
                   [](const HullTriangle& a, const HullTriangle& b)
                   { return std::tie(a.owner_cell, a.face) < std::tie(b.owner_cell, b.face); });
}

std::uint32_t
MaterialHull::GetMaterialIndex(const unsigned int block_id) const
{
  const auto it = std::lower_bound(block_ids_.begin(), block_ids_.end(), block_id);
  OpenSnInvalidArgumentIf(it == block_ids_.end() or *it != block_id,
                          "Material hull: Block ID " + std::to_string(block_id) +
                            " does not appear in the hull.");
  return static_cast<std::uint32_t>(it - block_ids_.begin());
}

std::vector<std::uint32_t>
MaterialHull::FindTrianglesAt(const Vector3& point, const double relative_tolerance) const
{
  std::vector<std::uint32_t> found;
  for (std::size_t t = 0; t < triangles_.size(); ++t)
  {
    const auto& v = triangles_[t].vertices;
    const double distance = (ClosestPointOnTriangle(point, v[0], v[1], v[2]) - point).Norm();
    if (distance <= relative_tolerance * LongestEdge(triangles_[t]))
      found.push_back(static_cast<std::uint32_t>(t));
  }
  return found;
}

std::vector<std::uint32_t>
MaterialHull::FindEndPointExclusions(const Vector3& point, const double relative_tolerance) const
{
  return SelectEndPointExclusions(point, FindTrianglesAt(point, relative_tolerance));
}

std::vector<std::uint32_t>
MaterialHull::FindFaceEndPointExclusions(const Vector3& point,
                                         const std::uint64_t owner_cell,
                                         const std::uint32_t face,
                                         const double relative_tolerance) const
{
  // The triangles are sorted by (owner cell, face, side), so those of the face are contiguous.
  OpenSnLogicalErrorIf(not sorted_by_face_,
                       "Material hull: The face lookup needs the triangles sorted by owner cell "
                       "and face, as the extraction of the hull gives them.");
  const auto first = std::lower_bound(
    triangles_.begin(),
    triangles_.end(),
    std::pair{owner_cell, face},
    [](const HullTriangle& triangle, const std::pair<std::uint64_t, std::uint32_t>& key)
    { return std::tie(triangle.owner_cell, triangle.face) < std::tie(key.first, key.second); });
  std::vector<std::uint32_t> found;
  for (auto it = first;
       it != triangles_.end() and it->owner_cell == owner_cell and it->face == face;
       ++it)
  {
    const auto& v = it->vertices;
    const double distance = (ClosestPointOnTriangle(point, v[0], v[1], v[2]) - point).Norm();
    if (distance <= relative_tolerance * LongestEdge(*it))
      found.push_back(static_cast<std::uint32_t>(it - triangles_.begin()));
  }
  return SelectEndPointExclusions(point, found);
}

std::vector<std::uint32_t>
MaterialHull::SelectEndPointExclusions(const Vector3& point,
                                       const std::vector<std::uint32_t>& found) const
{
  // Only domain-boundary triangles are excluded. A triangle between two cells of one material,
  // which a hull of every face has, does not change the material and stays in the trace.
  std::vector<std::uint32_t> exclusions;
  for (const auto t : found)
  {
    const auto& triangle = triangles_[t];
    const bool on_boundary =
      triangle.back_material == GetExteriorIndex() or triangle.front_material == GetExteriorIndex();
    OpenSnInvalidArgumentIf(triangle.back_material != triangle.front_material and not on_boundary,
                            "Material hull: The point " + point.PrintStr() +
                              " lies on the interface between block IDs " +
                              std::to_string(block_ids_[triangle.back_material]) + " and " +
                              std::to_string(block_ids_[triangle.front_material]) +
                              ", so a segment that ends there has no defined end material.");
    if (on_boundary)
      exclusions.push_back(t);
  }
  return exclusions;
}

Vector3
ClosestPointOnTriangle(const Vector3& P, const Vector3& A, const Vector3& B, const Vector3& C)
{
  const Vector3 ab = B - A;
  const Vector3 ac = C - A;
  // The normal of a thin triangle loses most of its digits to cancellation; it is then computed
  // with exact products. This file is compiled without floating-point contraction, so that the
  // normal of a triangle of zero area is exactly zero.
  Vector3 normal = ab.Cross(ac);
  if (normal.NormSquare() < THIN_TRIANGLE_SINE_SQUARED * ab.NormSquare() * ac.NormSquare())
    normal = AccurateCross(ab, ac);
  if (normal.NormSquare() == 0.0)
  {
    // A triangle of zero area, where the divisions below can be 0 / 0, is a segment: its
    // longest edge, which holds the third vertex. Projecting on that edge avoids comparing
    // squared distances that round to the same value when the point is far away.
    const Vector3 bc = C - B;
    const Vector3 ca = A - C;
    if (ab.NormSquare() >= bc.NormSquare() and ab.NormSquare() >= ca.NormSquare())
      return ClosestPointOnSegment(P, A, B);
    if (bc.NormSquare() >= ca.NormSquare())
      return ClosestPointOnSegment(P, B, C);
    return ClosestPointOnSegment(P, C, A);
  }
  // The point projects into the triangle when it lies on the inner side of every edge, measured
  // with cross products that keep their relative accuracy on a thin triangle; the products of
  // dot products of the region test of Ericson cancel there.
  const Vector3 bc = C - B;
  const Vector3 ca = A - C;
  const double side_ab = normal.Dot(ab.Cross(P - A));
  const double side_bc = normal.Dot(bc.Cross(P - B));
  const double side_ca = normal.Dot(ca.Cross(P - C));
  const Vector3 projection = P - (normal.Dot(P - A) / normal.NormSquare()) * normal;
  if (side_ab >= 0.0 and side_bc >= 0.0 and side_ca >= 0.0)
    return projection;

  // Otherwise the closest point is on an edge that the point lies outside of. The edges are
  // compared by the distance of their closest point to the projection of the point on the plane:
  // the distance from the point adds the same part normal to the plane to each of them, which,
  // for a point far from the plane, rounds them to the same value.
  Vector3 closest;
  double closest_distance = std::numeric_limits<double>::infinity();
  const std::array<std::pair<Vector3, Vector3>, 3> edges = {
    std::pair{A, B}, std::pair{B, C}, std::pair{C, A}};
  const std::array<double, 3> sides = {side_ab, side_bc, side_ca};
  for (size_t e = 0; e < 3; ++e)
  {
    if (sides[e] >= 0.0)
      continue;
    const Vector3 candidate = ClosestPointOnSegment(P, edges[e].first, edges[e].second);
    const double distance = (candidate - projection).NormSquare();
    if (distance < closest_distance)
    {
      closest = candidate;
      closest_distance = distance;
    }
  }
  return closest;
}

} // namespace opensn
