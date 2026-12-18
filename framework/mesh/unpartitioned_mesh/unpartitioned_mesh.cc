// SPDX-FileCopyrightText: 2024 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#include "framework/mesh/unpartitioned_mesh/unpartitioned_mesh.h"
#include "framework/mesh/mesh/cell.h"
#include "framework/runtime.h"
#include "framework/logging/log.h"
#include "framework/utils/error.h"
#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <map>
#include <numeric>
#include <set>
#include <span>
#include <sstream>
#include <string>
#include <utility>
#include <vector>

namespace opensn
{

namespace
{

/**
 * A cell whose area or volume is at most this fraction of the magnitude of the terms summed to
 * compute it is zero to within rounding, and degenerate. It is about 4500 times the unit roundoff.
 */
constexpr double degenerate_measure_tolerance = 1.0e-12;

/// Returns the center of a face, the average of its vertices, relative to `origin`.
Vector3
FaceCenter(const UnpartitionedMesh::LightWeightFace& face,
           const std::vector<Vector3>& vertices,
           const Vector3& origin = Vector3())
{
  Vector3 center;
  for (const auto vid : face.vertex_ids)
    center += vertices[vid] - origin;
  return center / static_cast<double>(face.vertex_ids.size());
}

/**
 * Returns the area vector of a face of a polygon or polyhedron, oriented by the order of its
 * vertices. For a polygon, whose faces are edges in the x-y plane, it is the edge length times the
 * normal that points to the right of the edge. For a polyhedron, it is the sum of the area vectors
 * of the triangles that join each edge of the face to its center. The faces of a valid cell are
 * ordered so that this vector points out of the cell. The vertices are taken relative to `origin`,
 * which changes the vector only by rounding.
 */
Vector3
FaceAreaVector(const CellType cell_type,
               const UnpartitionedMesh::LightWeightFace& face,
               const std::vector<Vector3>& vertices,
               const Vector3& origin = Vector3())
{
  if (cell_type == CellType::POLYGON)
  {
    const auto& v0 = vertices[face.vertex_ids[0]];
    const auto& v1 = vertices[face.vertex_ids[1]];
    return (v1 - v0).Cross(Vector3(0.0, 0.0, 1.0));
  }

  const auto center = FaceCenter(face, vertices, origin);
  const size_t num_vertices = face.vertex_ids.size();
  Vector3 area;
  for (size_t i = 0; i < num_vertices; ++i)
  {
    const auto v0 = vertices[face.vertex_ids[i]] - origin;
    const auto v1 = vertices[face.vertex_ids[(i + 1) % num_vertices]] - origin;
    area += 0.5 * (v0 - center).Cross(v1 - center);
  }
  return area;
}

/// Signed area of a polygon or signed volume of a polyhedron, with the scale of its rounding error.
struct CellMeasure
{
  /**
   * Positive when the faces are ordered outward, negative when the cell is inverted, and zero when
   * it is degenerate.
   */
  double value = 0.0;
  /**
   * Sum of the magnitudes of the terms summed for the value. The rounding error of the value is
   * a small multiple of the unit roundoff times this scale. It is much smaller than the cube of
   * the longest edge for a needle-shaped cell, whose faces are thin.
   */
  double scale = 0.0;
};

/**
 * Returns the signed area of a polygon or the signed volume of a polyhedron, from the divergence
 * theorem over its faces. Concave cells are measured exactly.
 *
 * The faces are measured relative to a vertex of the cell. Far from the origin, absolute
 * coordinates round with errors much larger than the volume of a thin cell, while the difference
 * of two nearby coordinates is exact. The divergence theorem holds for any reference point, so the
 * vertex is also the point that the face arms start from. A cell without vertices has measure
 * zero.
 */
CellMeasure
SignedCellMeasure(const UnpartitionedMesh::LightWeightCell& cell,
                  const std::vector<Vector3>& vertices)
{
  const double dimension = cell.type == CellType::POLYGON ? 2.0 : 3.0;
  CellMeasure measure;
  if (cell.vertex_ids.empty())
    return measure;
  const Vector3& origin = vertices[cell.vertex_ids.front()];
  for (const auto& face : cell.faces)
  {
    const Vector3 arm = FaceCenter(face, vertices, origin);
    const Vector3 area = FaceAreaVector(cell.type, face, vertices, origin);
    measure.value += arm.Dot(area);
    measure.scale += arm.Norm() * area.Norm();
  }
  measure.value /= dimension;
  measure.scale /= dimension;
  return measure;
}

/**
 * Two faces closer than this fraction of the mesh's bounding-box diagonal, in their plane offset
 * and in their overlap, coincide. Vertex coordinates written with 10 to 12 digits round to well
 * below it.
 */
constexpr double coincidence_tolerance = 1.0e-8;

/// Faces of the mesh that overlap a face of another cell without sharing its vertices.
struct HangingFaces
{
  size_t count = 0;
  uint64_t first_cell = 0;
  Vector3 first_center;
};

/// A point of a plane, in the coordinates of a basis of the plane.
using PlanePoint = std::array<double, 2>;

/// Twice the signed area of the triangle (o, a, b), positive when it is counterclockwise.
double
TwiceSignedArea(const PlanePoint& o, const PlanePoint& a, const PlanePoint& b)
{
  return (a[0] - o[0]) * (b[1] - o[1]) - (a[1] - o[1]) * (b[0] - o[0]);
}

/**
 * The part of a polygon inside a counterclockwise convex polygon. A polygon that is not convex can
 * come out with edges of zero width along the boundary of the convex one, which enclose no area.
 */
std::vector<PlanePoint>
ClipToConvex(std::vector<PlanePoint> polygon, std::span<const PlanePoint> convex)
{
  std::vector<PlanePoint> clipped;
  for (size_t e = 0; e < convex.size() and not polygon.empty(); ++e)
  {
    // Keep the part of the polygon to the left of this edge of the convex polygon.
    const auto& p = convex[e];
    const auto& q = convex[(e + 1) % convex.size()];
    clipped.clear();
    for (size_t i = 0; i < polygon.size(); ++i)
    {
      const auto& c = polygon[i];
      const auto& n = polygon[(i + 1) % polygon.size()];
      const double dc = TwiceSignedArea(p, q, c);
      const double dn = TwiceSignedArea(p, q, n);
      if (dc >= 0.0)
        clipped.push_back(c);
      if ((dc >= 0.0) != (dn >= 0.0))
      {
        const double s = dc / (dc - dn);
        clipped.push_back({c[0] + s * (n[0] - c[0]), c[1] + s * (n[1] - c[1])});
      }
    }
    polygon.swap(clipped);
  }
  return polygon;
}

/// Signed area of a polygon, positive when it is counterclockwise.
double
SignedArea(const std::vector<PlanePoint>& polygon)
{
  double area = 0.0;
  for (size_t i = 1; i + 1 < polygon.size(); ++i)
    area += 0.5 * TwiceSignedArea(polygon[0], polygon[i], polygon[i + 1]);
  return area;
}

/**
 * Area of the intersection of two simple polygons of the plane, convex or not, in either
 * orientation. The triangles that join the origin to each edge of a simple polygon, each signed by
 * its orientation, sum to plus or minus the indicator function of the polygon everywhere except on
 * a set of zero area. The intersection area is therefore the magnitude of the signed sum of the
 * areas of the intersections of these triangles, which are convex.
 */
double
PolygonIntersectionArea(const std::vector<PlanePoint>& a, const std::vector<PlanePoint>& b)
{
  if (a.empty() or b.empty())
    return 0.0;
  // A vertex of the polygons, so that the triangles and their rounding errors are no larger than
  // the polygons.
  const PlanePoint origin = a.front();
  // The triangles of a polygon made counterclockwise, with the sign of their orientation.
  const auto Triangles = [&origin](const std::vector<PlanePoint>& polygon)
  {
    std::vector<std::pair<std::array<PlanePoint, 3>, double>> triangles;
    for (size_t i = 0; i < polygon.size(); ++i)
    {
      std::array<PlanePoint, 3> triangle = {origin, polygon[i], polygon[(i + 1) % polygon.size()]};
      const double twice_area = TwiceSignedArea(triangle[0], triangle[1], triangle[2]);
      if (twice_area == 0.0)
        continue;
      if (twice_area < 0.0)
        std::swap(triangle[1], triangle[2]);
      triangles.emplace_back(triangle, twice_area > 0.0 ? 1.0 : -1.0);
    }
    return triangles;
  };
  const auto triangles_b = Triangles(b);
  double area = 0.0;
  for (const auto& [triangle_a, sign_a] : Triangles(a))
    for (const auto& [triangle_b, sign_b] : triangles_b)
      area += sign_a * sign_b *
              SignedArea(ClipToConvex({triangle_a.begin(), triangle_a.end()}, triangle_b));
  return std::fabs(area);
}

/// The lowest and highest coordinates of the points of a polygon of the plane.
std::array<PlanePoint, 2>
PolygonBounds(const std::vector<PlanePoint>& polygon)
{
  std::array<PlanePoint, 2> bounds = {polygon.front(), polygon.front()};
  for (const auto& p : polygon)
    for (int i = 0; i < 2; ++i)
    {
      bounds[0][i] = std::min(bounds[0][i], p[i]);
      bounds[1][i] = std::max(bounds[1][i], p[i]);
    }
  return bounds;
}

/**
 * Finds the faces without a neighbor that overlap, with positive length or area, a face without a
 * neighbor of another cell lying in the same line or plane and facing the other way. In a
 * conforming mesh two such faces are the same face and are connected. When the vertices of one
 * cell lie inside an edge or face of its neighbor (a hanging node or T-junction), the two faces
 * are not equal, stay unconnected, and would become boundaries inside the domain.
 */
HangingFaces
FindHangingFaces(const std::vector<std::shared_ptr<UnpartitionedMesh::LightWeightCell>>& cells,
                 const std::vector<Vector3>& vertices)
{
  HangingFaces result;
  if (vertices.empty())
    return result;
  Vector3 low = vertices.front();
  Vector3 high = vertices.front();
  for (const auto& v : vertices)
  {
    low = Vector3(std::min(low.x, v.x), std::min(low.y, v.y), std::min(low.z, v.z));
    high = Vector3(std::max(high.x, v.x), std::max(high.y, v.y), std::max(high.z, v.z));
  }
  const double tolerance = coincidence_tolerance * (high - low).Norm();
  if (not(tolerance > 0.0))
    return result;

  // Unconnected faces, with their bounding boxes widened by the tolerance. The normal is computed
  // relative to the first vertex of the face, so that it keeps its accuracy far from the origin.
  struct Face
  {
    uint64_t cell = 0;
    const UnpartitionedMesh::LightWeightFace* face = nullptr;
    bool is_polygon = false;
    Vector3 center;
    Vector3 normal;
    Vector3 low;
    Vector3 high;
  };
  std::vector<Face> faces;
  for (uint64_t c = 0; c < cells.size(); ++c)
  {
    const auto& cell = *cells[c];
    if (cell.type != CellType::POLYGON and cell.type != CellType::POLYHEDRON)
      continue;
    for (const auto& face : cell.faces)
    {
      if (face.has_neighbor)
        continue;
      const Vector3 area =
        FaceAreaVector(cell.type, face, vertices, vertices[face.vertex_ids.front()]);
      const double magnitude = area.Norm();
      if (not(magnitude > 0.0))
        continue;
      Vector3 face_low = vertices[face.vertex_ids.front()];
      Vector3 face_high = face_low;
      for (const auto vid : face.vertex_ids)
      {
        const auto& v = vertices[vid];
        face_low =
          Vector3(std::min(face_low.x, v.x), std::min(face_low.y, v.y), std::min(face_low.z, v.z));
        face_high = Vector3(
          std::max(face_high.x, v.x), std::max(face_high.y, v.y), std::max(face_high.z, v.z));
      }
      const Vector3 widening(tolerance, tolerance, tolerance);
      faces.push_back({c,
                       &face,
                       cell.type == CellType::POLYGON,
                       FaceCenter(face, vertices),
                       area / magnitude,
                       face_low - widening,
                       face_high + widening});
    }
  }

  // Two faces facing opposite ways that overlap in more than the tolerance, and are no further
  // apart than the tolerance anywhere in their overlap. Each face is taken as a plane, the plane
  // through its center normal to its area vector, which a warped face fits on average. Positions
  // are taken relative to a vertex of the first face, so that they keep their accuracy far from
  // the origin.
  const auto Overlap = [&](const Face& a, const Face& b)
  {
    const double cosine = a.normal.Dot(b.normal);
    if (not(cosine < 0.0))
      return false;
    const Vector3& origin = vertices[a.face->vertex_ids.front()];
    // A basis of the plane. For a polygon's edge, which lies in the x-y plane, the edge direction.
    Vector3 t1 = a.normal.Cross(Vector3(0.0, 0.0, 1.0));
    if (t1.Norm() < 0.5)
      t1 = a.normal.Cross(Vector3(1.0, 0.0, 0.0));
    t1 = t1 / t1.Norm();
    const Vector3 t2 = a.normal.Cross(t1);
    const auto Project = [&](const Face& f)
    {
      std::vector<PlanePoint> points;
      for (const auto vid : f.face->vertex_ids)
      {
        const Vector3 d = vertices[vid] - origin;
        points.push_back({d.Dot(t1), d.Dot(t2)});
      }
      return points;
    };
    // The distance along the normal of the first face from its plane to the plane of the second,
    // at a point of the first plane, times the cosine of the angle between the normals. It is
    // affine, so its largest magnitude over a polygon is at a vertex.
    const double height_a = a.normal.Dot(FaceCenter(*a.face, vertices, origin));
    const double offset_b = b.normal.Dot(FaceCenter(*b.face, vertices, origin)) - height_a * cosine;
    const PlanePoint slope_b = {b.normal.Dot(t1), b.normal.Dot(t2)};
    const auto WithinTolerance = [&](const std::vector<PlanePoint>& polygon)
    {
      return std::ranges::all_of(polygon,
                                 [&](const PlanePoint& p)
                                 {
                                   return std::fabs(offset_b - slope_b[0] * p[0] -
                                                    slope_b[1] * p[1]) <=
                                          tolerance * std::fabs(cosine);
                                 });
    };
    const auto pa = Project(a);
    const auto pb = Project(b);
    if (a.is_polygon)
    {
      // Edges: overlapping intervals along the edge direction.
      const double a0 = std::min(pa[0][0], pa[1][0]);
      const double a1 = std::max(pa[0][0], pa[1][0]);
      const double b0 = std::min(pb[0][0], pb[1][0]);
      const double b1 = std::max(pb[0][0], pb[1][0]);
      const double low = std::max(a0, b0);
      const double high = std::min(a1, b1);
      return high - low > tolerance and WithinTolerance({{low, 0.0}, {high, 0.0}});
    }
    // Polygons, convex or not. Their intersection lies in the overlap of their bounding boxes, so
    // an intersection area above the tolerance times the diagonal of that overlap means an
    // intersection wider than the tolerance. Both are clipped to the overlap first, which keeps the
    // rounding error of the area in proportion to the overlap. Faces that only touch along an edge
    // or at a point intersect in zero area. The intersection also lies in each clipped polygon, so
    // the planes are within the tolerance over it when they are within it over either polygon.
    const auto bounds_a = PolygonBounds(pa);
    const auto bounds_b = PolygonBounds(pb);
    const PlanePoint low = {std::max(bounds_a[0][0], bounds_b[0][0]),
                            std::max(bounds_a[0][1], bounds_b[0][1])};
    const PlanePoint high = {std::min(bounds_a[1][0], bounds_b[1][0]),
                             std::min(bounds_a[1][1], bounds_b[1][1])};
    if (high[0] <= low[0] or high[1] <= low[1])
      return false;
    const std::array<PlanePoint, 4> overlap = {
      low, PlanePoint{high[0], low[1]}, high, PlanePoint{low[0], high[1]}};
    const auto clipped_a = ClipToConvex(pa, overlap);
    const auto clipped_b = ClipToConvex(pb, overlap);
    if (not WithinTolerance(clipped_a) and not WithinTolerance(clipped_b))
      return false;
    return PolygonIntersectionArea(clipped_a, clipped_b) >
           tolerance * std::hypot(high[0] - low[0], high[1] - low[1]);
  };
  const auto BoxesMeet =
    [](const Vector3& low_a, const Vector3& high_a, const Vector3& low_b, const Vector3& high_b)
  {
    return low_a.x <= high_b.x and low_b.x <= high_a.x and low_a.y <= high_b.y and
           low_b.y <= high_a.y and low_a.z <= high_b.z and low_b.z <= high_a.z;
  };

  // A bounding-volume hierarchy of the faces. Each node holds a range of `order` and the bounding
  // box of those faces. A node with more than a few faces has two children, which split its range
  // at the median of the face centers along the longest side of their bounding box.
  struct Node
  {
    Vector3 low;
    Vector3 high;
    size_t begin = 0;
    size_t end = 0;
    // The index of the first of the two children, or 0 for a leaf.
    size_t children = 0;
  };
  constexpr size_t leaf_size = 8;
  std::vector<size_t> order(faces.size());
  std::iota(order.begin(), order.end(), size_t{0});
  std::vector<Node> nodes;
  if (not faces.empty())
    nodes.push_back({Vector3(), Vector3(), 0, faces.size(), 0});
  for (size_t n = 0; n < nodes.size(); ++n)
  {
    const size_t begin = nodes[n].begin;
    const size_t end = nodes[n].end;
    Vector3 low = faces[order[begin]].low;
    Vector3 high = faces[order[begin]].high;
    Vector3 center_low = faces[order[begin]].center;
    Vector3 center_high = center_low;
    for (size_t k = begin; k < end; ++k)
    {
      const auto& f = faces[order[k]];
      low = Vector3(std::min(low.x, f.low.x), std::min(low.y, f.low.y), std::min(low.z, f.low.z));
      high =
        Vector3(std::max(high.x, f.high.x), std::max(high.y, f.high.y), std::max(high.z, f.high.z));
      center_low = Vector3(std::min(center_low.x, f.center.x),
                           std::min(center_low.y, f.center.y),
                           std::min(center_low.z, f.center.z));
      center_high = Vector3(std::max(center_high.x, f.center.x),
                            std::max(center_high.y, f.center.y),
                            std::max(center_high.z, f.center.z));
    }
    nodes[n].low = low;
    nodes[n].high = high;
    if (end - begin <= leaf_size)
      continue;
    const Vector3 extent = center_high - center_low;
    const size_t axis = extent.x >= extent.y and extent.x >= extent.z ? 0
                        : extent.y >= extent.z                        ? 1
                                                                      : 2;
    const size_t middle = begin + (end - begin) / 2;
    std::nth_element(order.begin() + static_cast<std::ptrdiff_t>(begin),
                     order.begin() + static_cast<std::ptrdiff_t>(middle),
                     order.begin() + static_cast<std::ptrdiff_t>(end),
                     [&faces, axis](const size_t i, const size_t j)
                     { return faces[i].center[axis] < faces[j].center[axis]; });
    nodes[n].children = nodes.size();
    nodes.push_back({Vector3(), Vector3(), begin, middle, 0});
    nodes.push_back({Vector3(), Vector3(), middle, end, 0});
  }

  // Each face against the faces of other cells whose widened bounding boxes meet its own.
  std::vector<size_t> stack;
  for (const auto& a : faces)
  {
    bool hanging = false;
    if (not nodes.empty())
      stack.assign(1, 0);
    while (not stack.empty() and not hanging)
    {
      const Node& node = nodes[stack.back()];
      stack.pop_back();
      if (not BoxesMeet(a.low, a.high, node.low, node.high))
        continue;
      if (node.children != 0)
      {
        stack.push_back(node.children);
        stack.push_back(node.children + 1);
        continue;
      }
      for (size_t k = node.begin; k < node.end and not hanging; ++k)
      {
        const auto& b = faces[order[k]];
        hanging = b.cell != a.cell and BoxesMeet(a.low, a.high, b.low, b.high) and Overlap(a, b);
      }
    }
    stack.clear();
    if (not hanging)
      continue;
    if (result.count == 0)
    {
      result.first_cell = a.cell;
      result.first_center = a.center;
    }
    ++result.count;
  }
  return result;
}

} // namespace

UnpartitionedMesh::UnpartitionedMesh()
  : dim_(0), coord_sys_(CoordinateSystemType::CARTESIAN), mesh_type_(UNSTRUCTURED), extruded_(false)
{
}

UnpartitionedMesh::~UnpartitionedMesh()
{
  log.Log0Verbose1() << "Unpartitioned Mesh destructor called";
}

void
UnpartitionedMesh::ComputeBoundingBox()
{
  for (size_t p = 0; p < vertices_.size(); ++p)
  {
    const auto& vertex = vertices_[p];
    if (p == 0)
      bound_box_ = {vertex.x, vertex.x, vertex.y, vertex.y, vertex.z, vertex.z};
    else
    {
      bound_box_.xmin = std::min(bound_box_.xmin, vertex.x);
      bound_box_.xmax = std::max(bound_box_.xmax, vertex.x);
      bound_box_.ymin = std::min(bound_box_.ymin, vertex.y);
      bound_box_.ymax = std::max(bound_box_.ymax, vertex.y);
      bound_box_.zmin = std::min(bound_box_.zmin, vertex.z);
      bound_box_.zmax = std::max(bound_box_.zmax, vertex.z);
    }
  }
}

void
UnpartitionedMesh::ComputeCentroids()
{
  log.Log0Verbose1() << "Computing cell-centroids";
  for (auto& cell : raw_cells_)
  {
    cell->centroid = Vector3(0.0, 0.0, 0.0);
    for (auto vid : cell->vertex_ids)
      cell->centroid += vertices_[vid];

    cell->centroid = cell->centroid / static_cast<double>(cell->vertex_ids.size());
  }
  log.Log0Verbose1() << "Done computing cell-centroids";
}

void
UnpartitionedMesh::Scale(const double factor)
{
  OpenSnInvalidArgumentIf(not std::isfinite(factor) or factor <= 0.0,
                          "Mesh scale factor must be positive and finite.");
  for (auto& vertex : vertices_)
    vertex *= factor;
  for (auto& cell : raw_cells_)
    cell->centroid *= factor;
  for (auto& cell : raw_boundary_cells_)
    cell->centroid *= factor;
  bound_box_.xmin *= factor;
  bound_box_.xmax *= factor;
  bound_box_.ymin *= factor;
  bound_box_.ymax *= factor;
  bound_box_.zmin *= factor;
  bound_box_.zmax *= factor;
}

void
UnpartitionedMesh::CheckQuality()
{
  log.Log0Verbose1() << "Checking cell-center-to-face orientations";
  const Vector3 khat(0.0, 0.0, 1.0);
  size_t num_negative_volume_elements = 0;
  for (size_t cell_index = 0; cell_index < raw_cells_.size(); ++cell_index)
  {
    const auto& cell = raw_cells_[cell_index];
    if (cell->type == CellType::POLYGON)
    {
      // Form triangles
      size_t num_verts = cell->vertex_ids.size();
      for (size_t v = 0; v < num_verts; ++v)
      {
        size_t vp1 = (v < (num_verts - 1)) ? v + 1 : 0;

        const auto& v0 = vertices_[cell->vertex_ids[v]];
        const auto& v1 = vertices_[cell->vertex_ids[vp1]];

        auto E01 = v1 - v0;
        auto n = E01.Cross(khat).Normalized();

        if (n.Dot(v0 - cell->centroid) < 0.0)
          ++num_negative_volume_elements;
      } // for v
    }
    else if (cell->type == CellType::POLYHEDRON)
    {
      for (size_t f = 0; f < cell->faces.size(); ++f)
      {
        const auto& face = cell->faces[f];
        if (face.vertex_ids.size() < 2)
          throw std::logic_error("Face " + std::to_string(f) + " of polyhedral cell " +
                                 std::to_string(cell_index) +
                                 " has fewer than 2 vertices, so its normal cannot be computed.");

        // Compute centroid
        Vector3 face_centroid;
        for (uint64_t vid : face.vertex_ids)
          face_centroid += vertices_[vid];
        face_centroid /= static_cast<double>(face.vertex_ids.size());

        // Form tets for each face edge
        size_t num_face_verts = face.vertex_ids.size();
        for (size_t fv = 0; fv < face.vertex_ids.size(); ++fv)
        {
          size_t fvp1 = (fv < (num_face_verts - 1)) ? fv + 1 : 0;

          const auto& fv1 = vertices_[face.vertex_ids[fv]];
          const auto& fv2 = vertices_[face.vertex_ids[fvp1]];

          auto E0 = fv1 - face_centroid;
          auto E1 = fv2 - face_centroid;
          auto n = E0.Cross(E1).Normalized();

          if (n.Dot(fv1 - cell->centroid) < 0.0)
            ++num_negative_volume_elements;
        }
      } // for face
    } // if polyhedron
  } // for cell in raw_cells

  log.Log0Verbose1() << "Checking face sizes";
  size_t cell_id = 0;
  for (const auto& cell : raw_cells_)
  {
    if (cell->type == CellType::POLYGON)
    {
      size_t f = 0;
      for (const auto& face : cell->faces)
      {
        const auto& v0 = vertices_.at(face.vertex_ids[0]);
        const auto& v1 = vertices_.at(face.vertex_ids[1]);
        OpenSnLogicalErrorIf((v1 - v0).Norm() < 1.0e-12,
                             "Cell " + std::to_string(cell_id) +
                               " (centroid=" + cell->centroid.PrintStr() + ") face " +
                               std::to_string(f) + ": Face has length < 1.0e-12.");
        ++f;
      }
    } // if polygon
    if (cell->type == CellType::POLYHEDRON)
    {
      size_t f = 0;
      for (const auto& face : cell->faces)
      {
        size_t num_face_verts = face.vertex_ids.size();
        for (size_t s = 0; s < face.vertex_ids.size(); ++s)
        {
          size_t fvp1 = (s < (num_face_verts - 1)) ? s + 1 : 0;

          const auto& v0 = vertices_.at(face.vertex_ids[s]);
          const auto& v1 = vertices_.at(face.vertex_ids[fvp1]);

          OpenSnLogicalErrorIf((v1 - v0).Norm() < 1.0e-12,
                               "Cell " + std::to_string(cell_id) + " (centroid=" +
                                 cell->centroid.PrintStr() + ") face " + std::to_string(f) +
                                 " side " + std::to_string(s) + ": Side has length < 1.0e-12.");
        }

        ++f;
      }
    } // if polyhedron
    ++cell_id;
  } // for cell in raw_cells

  if (num_negative_volume_elements > 0)
    log.LogAllWarning() << "Cell quality checks detected " << num_negative_volume_elements
                        << " negative volume sub-elements (sub-triangle or sub-tetrahedron)."
                        << " This issue could result in incorrect quantities"
                        << " under some circumstances.";
  log.Log() << "Done checking cell-center-to-face orientations";

  // An inverted cell has its faces ordered inward, so its face normals point into it. A degenerate
  // cell has no volume. Neither can be transported through.
  log.Log0Verbose1() << "Checking cell volumes";
  size_t num_inverted = 0;
  size_t num_degenerate = 0;
  size_t first_bad_cell = 0;
  double first_bad_measure = 0.0;
  for (size_t c = 0; c < raw_cells_.size(); ++c)
  {
    const auto& cell = *raw_cells_[c];
    if (cell.type != CellType::POLYGON and cell.type != CellType::POLYHEDRON)
      continue;
    const auto [measure, scale] = SignedCellMeasure(cell, vertices_);
    OpenSnLogicalErrorIf(
      not std::isfinite(measure) or not std::isfinite(scale),
      "Cell " + std::to_string(c) +
        " has a nonfinite volume or volume scale. Check mesh geometry and scale.");
    const bool degenerate = std::fabs(measure) <= degenerate_measure_tolerance * scale;
    if (not degenerate and measure > 0.0)
      continue;
    if (num_inverted + num_degenerate == 0)
    {
      first_bad_cell = c;
      first_bad_measure = measure;
    }
    if (degenerate)
      ++num_degenerate;
    else
      ++num_inverted;
  }
  if (num_inverted + num_degenerate > 0)
  {
    std::ostringstream message;
    message << "The mesh has " << num_inverted << " inverted cells and " << num_degenerate
            << " cells of zero volume. The first is cell " << first_bad_cell << " at centroid "
            << raw_cells_[first_bad_cell]->centroid.PrintStr() << ", with volume "
            << std::scientific << first_bad_measure
            << ". A cell is inverted when its faces are ordered inward, for example a polygon "
               "whose vertices are ordered clockwise.";
    OpenSnLogicalError(message.str());
  }
}

uint64_t
UnpartitionedMesh::MakeBoundaryID(const std::string& boundary_name)
{
  if (boundary_id_map_.empty())
    return 0;

  for (const auto& [id, name] : boundary_id_map_)
    if (boundary_name == name)
      return id;

  uint64_t max_id = 0;
  for (const auto& [id, name] : boundary_id_map_)
    max_id = std::max(id, max_id);

  return max_id + 1;
}

void
UnpartitionedMesh::AddBoundary(uint64_t id, const std::string& name)
{
  boundary_id_map_[id] = name;
  boundary_name_map_[name] = id;
}

void
UnpartitionedMesh::SetOrthoAttributes(size_t nx, size_t ny, size_t nz)
{
  mesh_type_ = ORTHOGONAL;
  ortho_attrs_.Nx = nx;
  ortho_attrs_.Ny = ny;
  ortho_attrs_.Nz = nz;
}

void
UnpartitionedMesh::BuildInteriorFaceTags()
{
  const auto SortedKey = [](std::vector<uint64_t> vertex_ids)
  {
    std::sort(vertex_ids.begin(), vertex_ids.end());
    return vertex_ids;
  };

  // A face can carry one element per physical group, as MSH 2.2 files list them. The first element
  // of a face in file order is kept, as the MSH 4.1 readers keep the first physical group of an
  // entity, and the faces that other groups also list are counted for a warning.
  std::map<std::vector<uint64_t>, const LightWeightCell*> boundary_cells;
  std::set<std::vector<uint64_t>> multi_group_keys;
  for (const auto& boundary_cell : raw_boundary_cells_)
  {
    auto key = SortedKey(boundary_cell->vertex_ids);
    const auto [it, inserted] = boundary_cells.try_emplace(key, boundary_cell.get());
    if (not inserted and it->second->block_id != boundary_cell->block_id)
      multi_group_keys.insert(std::move(key));
  }

  interior_face_tags_.clear();
  if (boundary_cells.empty())
    return;
  size_t num_multi_group_faces = 0;
  for (const auto& cell : raw_cells_)
    for (const auto& face : cell->faces)
    {
      if (not face.has_neighbor)
        continue;
      auto key = SortedKey(face.vertex_ids);
      const auto it = boundary_cells.find(key);
      if (it == boundary_cells.end())
        continue;
      const bool multi_group = multi_group_keys.count(key) > 0;
      // Each interior face is visited from both of its cells; count it once.
      if (interior_face_tags_
            .try_emplace(std::move(key),
                         InteriorFaceTag{it->second->block_id, it->second->vertex_ids})
            .second and
          multi_group)
        ++num_multi_group_faces;
    }
  if (num_multi_group_faces > 0)
    log.Log0Warning() << num_multi_group_faces
                      << " interior faces belong to more than one physical group. Only the first "
                         "physical group of each face in the mesh file is kept, so the faces are "
                         "missing from the other groups.";
}

void
UnpartitionedMesh::BuildMeshConnectivity()
{
  const size_t num_raw_cells = raw_cells_.size();
  const size_t num_raw_vertices = vertices_.size();

  // Reset all cell neighbors
  int num_bndry_faces = 0;
  for (auto& cell : raw_cells_)
    for (auto& face : cell->faces)
      if (not face.has_neighbor)
        ++num_bndry_faces;

  log.Log0Verbose1() << "Number of unconnected faces before connectivity: " << num_bndry_faces;

  log.Log() << "Establishing cell connectivity";

  // Establish internal connectivity
  // Populate vertex subscriptions to internal cells
  vertex_cell_subscriptions_.resize(num_raw_vertices);
  {
    uint64_t cur_cell_id = 0;
    for (const auto& cell : raw_cells_)
    {
      for (auto vid : cell->vertex_ids)
        vertex_cell_subscriptions_.at(vid).insert(cur_cell_id);
      ++cur_cell_id;
    }
  }

  log.Log() << "Vertex cell subscriptions complete";

  // Process raw cells. The two cells of an interior face must lie on opposite sides of it, so their
  // copies of the face have opposite area vectors. When they have the same direction, the cells lie
  // on the same side and overlap: the mesh is folded.
  //
  // A face must also belong to at most two cells. Cells are processed in order of ID and their
  // candidate neighbors are searched in order of ID, so the cell with the lowest ID among those
  // sharing a face connects it first. Every later cell with the same face then finds that copy
  // already connected before any other unconnected copy, whether or not the cells after it pair up
  // among themselves.
  // Copies of each folded face, which are disconnected again before the error is raised.
  std::vector<std::pair<LightWeightFace*, LightWeightFace*>> folded_faces;
  uint64_t first_folded_cell = 0;
  uint64_t first_folded_neighbor = 0;
  Vector3 first_folded_center;
  size_t num_shared_faces = 0;
  uint64_t first_shared_cell = 0;
  Vector3 first_shared_center;
  {
    uint64_t aux_counter = 0;
    uint64_t cur_cell_id = 0;
    for (auto& cell : raw_cells_)
    {
      for (auto& cur_cell_face : cell->faces)
      {
        if (cur_cell_face.has_neighbor)
          continue;
        const std::set<uint64_t> cfvids(cur_cell_face.vertex_ids.begin(),
                                        cur_cell_face.vertex_ids.end());

        std::set<size_t> cells_to_search;
        for (uint64_t vid : cfvids)
          for (uint64_t cell_id : vertex_cell_subscriptions_.at(vid))
            if (cell_id != cur_cell_id)
              cells_to_search.insert(cell_id);

        for (uint64_t adj_cell_id : cells_to_search)
        {
          auto adj_cell = raw_cells_.at(adj_cell_id);

          for (auto& adj_cell_face : adj_cell->faces)
          {
            // Every vertex of an equal face is a vertex of the current face. Testing that first
            // rejects most faces without building their vertex sets.
            const auto& adj_vids = adj_cell_face.vertex_ids;
            if (not std::all_of(adj_vids.begin(),
                                adj_vids.end(),
                                [&cfvids](const uint64_t vid) { return cfvids.contains(vid); }))
              continue;
            const std::set<uint64_t> afvids(adj_vids.begin(), adj_vids.end());
            if (cfvids != afvids)
              continue;

            // The face already connects two other cells.
            if (adj_cell_face.has_neighbor)
            {
              if (num_shared_faces == 0)
              {
                first_shared_cell = cur_cell_id;
                first_shared_center = FaceCenter(cur_cell_face, vertices_);
              }
              ++num_shared_faces;
              goto face_neighbor_found;
            }

            cur_cell_face.neighbor = adj_cell_id;
            adj_cell_face.neighbor = cur_cell_id;

            cur_cell_face.has_neighbor = true;
            adj_cell_face.has_neighbor = true;

            if ((cell->type == CellType::POLYGON or cell->type == CellType::POLYHEDRON) and
                FaceAreaVector(cell->type, cur_cell_face, vertices_)
                    .Dot(FaceAreaVector(adj_cell->type, adj_cell_face, vertices_)) >= 0.0)
            {
              if (folded_faces.empty())
              {
                first_folded_cell = cur_cell_id;
                first_folded_neighbor = adj_cell_id;
                first_folded_center = FaceCenter(cur_cell_face, vertices_);
              }
              folded_faces.emplace_back(&cur_cell_face, &adj_cell_face);
            }

            goto face_neighbor_found;
          } // for adjacent cell face
        }
      face_neighbor_found:;
      } // for face

      ++cur_cell_id;
      const double fraction_complete =
        static_cast<double>(cur_cell_id) / static_cast<double>(num_raw_cells);
      if (fraction_complete >= static_cast<double>(aux_counter + 1) * 0.1)
      {
        log.Log() << "Surpassing cell " << cur_cell_id << " of " << num_raw_cells << " ("
                  << (aux_counter + 1) * 10 << "%)";
        ++aux_counter;
      }
    } // for cell
  }

  if (not folded_faces.empty())
  {
    // Connected faces are skipped when the connectivity is built again, so a folded pair left
    // connected would then be accepted. Faces of more than two cells need no reset, because their
    // extra copies were never connected.
    for (const auto& [face, adj_face] : folded_faces)
      for (auto* folded_face : {face, adj_face})
      {
        folded_face->has_neighbor = false;
        folded_face->neighbor = LightWeightFace().neighbor;
      }
    OpenSnLogicalError(
      "The mesh is folded: " + std::to_string(folded_faces.size()) +
      " interior faces have both of their cells on the same side, so the cells overlap. The first "
      "is the face between cells " +
      std::to_string(first_folded_cell) + " and " + std::to_string(first_folded_neighbor) + " at " +
      first_folded_center.PrintStr() + ".");
  }

  if (num_shared_faces > 0)
    OpenSnLogicalError("The mesh is not conforming: " + std::to_string(num_shared_faces) +
                       " cell faces coincide with a face that two other cells already share. The "
                       "first is a face of cell " +
                       std::to_string(first_shared_cell) + " at " + first_shared_center.PrintStr() +
                       ".");

  if (const auto hanging = FindHangingFaces(raw_cells_, vertices_); hanging.count > 0)
    OpenSnLogicalError(
      "The mesh is not conforming: " + std::to_string(hanging.count) +
      " cell faces overlap a face of another cell without sharing its vertices (a hanging node "
      "or T-junction). The two cells are then not connected, and both faces would become "
      "boundaries inside the domain. The first is a face of cell " +
      std::to_string(hanging.first_cell) + " at " + hanging.first_center.PrintStr() + ".");

  log.Log() << "Establishing cell boundary connectivity";

  // Establish boundary connectivity
  // Make list of internal cells on the boundary
  std::vector<std::shared_ptr<LightWeightCell>> internal_cells_on_boundary;
  for (auto& cell : raw_cells_)
  {
    bool cell_on_boundary = false;
    for (auto& face : cell->faces)
      if (not face.has_neighbor)
      {
        cell_on_boundary = true;
        break;
      }

    if (cell_on_boundary)
      internal_cells_on_boundary.push_back(cell);
  }

  // Populate vertex subscriptions to boundary cells
  std::vector<std::set<uint64_t>> vertex_bndry_cell_subscriptions(vertices_.size());
  {
    uint64_t cur_cell_id = 0;
    for (auto& cell : raw_boundary_cells_)
    {
      for (auto vid : cell->vertex_ids)
        vertex_bndry_cell_subscriptions.at(vid).insert(cur_cell_id);
      ++cur_cell_id;
    }
  }

  // Process boundary cells
  for (auto& cell : internal_cells_on_boundary)
    for (auto& face : cell->faces)
    {
      if (face.has_neighbor)
        continue;
      std::set<uint64_t> cfvids(face.vertex_ids.begin(), face.vertex_ids.end());

      std::set<size_t> cells_to_search;
      for (uint64_t vid : face.vertex_ids)
        for (uint64_t cell_id : vertex_bndry_cell_subscriptions[vid])
          cells_to_search.insert(cell_id);

      for (uint64_t adj_cell_id : cells_to_search)
      {
        auto& adj_cell = raw_boundary_cells_[adj_cell_id];

        std::set<uint64_t> afvids(adj_cell->vertex_ids.begin(), adj_cell->vertex_ids.end());

        if (cfvids == afvids)
        {
          face.neighbor = adj_cell_id;
          break;
        }
      } // for adj_cell_id
    } // for face

  num_bndry_faces = 0;
  for (const auto& cell : raw_cells_)
    for (auto& face : cell->faces)
      if (not face.has_neighbor)
        ++num_bndry_faces;

  log.Log0Verbose1() << "Number of boundary faces "
                        "after connectivity: "
                     << num_bndry_faces;

  log.Log() << "Done establishing cell connectivity";
}

} // namespace opensn
