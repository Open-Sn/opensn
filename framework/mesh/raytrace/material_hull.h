// SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#pragma once

#include "framework/data_types/vector3.h"
#include <array>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <memory>
#include <vector>

namespace opensn
{

class Mesh;

/**
 * Triangle of a material hull.
 *
 * The normal (v1 - v0) x (v2 - v0) points from the back material to the front material. The
 * materials are indices into MaterialHull::GetBlockIDs(); the index
 * MaterialHull::GetExteriorIndex() denotes the exterior of the mesh.
 */
struct HullTriangle
{
  /// Vertices v0, v1 and v2, ordered so that the normal points to the front material.
  std::array<Vector3, 3> vertices;
  /// Material on the side the normal points away from, which is the material of the owner cell.
  std::uint32_t back_material = 0;
  /// Material on the side the normal points to.
  std::uint32_t front_material = 0;
  /// Boundary id of a domain-boundary face, MaterialHull::NO_BOUNDARY otherwise.
  std::uint64_t boundary_id = std::numeric_limits<std::uint64_t>::max();
  /// Global id of the cell that emitted the triangle.
  std::uint64_t owner_cell = 0;
  /// Face index in the owner cell.
  std::uint32_t face = 0;
  /// Index of the side triangle in the face; 0 for a face with three vertices, kept whole.
  std::uint32_t side = 0;
};

/**
 * Surfaces of a mesh across which the material changes.
 *
 * Cross sections are constant in a material, so the optical depth along a segment depends only
 * on where the segment crosses a material interface or the domain boundary. The hull holds these
 * surfaces as triangles: a face is kept when its two cells have different block ids or when it is
 * a domain-boundary face, whose far side is the exterior.
 *
 * A face with more than three vertices is split into one triangle per edge around the face
 * centroid. These are the side triangles of the piecewise-linear spatial discretization, so the
 * hull is the surface the solver uses, including for non-planar faces, and a hull triangle is
 * identified by the (cell, face, side) of a side triangle. The exception is a non-planar face whose
 * centroid inverts a triangle, because the discretization splits it around another point. A face
 * with three vertices is planar and is one triangle, with side 0: splitting it would not change the
 * surface.
 *
 * The hull of the whole mesh is replicated on every MPI rank and its triangles are sorted by
 * (owner cell global id, face, side), so it does not depend on the partitioning. Its memory cost
 * is O(number of ranks times number of hull triangles).
 */
class MaterialHull
{
public:
  /// Selection of the mesh faces that a hull keeps.
  enum class FaceSelection
  {
    /// Faces between cells with different block ids, and domain-boundary faces.
    MATERIAL_INTERFACES,
    /// Every face, to verify tracing on the hull against tracing on all cell faces.
    ALL_FACES
  };

  /**
   * Hull built from a list of triangles.
   *
   * \param triangles Triangles whose materials are indices into block_ids, or block_ids.size()
   *        for the exterior.
   * \param block_ids Block ids of the materials, sorted and unique.
   * \throw std::invalid_argument If block_ids is not sorted and unique, if there are more than
   *        2^32 - 1 triangles, or if a triangle refers to a material index above block_ids.size().
   */
  MaterialHull(std::vector<HullTriangle> triangles, std::vector<unsigned int> block_ids);

  // A tracer indexes the triangles of its hull, so a hull is never reassigned or moved from once
  // built. There is no move constructor: a hull constructed from an rvalue is a copy, and the
  // hull it is constructed from keeps its triangles.
  MaterialHull(const MaterialHull&) = default;
  MaterialHull& operator=(const MaterialHull&) = delete;
  MaterialHull& operator=(MaterialHull&&) = delete;
  ~MaterialHull() = default;

  /// Return the triangles of the hull.
  const std::vector<HullTriangle>& GetTriangles() const { return triangles_; }

  /// Return the sorted block ids of the materials, whose positions are the material indices.
  const std::vector<unsigned int>& GetBlockIDs() const { return block_ids_; }

  /**
   * Return the number of materials, not counting the exterior.
   *
   * \return Number of block ids of the hull.
   */
  std::uint32_t GetNumMaterials() const { return static_cast<std::uint32_t>(block_ids_.size()); }

  /**
   * Return the material index that denotes the exterior of the mesh.
   *
   * \return GetNumMaterials(), one past the index of the last material.
   */
  std::uint32_t GetExteriorIndex() const { return GetNumMaterials(); }

  /**
   * Return the material index of a block id.
   *
   * \param block_id Block id of a material of the hull.
   * \return Position of block_id in GetBlockIDs().
   * \throw std::invalid_argument If block_id is not a block id of the hull.
   */
  std::uint32_t GetMaterialIndex(unsigned int block_id) const;

  /// Return the diagonal of the bounding box of the hull.
  double GetSize() const { return size_; }

  /**
   * Return the memory held by the hull.
   *
   * \return Memory of the triangles and block ids, in bytes.
   */
  std::size_t GetMemoryBytes() const
  {
    return triangles_.capacity() * sizeof(HullTriangle) +
           block_ids_.capacity() * sizeof(unsigned int);
  }

  /**
   * Find the triangles that contain a point.
   *
   * A triangle is matched when it passes within relative_tolerance times its longest edge of the
   * point. Every triangle is tested, so the cost is proportional to the size of the hull.
   *
   * \param point Point to locate.
   * \param relative_tolerance Distance at which a triangle is matched, relative to its longest
   *        edge.
   * \return Sorted indices into GetTriangles() of the matched triangles.
   */
  std::vector<std::uint32_t> FindTrianglesAt(const Vector3& point,
                                             double relative_tolerance = 1.0e-10) const;

  /**
   * Find the domain-boundary triangles to exclude when tracing segments that end at a point.
   *
   * A segment that ends on a material interface has no defined end material, so a point on a
   * triangle between two materials is rejected.
   *
   * The exclusions are meant for segments that reach the point from inside the domain, through
   * a cell that contains the point; the end material is then the material of that cell. A
   * segment that reaches a boundary point from the exterior crosses an excluded triangle at the
   * point, and that crossing is not reported. With the cell material as end material its
   * crossings are then inconsistent (TraceLengths returns HullSegmentTracer::INVALID_MATERIAL),
   * or consistent with a start material other than the material at the start point: a segment
   * with no other crossing is consistent with either end material. A caller that cannot rule out
   * an exterior approach therefore compares the start material returned with the material at the
   * start point, which it must know, and when they differ traces again with the exterior as end
   * material.
   *
   * \warning A triangle is matched when it passes within relative_tolerance times its longest
   *          edge of the point (see FindTrianglesAt), whether or not it contains the point. Near
   *          the point, the hull must therefore not have two surfaces closer than this distance,
   *          such as the two walls of a narrow vacuum gap or a layer thinner than this, and an end
   *          point must not be closer than this to a triangle that it is not on.
   *
   * \param point End point of the segments.
   * \param relative_tolerance Distance at which a triangle is matched, relative to its longest
   *        edge.
   * \return Sorted indices into GetTriangles() of the domain-boundary triangles at the point.
   * \throw std::invalid_argument If the point lies on a triangle between two materials.
   */
  std::vector<std::uint32_t> FindEndPointExclusions(const Vector3& point,
                                                    double relative_tolerance = 1.0e-10) const;

  /**
   * Find the domain-boundary triangles to exclude for segments that end at a point of one face.
   *
   * The result is that of FindEndPointExclusions for a point inside the face, away from its
   * edges, which can lie on no triangle of another face: only the triangles of the face are
   * tested, found by a binary search, so the cost does not grow with the size of the hull. The
   * search needs the triangles sorted by owner cell and face, as Extract gives them.
   *
   * \param point End point of the segments, on the face.
   * \param owner_cell Global id of the cell that emitted the face.
   * \param face Index of the face in that cell.
   * \param relative_tolerance Distance at which a triangle is matched, relative to its longest
   *        edge.
   * \return Sorted indices into GetTriangles() of the domain-boundary triangles of the face at
   *         the point; empty when the hull has no triangle of the face.
   * \throw std::invalid_argument If the point lies on a triangle of the face between two
   *        materials.
   * \throw std::logic_error If the triangles are not sorted by owner cell and face.
   */
  std::vector<std::uint32_t> FindFaceEndPointExclusions(const Vector3& point,
                                                        std::uint64_t owner_cell,
                                                        std::uint32_t face,
                                                        double relative_tolerance = 1.0e-10) const;

private:
  /**
   * Select the end-point exclusions among the triangles found at a point.
   *
   * \param point End point of the segments.
   * \param found Sorted indices of the triangles at the point.
   * \return The domain-boundary triangles among them.
   * \throw std::invalid_argument If one of them lies between two materials.
   */
  std::vector<std::uint32_t>
  SelectEndPointExclusions(const Vector3& point, const std::vector<std::uint32_t>& found) const;

  /// Triangles of the hull, sorted by owner cell, face and side.
  std::vector<HullTriangle> triangles_;
  /// Sorted block ids of the materials, whose positions are the material indices.
  std::vector<unsigned int> block_ids_;
  /// Diagonal of the bounding box of the triangles; zero for an empty hull.
  double size_ = 0.0;
  /// Whether the triangles are sorted by owner cell and face, as FindFaceEndPointExclusions needs.
  bool sorted_by_face_ = false;

public:
  /**
   * Build the hull of a mesh.
   *
   * Collective: every rank contributes the faces whose lower-global-id cell it owns and receives
   * the hull of the whole mesh.
   *
   * \param grid Three-dimensional mesh.
   * \param selection Faces that the hull keeps.
   * \return Hull of the whole mesh, the same on every rank.
   * \throw std::invalid_argument If the mesh is not three-dimensional.
   * \throw std::runtime_error On every rank, if a face of a local cell has fewer than three
   *        vertices or the local hull is too large to gather on any rank.
   * \throw std::logic_error If the hull is too large to gather or has 2^32 or more triangles.
   */
  static std::shared_ptr<MaterialHull>
  Extract(const Mesh& grid, FaceSelection selection = FaceSelection::MATERIAL_INTERFACES);

  /// Boundary id of a triangle that is not on the domain boundary.
  static constexpr std::uint64_t NO_BOUNDARY = std::numeric_limits<std::uint64_t>::max();
};

/**
 * Return the point of a triangle closest to a point.
 *
 * The region test is that of Ericson (Real-Time Collision Detection, 5.1.5), written with cross
 * products that keep their accuracy on a thin triangle, whose normal is then computed with exact
 * products. A triangle of zero area, with repeated or collinear vertices, is its longest edge.
 *
 * \param P Point to project.
 * \param A First vertex of the triangle.
 * \param B Second vertex of the triangle.
 * \param C Third vertex of the triangle.
 * \return Point of triangle ABC closest to P; for a triangle of zero area, the point of its
 *         longest edge closest to P.
 */
Vector3
ClosestPointOnTriangle(const Vector3& P, const Vector3& A, const Vector3& B, const Vector3& C);

} // namespace opensn
