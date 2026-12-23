// SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#pragma once

#include "framework/mesh/raytrace/material_hull.h"
#include "framework/data_types/vector3.h"
#include <array>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <memory>
#include <string>
#include <vector>

namespace opensn
{

/// Straight segment traced from its start point to its end point.
struct HullSegment
{
  /// Start point of the segment.
  Vector3 start;
  /// End point of the segment.
  Vector3 end;
};

/// Point where a segment crosses a hull triangle.
struct HullCrossing
{
  /// Position along the segment, 0 at the start point and 1 at the end point.
  double fraction = 0.0;
  /// Index of the triangle in MaterialHull::GetTriangles().
  std::uint32_t triangle = 0;
  /// Material the segment leaves, as a material index of the hull.
  std::uint32_t before = 0;
  /// Material the segment enters, as a material index of the hull.
  std::uint32_t after = 0;
};

/// Crossings of a batch of segments.
struct HullCrossings
{
  /**
   * Start of the crossings of each segment in crossings, followed by their total number.
   * The crossings of segment i are crossings[offsets[i]] to crossings[offsets[i + 1] - 1].
   */
  std::vector<std::size_t> offsets;
  /// Crossings of all segments, those of each segment sorted by fraction and then by triangle.
  std::vector<HullCrossing> crossings;

  /**
   * Return the number of segments in the batch.
   *
   * \return Number of segments; zero before a batch is traced.
   */
  std::size_t GetNumSegments() const { return offsets.empty() ? 0 : offsets.size() - 1; }

  /**
   * Return the first crossing of a segment.
   *
   * \param segment Index of the segment in the batch.
   * \return Pointer to the first crossing of the segment.
   */
  const HullCrossing* Begin(std::size_t segment) const
  {
    return crossings.data() + offsets[segment];
  }

  /**
   * Return the end of the crossings of a segment.
   *
   * \param segment Index of the segment in the batch.
   * \return Pointer past the last crossing of the segment.
   */
  const HullCrossing* End(std::size_t segment) const
  {
    return crossings.data() + offsets[segment + 1];
  }
};

/**
 * Counts of the work done by a segment tracer, for monitoring.
 * A tracer adds to them.
 */
struct HullTraceCounters
{
  /// Number of segments traced.
  std::uint64_t segments = 0;
  /// Number of tests against a box of a hierarchy or the rectangle of a direction-grid entry.
  std::uint64_t box_tests = 0;
  /// Number of tests of a segment against a triangle.
  std::uint64_t triangle_tests = 0;
  /// Number of crossings found, the excluded triangles left out.
  std::uint64_t crossings = 0;
  /// Number of candidate sets collected with CollectCandidates.
  std::uint64_t candidate_sets = 0;
  /// Number of tests of a box of the hierarchy while the candidate sets were collected.
  std::uint64_t candidate_box_tests = 0;
  /// Number of triangles in the candidate sets.
  std::uint64_t candidate_triangles = 0;

  /**
   * Add the counts of another set of counters.
   *
   * \param other Counts to add.
   * \return This set of counters.
   */
  HullTraceCounters& operator+=(const HullTraceCounters& other)
  {
    segments += other.segments;
    box_tests += other.box_tests;
    triangle_tests += other.triangle_tests;
    crossings += other.crossings;
    candidate_sets += other.candidate_sets;
    candidate_box_tests += other.candidate_box_tests;
    candidate_triangles += other.candidate_triangles;
    return *this;
  }
};

/// Prepared form of a segment for the segment-triangle test.
struct HullSegmentFrame
{
  /**
   * Frame of a segment.
   *
   * \param segment Segment to prepare.
   */
  explicit HullSegmentFrame(const HullSegment& segment);

  /// Coordinates of the start point.
  double origin[3];
  /// Vector from the start point to the end point.
  double direction[3];
  /// Start point as given, for the exact coplanarity check of a reported crossing.
  Vector3 start;
  /// End point as given, for the exact coplanarity check of a reported crossing.
  Vector3 end;
  /// First axis transverse to the segment in the sheared frame.
  int kx = 0;
  /// Second axis transverse to the segment in the sheared frame.
  int ky = 1;
  /// Axis along which the direction is largest.
  int kz = 2;
  /// Shear along kx that maps the direction onto the kz axis.
  double sx = 0.0;
  /// Shear along ky that maps the direction onto the kz axis.
  double sy = 0.0;
  /// Inverse of the kz component of the direction.
  double sz = 0.0;
  /// Validity flag, false for a segment of zero length or with a coordinate that is not finite.
  bool valid = false;
};

/**
 * Test whether a segment crosses a triangle.
 *
 * The test is the edge-function test of Woop, Benthin and Wald (Journal of Computer Graphics
 * Techniques 2(1), 2013) in double precision: the triangle is sheared into a frame in which the
 * segment runs along one axis, and the segment crosses the triangle when it lies on the same
 * side of the three edges. Two properties make each crossing of a closed surface count once:
 *
 * - the edge function of an edge is evaluated from its two end points in a fixed order, so the
 *   triangles that share an edge obtain the same value with opposite signs, whatever the
 *   floating-point contraction of the build;
 * - a zero edge function, which means the segment passes through the edge or a vertex, is
 *   resolved as if the segment were displaced by an infinitesimal (eps, eps^2) in the sheared
 *   frame, the same displacement for every triangle.
 *
 * A segment that passes through an edge or a vertex of a closed surface is therefore reported by
 * the triangles that the displaced segment would cross, and by no others. A triangle seen
 * edge-on is not crossed, and an invalid frame crosses nothing.
 *
 * \note The fraction is computed relative to the start point and carries a round-off of a few
 *       units in the last place, so a triangle within about 1e-16 of the segment length from an
 *       end point can be reported or missed, on either side of that end point. The end point of a
 *       segment must therefore be farther than this round-off, about 1e-15 times the segment
 *       length, from every triangle that is not excluded; see
 *       MaterialHull::FindEndPointExclusions.
 *
 * \param frame Segment, prepared.
 * \param triangle Vertices of the triangle.
 * \param fraction Position of the crossing along the segment, in [0, 1]; meaningful only when
 *        true is returned.
 * \param forward True when the segment runs from the back side of the triangle to its front
 *        side; meaningful only when true is returned.
 * \return True when the segment crosses the triangle at a fraction in [0, 1].
 */
bool IntersectSegmentTriangle(const HullSegmentFrame& frame,
                              const std::array<Vector3, 3>& triangle,
                              double& fraction,
                              bool& forward);

/**
 * Base of the tracers that find where segments cross a material hull.
 *
 * A tracer is built once from a hull and then only read, so Trace may be called from several
 * threads at the same time, each with its own output.
 */
class HullSegmentTracer
{
public:
  /**
   * Tracer of a hull.
   *
   * \param hull Hull to trace, shared with the tracer.
   * \throw std::invalid_argument If hull is null.
   */
  explicit HullSegmentTracer(std::shared_ptr<const MaterialHull> hull);
  virtual ~HullSegmentTracer() = default;

  /// Return the traced hull.
  const MaterialHull& GetHull() const { return *hull_; }

  /**
   * Find every crossing of each segment with the hull.
   *
   * Trace is called for every path, so it does not check that excluded_triangles is sorted,
   * which would cost a pass over the list for each path: the caller checks a list once, with
   * CheckExcludedTriangles, where it builds it. With a list that is not sorted, triangles of
   * the list can be crossed. BruteForceSegmentTracer, which is meant for verification, checks
   * the list in every call.
   *
   * \param segments Segments to trace.
   * \param excluded_triangles Sorted indices of triangles to ignore, such as those returned by
   *        MaterialHull::FindEndPointExclusions.
   * \param crossings Crossings of the segments, overwritten.
   * \param counters Counts of the work done, added to.
   */
  virtual void Trace(const std::vector<HullSegment>& segments,
                     const std::vector<std::uint32_t>& excluded_triangles,
                     HullCrossings& crossings,
                     HullTraceCounters& counters) const = 0;

  /**
   * Find every crossing of each segment with the hull, without counting the work done.
   *
   * \param segments Segments to trace.
   * \param excluded_triangles Sorted indices of triangles to ignore; not checked, see above.
   * \param crossings Crossings of the segments, overwritten.
   */
  void Trace(const std::vector<HullSegment>& segments,
             const std::vector<std::uint32_t>& excluded_triangles,
             HullCrossings& crossings) const
  {
    HullTraceCounters counters;
    Trace(segments, excluded_triangles, crossings, counters);
  }

  /**
   * Collect the triangles that a segment from a point of a box to an apex can cross.
   *
   * The set may hold triangles that no such segment crosses, but misses none that Trace would
   * report. This is for groups of segments that share their end point and start close to one
   * another, such as the paths from the quadrature points of a cell to a point source: the hull
   * is searched once for the group, and TraceCandidates then tests each segment against the set.
   * The default implementation returns every triangle.
   *
   * \param lower Lower corner of the box of the start points.
   * \param upper Upper corner of the box of the start points.
   * \param apex End point of the segments.
   * \param excluded_triangles Sorted indices of triangles to leave out.
   * \param candidates Indices of the candidate triangles, overwritten.
   * \param counters Counts of the work done, added to.
   * \throw std::invalid_argument If excluded_triangles is not sorted, or if lower exceeds upper
   *        on an axis.
   */
  virtual void CollectCandidates(const Vector3& lower,
                                 const Vector3& upper,
                                 const Vector3& apex,
                                 const std::vector<std::uint32_t>& excluded_triangles,
                                 std::vector<std::uint32_t>& candidates,
                                 HullTraceCounters& counters) const;

  /**
   * Return the memory held by the search structure of the tracer.
   *
   * \return Memory in bytes, without the hull the tracer shares; zero for a tracer without a
   *         search structure.
   */
  virtual std::size_t GetMemoryBytes() const { return 0; }

  /**
   * Find every crossing of each segment with a set of candidate triangles.
   *
   * With the candidates of a box and an apex, the crossings are those that Trace reports for
   * segments that start in the box and end at the apex.
   *
   * \param segments Segments to trace.
   * \param candidates Indices of the triangles to test, from CollectCandidates.
   * \param crossings Crossings of the segments, overwritten.
   * \param counters Counts of the work done, added to.
   */
  void TraceCandidates(const std::vector<HullSegment>& segments,
                       const std::vector<std::uint32_t>& candidates,
                       HullCrossings& crossings,
                       HullTraceCounters& counters) const;

  /**
   * Compute the length of each segment in each material.
   *
   * \param segments Segments to trace.
   * \param excluded_triangles Sorted indices of triangles to ignore.
   * \param end_material Material index at the end point of every segment.
   * \param lengths Resized to segments.size() * (GetNumMaterials() + 1): entry
   *        [s * (GetNumMaterials() + 1) + m] is the length of segment s in material m, the last
   *        index being the exterior. The lengths of a segment whose start material is
   *        INVALID_MATERIAL are all zero and must not be used.
   * \param start_materials Resized to segments.size(): the material at the start point of each
   *        segment, or INVALID_MATERIAL when its crossings are not consistent (see
   *        ComputeMaterialLengths) or a coordinate is not finite.
   * \param scratch Crossings of the segments, overwritten.
   * \throw std::invalid_argument If end_material is not a material index of the hull or the
   *        exterior, or excluded_triangles is not sorted.
   */
  void TraceLengths(const std::vector<HullSegment>& segments,
                    const std::vector<std::uint32_t>& excluded_triangles,
                    std::uint32_t end_material,
                    std::vector<double>& lengths,
                    std::vector<std::uint32_t>& start_materials,
                    HullCrossings& scratch) const;

  /**
   * Test one triangle against a segment and append the crossing, if any.
   *
   * \param frame Segment, prepared.
   * \param triangle Index of the triangle in the hull.
   * \param excluded_triangles Sorted indices of triangles that are not appended.
   * \param crossings Crossings to which the crossing is appended.
   * \throw std::invalid_argument If triangle is not the index of a triangle of the hull.
   */
  void TestTriangle(const HullSegmentFrame& frame,
                    std::uint32_t triangle,
                    const std::vector<std::uint32_t>& excluded_triangles,
                    std::vector<HullCrossing>& crossings) const;

protected:
  /// Traced hull.
  const std::shared_ptr<const MaterialHull> hull_;

public:
  /**
   * Create a tracer.
   *
   * \param backend "bvh" (bounding volume hierarchy) or "brute_force" (every triangle is tested,
   *        for verification).
   * \param hull Hull to trace.
   * \param bvh_leaf_size Largest number of triangles in a leaf of the hierarchy; zero selects
   *        the default of BVHSegmentTracer.
   * \return Tracer of the hull.
   * \throw std::invalid_argument If backend is unknown or hull is null.
   */
  static std::unique_ptr<HullSegmentTracer> Create(const std::string& backend,
                                                   std::shared_ptr<const MaterialHull> hull,
                                                   unsigned int bvh_leaf_size = 0);

  /**
   * Sort the crossings of a segment by fraction and then by triangle.
   *
   * \param crossings Crossings of a batch.
   * \param first Position of the first crossing of the segment; the crossings from there to the
   *        end are sorted.
   */
  static void SortCrossings(std::vector<HullCrossing>& crossings, std::size_t first);

  /**
   * Check that a list of excluded triangles is sorted, as Trace requires. To be called once
   * for a list, where it is built.
   *
   * \param excluded_triangles Indices of triangles to ignore.
   * \throw std::invalid_argument If excluded_triangles is not sorted.
   */
  static void CheckExcludedTriangles(const std::vector<std::uint32_t>& excluded_triangles);

  /// Start material of a segment whose crossings are not consistent.
  static constexpr std::uint32_t INVALID_MATERIAL = std::numeric_limits<std::uint32_t>::max();

protected:
  /**
   * Check that the box of CollectCandidates is a box.
   *
   * \param lower Lower corner of the box.
   * \param upper Upper corner of the box.
   * \throw std::invalid_argument If lower exceeds upper on an axis, or a coordinate is NaN.
   */
  static void CheckCandidateBox(const Vector3& lower, const Vector3& upper);
};

/**
 * Compute the length of a segment in each material from its crossings.
 *
 * The material at the end point is known, so the lengths are anchored there: with L the length
 * of the segment and t_k = fraction_k L the distance of crossing k from the start point,
 *
 *   length_m = L [m = end_material] + sum_k t_k ([before_k = m] - [after_k = m]).
 *
 * This does not depend on the order of the crossings, and a crossing near the start point,
 * such as that of a facet inside which the start point lies, carries a weight near zero.
 *
 * The material at the start point is the only material m with
 * [m = end_material] + sum_k ([before_k = m] - [after_k = m]) = 1 while the sum is zero for
 * every other material. When the crossings do not satisfy this, a crossing was missed or counted
 * twice; when a length is negative by more than 1e-9 L, crossings were missed in pairs. A
 * consistent segment can still hold a length between -1e-9 L and zero, from crossings close to
 * each other whose fractions round out of order, and its lengths sum to L. These checks can still
 * miss errors: a segment that enters a material and leaves it again, with both crossings missed,
 * passes them with the length inside assigned to the material around it.
 *
 * \note For a start point on an edge or a vertex of the hull, the facets that meet there round
 *       their fractions independently, so a crossing at the start point can be kept by one facet
 *       and dropped by the other: HullSegmentTracer::INVALID_MATERIAL can then be returned
 *       although the lengths are well defined, and the caller must handle it.
 *
 * \param begin First crossing of the segment.
 * \param end Pointer past the last crossing of the segment.
 * \param segment_length Length L of the segment.
 * \param end_material Material index at the end point.
 * \param num_materials Number of material indices, the exterior included.
 * \param lengths Array of num_materials lengths, overwritten.
 * \return Material index at the start point, or HullSegmentTracer::INVALID_MATERIAL, with all
 *         lengths zero, when the crossings are not consistent, when end_material or a material
 *         of a crossing is not below num_materials, or when segment_length is not finite.
 */
std::uint32_t ComputeMaterialLengths(const HullCrossing* begin,
                                     const HullCrossing* end,
                                     double segment_length,
                                     std::uint32_t end_material,
                                     std::uint32_t num_materials,
                                     double* lengths);

} // namespace opensn
