// SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#include "framework/mesh/raytrace/hull_segment_tracer.h"
#include "framework/mesh/raytrace/brute_force_segment_tracer.h"
#include "framework/mesh/raytrace/bvh_segment_tracer.h"
#include "framework/math/exact_predicates.h"
#include "framework/utils/error.h"
#include <algorithm>
#include <cmath>
#include <utility>

// The functions below must each compile to one body: the triangles that share a vertex or an
// edge rely on obtaining bitwise-identical values from them, which inlining into different
// contexts with different floating-point contraction would not guarantee. This file is also
// compiled without floating-point contraction (see the root CMakeLists.txt): a fused
// multiply-add in EdgeFunction would round one of its two products only, so an edge function
// that is exactly zero, such as those of a triangle seen edge-on, could become nonzero and
// escape the tie-break of EdgeSide.
#if defined(__GNUC__) or defined(__clang__)
#define OpenSnHullNoInline __attribute__((noinline))
#else
#define OpenSnHullNoInline
#endif

namespace opensn
{

namespace
{

/// A triangle vertex in the sheared frame of a segment: x and y are transverse to the segment and
/// z is the position along it, as a fraction of its length.
struct ShearedPoint
{
  double x, y, z;
};

OpenSnHullNoInline ShearedPoint
ShearVertex(const HullSegmentFrame& frame, const Vector3& vertex)
{
  const double relative[3] = {
    vertex.x - frame.origin[0], vertex.y - frame.origin[1], vertex.z - frame.origin[2]};
  const double along = relative[frame.kz];
  return {
    relative[frame.kx] - frame.sx * along, relative[frame.ky] - frame.sy * along, frame.sz * along};
}

/// Twice the signed area of the triangle (segment, a, b) in the sheared frame.
OpenSnHullNoInline double
EdgeFunction(const double ax, const double ay, const double bx, const double by)
{
  return ax * by - ay * bx;
}

/**
 * Evaluates the edge function of the edge from p to q and returns its sign, which is never zero
 * for an edge of nonzero sheared length.
 *
 * The end points are taken in lexicographic order so that both triangles that share the edge
 * evaluate the same expression. A zero value is resolved as for a segment displaced by
 * (eps, eps^2): the edge function of the displaced segment is
 * E + eps (p.y - q.y) + eps^2 (q.x - p.x).
 */
int
EdgeSide(const ShearedPoint& p, const ShearedPoint& q, double& value)
{
  const bool swapped = (q.x < p.x) or (q.x == p.x and q.y < p.y);
  const ShearedPoint& a = swapped ? q : p;
  const ShearedPoint& b = swapped ? p : q;

  value = EdgeFunction(a.x, a.y, b.x, b.y);
  int sign = 0;
  if (value > 0.0)
    sign = 1;
  else if (value < 0.0)
    sign = -1;
  else if (a.y != b.y)
    sign = a.y > b.y ? 1 : -1;
  else if (a.x != b.x)
    sign = b.x > a.x ? 1 : -1;

  if (swapped)
  {
    value = -value;
    sign = -sign;
  }
  return sign;
}

} // namespace

HullSegmentFrame::HullSegmentFrame(const HullSegment& segment)
  : origin{segment.start.x, segment.start.y, segment.start.z},
    direction{segment.end.x - segment.start.x,
              segment.end.y - segment.start.y,
              segment.end.z - segment.start.z},
    start(segment.start),
    end(segment.end)
{
  // A coordinate that is not finite would give no crossing and a length that is not finite; the
  // segment is invalid, and TraceLengths reports it.
  for (int axis = 0; axis < 3; ++axis)
    if (not std::isfinite(origin[axis]) or not std::isfinite(direction[axis]))
      return;
  int largest = 0;
  for (int axis = 1; axis < 3; ++axis)
    if (std::abs(direction[axis]) > std::abs(direction[largest]))
      largest = axis;
  if (direction[largest] == 0.0)
    return;

  kz = largest;
  kx = (kz + 1) % 3;
  ky = (kx + 1) % 3;
  // Keep the sheared frame right-handed with the segment running towards +z.
  if (direction[kz] < 0.0)
    std::swap(kx, ky);
  sx = direction[kx] / direction[kz];
  sy = direction[ky] / direction[kz];
  sz = 1.0 / direction[kz];
  valid = true;
}

bool
IntersectSegmentTriangle(const HullSegmentFrame& frame,
                         const std::array<Vector3, 3>& triangle,
                         double& fraction,
                         bool& forward)
{
  if (not frame.valid)
    return false;

  const ShearedPoint a = ShearVertex(frame, triangle[0]);
  const ShearedPoint b = ShearVertex(frame, triangle[1]);
  const ShearedPoint c = ShearVertex(frame, triangle[2]);

  double e_ab = 0.0;
  double e_bc = 0.0;
  double e_ca = 0.0;
  const int side = EdgeSide(a, b, e_ab);
  if (side == 0 or EdgeSide(b, c, e_bc) != side or EdgeSide(c, a, e_ca) != side)
    return false;

  // Twice the signed area of the triangle in the sheared frame; zero for a triangle seen edge-on.
  const double area = e_ab + e_bc + e_ca;
  if (area == 0.0)
    return false;

  fraction = (e_bc * a.z + e_ca * b.z + e_ab * c.z) / area;
  if (std::isnan(fraction) or fraction < 0.0 or fraction > 1.0)
    return false;

  // The sheared coordinates are rounded, so a segment in the plane of the triangle can still give
  // a nonzero area and a fraction inside the segment. Such a segment crosses nothing: a crossing
  // that is found is checked exactly, which costs per crossing, not per test.
  if (Orient3D(triangle[0], triangle[1], triangle[2], frame.start) == 0 and
      Orient3D(triangle[0], triangle[1], triangle[2], frame.end) == 0)
    return false;

  // Counter-clockwise in the sheared frame means the normal points along the segment.
  forward = side > 0;
  return true;
}

HullSegmentTracer::HullSegmentTracer(std::shared_ptr<const MaterialHull> hull)
  : hull_(std::move(hull))
{
  OpenSnInvalidArgumentIf(not hull_, "Hull segment tracer: The material hull must not be null.");
}

void
HullSegmentTracer::TestTriangle(const HullSegmentFrame& frame,
                                const std::uint32_t triangle,
                                const std::vector<std::uint32_t>& excluded_triangles,
                                std::vector<HullCrossing>& crossings) const
{
  const auto& triangles = hull_->GetTriangles();
  OpenSnInvalidArgumentIf(triangle >= triangles.size(),
                          "Hull segment tracer: Triangle " + std::to_string(triangle) +
                            " is not a triangle of the material hull. Expected an index below " +
                            std::to_string(triangles.size()) + ".");
  const auto& hull_triangle = triangles[triangle];
  double fraction = 0.0;
  bool forward = false;
  if (not IntersectSegmentTriangle(frame, hull_triangle.vertices, fraction, forward))
    return;
  if (not excluded_triangles.empty() and
      std::binary_search(excluded_triangles.begin(), excluded_triangles.end(), triangle))
    return;

  crossings.push_back({fraction,
                       triangle,
                       forward ? hull_triangle.back_material : hull_triangle.front_material,
                       forward ? hull_triangle.front_material : hull_triangle.back_material});
}

void
HullSegmentTracer::CheckExcludedTriangles(const std::vector<std::uint32_t>& excluded_triangles)
{
  OpenSnInvalidArgumentIf(not std::is_sorted(excluded_triangles.begin(), excluded_triangles.end()),
                          "Hull segment tracer: The excluded triangles must be sorted.");
}

void
HullSegmentTracer::CheckCandidateBox(const Vector3& lower, const Vector3& upper)
{
  const bool has_nan = std::isnan(lower.x) or std::isnan(lower.y) or std::isnan(lower.z) or
                       std::isnan(upper.x) or std::isnan(upper.y) or std::isnan(upper.z);
  const bool inverted = lower.x > upper.x or lower.y > upper.y or lower.z > upper.z;
  OpenSnInvalidArgumentIf(has_nan or inverted,
                          "Hull segment tracer: The lower corner " + lower.PrintStr() +
                            " of the box of the start points must not exceed its upper corner " +
                            upper.PrintStr() + ".");
}

void
HullSegmentTracer::SortCrossings(std::vector<HullCrossing>& crossings, const std::size_t first)
{
  std::sort(
    crossings.begin() + static_cast<std::ptrdiff_t>(first),
    crossings.end(),
    [](const HullCrossing& a, const HullCrossing& b)
    { return a.fraction < b.fraction or (a.fraction == b.fraction and a.triangle < b.triangle); });
}

void
HullSegmentTracer::CollectCandidates(const Vector3& lower,
                                     const Vector3& upper,
                                     const Vector3& /*apex*/,
                                     const std::vector<std::uint32_t>& excluded_triangles,
                                     std::vector<std::uint32_t>& candidates,
                                     HullTraceCounters& counters) const
{
  CheckExcludedTriangles(excluded_triangles);
  CheckCandidateBox(lower, upper);
  const auto num_triangles = static_cast<std::uint32_t>(hull_->GetTriangles().size());
  candidates.clear();
  for (std::uint32_t triangle = 0; triangle < num_triangles; ++triangle)
    if (not std::binary_search(excluded_triangles.begin(), excluded_triangles.end(), triangle))
      candidates.push_back(triangle);
  ++counters.candidate_sets;
  counters.candidate_triangles += candidates.size();
}

void
HullSegmentTracer::TraceCandidates(const std::vector<HullSegment>& segments,
                                   const std::vector<std::uint32_t>& candidates,
                                   HullCrossings& crossings,
                                   HullTraceCounters& counters) const
{
  static const std::vector<std::uint32_t> no_excluded_triangles;

  crossings.crossings.clear();
  crossings.offsets.assign(1, 0);
  for (const auto& segment : segments)
  {
    const HullSegmentFrame frame(segment);
    const std::size_t first = crossings.crossings.size();
    for (const auto triangle : candidates)
      TestTriangle(frame, triangle, no_excluded_triangles, crossings.crossings);
    SortCrossings(crossings.crossings, first);
    crossings.offsets.push_back(crossings.crossings.size());
  }
  counters.segments += segments.size();
  counters.triangle_tests += segments.size() * candidates.size();
  counters.crossings += crossings.crossings.size();
}

void
HullSegmentTracer::TraceLengths(const std::vector<HullSegment>& segments,
                                const std::vector<std::uint32_t>& excluded_triangles,
                                const std::uint32_t end_material,
                                std::vector<double>& lengths,
                                std::vector<std::uint32_t>& start_materials,
                                HullCrossings& scratch) const
{
  const std::uint32_t num_materials = hull_->GetNumMaterials() + 1;
  OpenSnInvalidArgumentIf(end_material >= num_materials,
                          "Hull segment tracer: End material " + std::to_string(end_material) +
                            " is not a material of the hull. Expected an index below " +
                            std::to_string(num_materials) + ".");

  Trace(segments, excluded_triangles, scratch);
  lengths.resize(segments.size() * num_materials);
  start_materials.resize(segments.size());
  for (std::size_t s = 0; s < segments.size(); ++s)
    start_materials[s] = ComputeMaterialLengths(scratch.Begin(s),
                                                scratch.End(s),
                                                (segments[s].end - segments[s].start).Norm(),
                                                end_material,
                                                num_materials,
                                                &lengths[s * num_materials]);
}

std::unique_ptr<HullSegmentTracer>
HullSegmentTracer::Create(const std::string& backend,
                          std::shared_ptr<const MaterialHull> hull,
                          const unsigned int bvh_leaf_size)
{
  if (backend == "bvh")
    return std::make_unique<BVHSegmentTracer>(
      std::move(hull), bvh_leaf_size > 0 ? bvh_leaf_size : BVHSegmentTracer::DEFAULT_MAX_LEAF_SIZE);
  if (backend == "brute_force")
    return std::make_unique<BruteForceSegmentTracer>(std::move(hull));
  OpenSnInvalidArgument("Hull segment tracer: Unknown backend \"" + backend +
                        "\". Supported backends are \"bvh\" and \"brute_force\".");
}

std::uint32_t
ComputeMaterialLengths(const HullCrossing* begin,
                       const HullCrossing* end,
                       const double segment_length,
                       const std::uint32_t end_material,
                       const std::uint32_t num_materials,
                       double* lengths)
{
  // Net number of times the segment leaves each material, plus one for the end material.
  thread_local std::vector<int> net;
  net.assign(num_materials, 0);
  std::fill(lengths, lengths + num_materials, 0.0);
  if (end_material >= num_materials or not std::isfinite(segment_length))
    return HullSegmentTracer::INVALID_MATERIAL;

  lengths[end_material] = segment_length;
  net[end_material] = 1;
  for (const HullCrossing* crossing = begin; crossing != end; ++crossing)
  {
    if (crossing->before >= num_materials or crossing->after >= num_materials)
    {
      std::fill(lengths, lengths + num_materials, 0.0);
      return HullSegmentTracer::INVALID_MATERIAL;
    }
    const double distance = crossing->fraction * segment_length;
    lengths[crossing->before] += distance;
    lengths[crossing->after] -= distance;
    ++net[crossing->before];
    --net[crossing->after];
  }

  // A length below -negative_length_tolerance means that crossings were missed in pairs, which
  // the net counts below cannot detect. The positions of two crossings close to each other can
  // come out in the wrong order by much more than the round-off of a product when a segment
  // grazes a triangle, so the tolerance is set far above that round-off.
  const double negative_length_tolerance = 1.0e-9 * segment_length;
  std::uint32_t start_material = HullSegmentTracer::INVALID_MATERIAL;
  bool consistent = true;
  for (std::uint32_t m = 0; m < num_materials and consistent; ++m)
  {
    const bool negative = lengths[m] < -negative_length_tolerance;
    if (not negative and net[m] == 0)
      continue;
    if (negative or net[m] != 1 or start_material != HullSegmentTracer::INVALID_MATERIAL)
      consistent = false;
    else
      start_material = m;
  }
  // The lengths of an inconsistent segment are zero, as for a material out of range.
  if (not consistent or start_material == HullSegmentTracer::INVALID_MATERIAL)
  {
    std::fill(lengths, lengths + num_materials, 0.0);
    return HullSegmentTracer::INVALID_MATERIAL;
  }
  return start_material;
}

} // namespace opensn
