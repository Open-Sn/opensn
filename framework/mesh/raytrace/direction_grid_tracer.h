// SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#pragma once

#include "framework/mesh/raytrace/hull_segment_tracer.h"
#include <stdexcept>

namespace opensn
{

/**
 * Tracer of the segments that end at one point, the apex, through a grid of directions.
 *
 * Seen from the apex, such a segment is one direction, and it can only cross the triangles that
 * cover this direction and are not farther from the apex than its start point. The directions
 * are binned on the six faces of a cube centered at the apex, num_bins x num_bins bins per face.
 * Each bin lists the triangles that cover part of it, the nearest to the apex first, with the
 * bounding rectangle of the outline of each on the face. A segment goes through the list of the
 * bin of its direction, up to the distance of its start point, and tests the triangles whose
 * rectangle and outline hold its direction: there is no search, and the number of triangle
 * tests does not grow with the size of the hull.
 *
 * The lists are conservative. The rectangle and the outline of a triangle are enlarged by more
 * than their round-off, the triangle is listed in every bin that the rectangle touches, and
 * the triangles closer to the apex than a millionth of the size of the hull are tested by
 * every segment. The outline is the projection of the three vertices on the plane of the face;
 * it is used when the three are in front of the apex and project within eight face widths,
 * and the rectangle alone otherwise. The triangle test is that of HullSegmentTracer, so the
 * crossings are identical to those of the tracer the grid is built from. A segment that does not
 * end at the apex is handed to that tracer.
 *
 * The grid is only read after construction, so several threads may trace with it at the same
 * time.
 */
class DirectionGridTracer
{
public:
  /// Exception thrown by the constructor when the grid would need more memory than allowed.
  class TooLarge : public std::length_error
  {
  public:
    using std::length_error::length_error;
  };

  /**
   * Grid of the triangles of the hull of a tracer seen from an apex.
   *
   * The memory of the grid grows with the square of num_bins, through the offsets of the bins
   * and the number of bins each triangle covers: at 4096 bins, a cube seen from its center
   * already needs about 2e8 entries. The construction counts, with checked arithmetic, the
   * offsets and the entries before it allocates them, and throws TooLarge, with the estimate,
   * as soon as their memory while the grid is built, the entries being held twice, would exceed
   * max_bytes. The caller then traces with the tracer itself. While the list of entries grows,
   * its memory can briefly exceed this count by up to a fifth; the outlines and the triangles
   * near the apex, which do not grow with num_bins, are not counted.
   *
   * \param tracer Tracer of the hull, shared with the grid, which hands it the segments that do
   *        not end at the apex.
   * \param apex End point of the segments.
   * \param excluded_triangles Sorted indices of the triangles that Trace ignores.
   * \param num_bins Number of bins along each side of a face of the cube, from 1 to 4096.
   * \param max_bytes Limit on the memory of the grid while it is built.
   * \throw std::invalid_argument If tracer is null, num_bins is outside [1, 4096], or
   *        excluded_triangles is not sorted.
   * \throw TooLarge If the grid would need more than max_bytes while it is built.
   */
  DirectionGridTracer(std::shared_ptr<const HullSegmentTracer> tracer,
                      const Vector3& apex,
                      std::vector<std::uint32_t> excluded_triangles,
                      unsigned int num_bins,
                      std::size_t max_bytes = DEFAULT_MAX_BYTES);

  /**
   * Find every crossing of each segment with the hull.
   *
   * The crossings are those that HullSegmentTracer::Trace reports with the excluded triangles of
   * this grid.
   *
   * \param segments Segments to trace.
   * \param crossings Crossings of the segments, overwritten.
   * \param counters Counts of the work done, added to.
   */
  void Trace(const std::vector<HullSegment>& segments,
             HullCrossings& crossings,
             HullTraceCounters& counters) const;

  /// Return the apex of the grid.
  const Vector3& GetApex() const { return apex_; }

  /**
   * Return the number of entries of the lists of the bins.
   *
   * \return Number of entries, the triangles tested by every segment included.
   */
  std::size_t GetNumEntries() const { return entries_.size() + near_triangles_.size(); }

  /**
   * Return the length of the longest list of a bin.
   *
   * \return Largest number of entries in one bin.
   */
  std::size_t GetMaxBinSize() const;

  /**
   * Return the memory held by the grid.
   *
   * \return Memory in bytes, without the tracer and the hull the grid shares.
   */
  std::size_t GetMemoryBytes() const
  {
    return near_triangles_.capacity() * sizeof(std::uint32_t) +
           offsets_.capacity() * sizeof(std::size_t) + entries_.capacity() * sizeof(Entry) +
           outlines_.capacity() * sizeof(Outline) +
           excluded_triangles_.capacity() * sizeof(std::uint32_t);
  }

private:
  /// Triangle in the list of a bin.
  struct Entry
  {
    /// Lower bound of the distance from the apex to the triangle.
    float distance;
    /// Lower u bound of the part of the triangle seen through the face, in face coordinates.
    float lower_u;
    /// Upper u bound of the part of the triangle seen through the face, in face coordinates.
    float upper_u;
    /// Lower v bound of the part of the triangle seen through the face, in face coordinates.
    float lower_v;
    /// Upper v bound of the part of the triangle seen through the face, in face coordinates.
    float upper_v;
    /// Index of the triangle in the hull.
    std::uint32_t triangle;
    /// Index of the outline of the triangle in outlines_, or NO_OUTLINE.
    std::uint32_t outline;
  };

  /// Projection of the three vertices of a triangle on the plane of a face, counter-clockwise.
  struct Outline
  {
    /// u coordinates of the projected vertices.
    float u[3];
    /// v coordinates of the projected vertices.
    float v[3];
  };

  /// Tracer of the hull, for the segments that do not end at the apex.
  const std::shared_ptr<const HullSegmentTracer> tracer_;
  /// End point of the segments traced with the grid.
  const Vector3 apex_;
  /// Sorted indices of the triangles that Trace ignores.
  const std::vector<std::uint32_t> excluded_triangles_;
  /// Number of bins along each side of a face of the cube.
  const unsigned int num_bins_;
  /// Distance from the apex within which the end point of a segment must lie to use the grid.
  double end_tolerance_ = 0.0;
  /// Distance from the apex within which the triangles are tested by every segment.
  double near_distance_ = 0.0;
  /// Triangles tested by every segment.
  std::vector<std::uint32_t> near_triangles_;
  /**
   * Start of the list of each bin in entries_, followed by the number of entries.
   * The list of bin b is entries_[offsets_[b]] to entries_[offsets_[b + 1] - 1], sorted by
   * distance.
   */
  std::vector<std::size_t> offsets_;
  /// Lists of all bins.
  std::vector<Entry> entries_;
  /// Outlines of the triangles, referenced by the entries.
  std::vector<Outline> outlines_;

public:
  /// Default limit on the memory of the grid while it is built, 2 GiB.
  static constexpr std::size_t DEFAULT_MAX_BYTES = std::size_t{2} << 30;

private:
  /**
   * Test whether a point of a face is outside an outline, enlarged.
   *
   * \param outline Outline of a triangle on the face.
   * \param u First coordinate of the point on the face.
   * \param v Second coordinate of the point on the face.
   * \return True when (u, v) is outside the enlarged outline.
   */
  static bool IsOutside(const Outline& outline, double u, double v);

  /// Outline index of an entry whose triangle has no outline.
  static constexpr std::uint32_t NO_OUTLINE = std::numeric_limits<std::uint32_t>::max();
};

} // namespace opensn
