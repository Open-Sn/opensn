// SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#pragma once

#include "framework/mesh/raytrace/hull_segment_tracer.h"

namespace opensn
{

/**
 * Tracer that finds the triangles near a segment with a bounding volume hierarchy.
 *
 * The hierarchy is a binary tree of axis-aligned boxes built once with the binned surface-area
 * heuristic. A segment visits only the boxes it passes through, so its cost typically grows with
 * the logarithm of the number of triangles plus the number of triangles it crosses. Boxes that
 * overlap along the segment without holding a crossing still cost their tests: a segment through
 * a stack of parallel triangles that it misses, all of whose boxes it passes through, tests every
 * one of them, at a cost linear in their number. The boxes are
 * padded so that a triangle the segment-triangle test would report is never skipped: the
 * crossings are identical to those of BruteForceSegmentTracer.
 *
 * CollectCandidates searches the hierarchy for a group of segments at once; see HullSegmentTracer.
 */
class BVHSegmentTracer : public HullSegmentTracer
{
public:
  /**
   * Tracer of a hull, with the hierarchy built from its triangles.
   *
   * \param hull Hull to trace, shared with the tracer.
   * \param max_leaf_size Largest number of triangles in a leaf of the hierarchy.
   * \throw std::invalid_argument If hull is null, max_leaf_size is zero, or the hull has more
   *        than 2^31 triangles.
   */
  explicit BVHSegmentTracer(std::shared_ptr<const MaterialHull> hull,
                            unsigned int max_leaf_size = DEFAULT_MAX_LEAF_SIZE);

  void Trace(const std::vector<HullSegment>& segments,
             const std::vector<std::uint32_t>& excluded_triangles,
             HullCrossings& crossings,
             HullTraceCounters& counters) const override;
  using HullSegmentTracer::Trace;

  /**
   * Collect the candidate triangles by one search of the hierarchy with the shaft of the box and
   * the apex, the convex hull of the two: a box of the hierarchy that the shaft misses holds no
   * candidate. See HullSegmentTracer::CollectCandidates.
   */
  void CollectCandidates(const Vector3& lower,
                         const Vector3& upper,
                         const Vector3& apex,
                         const std::vector<std::uint32_t>& excluded_triangles,
                         std::vector<std::uint32_t>& candidates,
                         HullTraceCounters& counters) const override;

  /**
   * Return the number of boxes in the hierarchy.
   *
   * \return Number of nodes, interior and leaves.
   */
  std::size_t GetNumNodes() const { return nodes_.size(); }

  std::size_t GetMemoryBytes() const override
  {
    return nodes_.capacity() * sizeof(Node) + triangle_ids_.capacity() * sizeof(std::uint32_t);
  }

private:
  /// Box of the hierarchy, a leaf or an interior node.
  struct Node
  {
    /// Lower corner of the box, padded.
    double lower[3];
    /// Upper corner of the box, padded.
    double upper[3];
    /// Index of the first entry of a leaf in triangle_ids_, or of the first child of a node.
    std::uint32_t first;
    /// Number of triangles of a leaf; zero for an interior node.
    std::uint32_t count;
  };

  /// Build the hierarchy over the triangles of the hull.
  void Build();

  /// Largest number of triangles in a leaf.
  const std::uint32_t max_leaf_size_;
  /// Padding of the boxes of the hierarchy.
  double margin_ = 0.0;
  /// Boxes of the hierarchy, the root first.
  std::vector<Node> nodes_;
  /// Triangle indices, ordered so that each leaf holds a contiguous range.
  std::vector<std::uint32_t> triangle_ids_;

public:
  /// Default largest number of triangles in a leaf of the hierarchy.
  static constexpr unsigned int DEFAULT_MAX_LEAF_SIZE = 4;
};

} // namespace opensn
