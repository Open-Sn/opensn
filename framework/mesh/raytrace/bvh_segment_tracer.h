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
 */
class BVHSegmentTracer : public HullSegmentTracer
{
public:
  explicit BVHSegmentTracer(std::shared_ptr<const MaterialHull> hull);

  void Trace(const std::vector<HullSegment>& segments,
             const std::vector<std::uint32_t>& excluded_triangles,
             HullCrossings& crossings) const override;

  /// Number of boxes in the hierarchy.
  std::size_t GetNumNodes() const { return nodes_.size(); }

private:
  struct Node
  {
    double lower[3];
    double upper[3];
    /// For a leaf, the first entry in triangle_ids_; otherwise the first of the two children.
    std::uint32_t first;
    /// Number of triangles of a leaf; zero for an interior node.
    std::uint32_t count;
  };

  void Build();

  std::vector<Node> nodes_;
  /// Triangle indices, ordered so that each leaf holds a contiguous range.
  std::vector<std::uint32_t> triangle_ids_;
};

} // namespace opensn
