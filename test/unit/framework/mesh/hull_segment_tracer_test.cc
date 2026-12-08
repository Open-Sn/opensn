// SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#include "gtest/gtest.h"
#include "test/unit/framework/mesh/hull_test_utils.h"
#include "framework/mesh/mesh/mesh.h"
#include "framework/mesh/raytrace/bvh_segment_tracer.h"
#include "framework/mesh/raytrace/material_hull.h"
#include "framework/mesh/raytrace/raytracer.h"
#include "framework/mesh/raytrace/hull_segment_tracer.h"
#include "framework/math/spatial_discretization/finite_element/piecewise_linear/piecewise_linear_discontinuous.h"
#include "framework/math/spatial_discretization/cell_mappings/cell_mapping.h"
#include "framework/runtime.h"
#include <filesystem>
#include <limits>
#include <cmath>
#include <random>

using namespace opensn;

namespace
{

const char* const backends[] = {"brute_force", "bvh"};

/// Result of tracing one segment.
struct TracedSegment
{
  std::vector<HullCrossing> crossings;
  std::vector<double> lengths;
  std::uint32_t start_material = HullSegmentTracer::INVALID_MATERIAL;
};

TracedSegment
TraceOne(const HullSegmentTracer& tracer,
         const Vector3& start,
         const Vector3& end,
         const std::uint32_t end_material,
         const std::vector<std::uint32_t>& excluded = {})
{
  TracedSegment result;
  HullCrossings crossings;
  std::vector<std::uint32_t> start_materials;
  tracer.TraceLengths(
    {{start, end}}, excluded, end_material, result.lengths, start_materials, crossings);
  result.crossings = crossings.crossings;
  result.start_material = start_materials.front();
  return result;
}

/// Material index of the hull at a point of a voxel model; the exterior index outside it.
std::uint32_t
MaterialIndex(const hull_test::VoxelModel& model, const Vector3& point)
{
  const int material = model.MaterialAt(point);
  return static_cast<std::uint32_t>(material < 0 ? model.NumMaterials() : material);
}

/**
 * Traces a segment through the hull of a voxel model and compares the length in each material
 * with the lengths obtained by clipping the segment against every voxel.
 */
void
ExpectMatchesVoxelModel(const HullSegmentTracer& tracer,
                        const hull_test::VoxelModel& model,
                        const Vector3& start,
                        const Vector3& end,
                        const double tolerance,
                        const std::vector<std::uint32_t>& excluded = {})
{
  const auto traced = TraceOne(tracer, start, end, MaterialIndex(model, end), excluded);
  const auto expected = model.Lengths(start, end);
  ASSERT_EQ(traced.lengths.size(), expected.size());
  EXPECT_EQ(traced.start_material, MaterialIndex(model, start))
    << "from " << start.PrintStr() << " to " << end.PrintStr();
  for (std::size_t m = 0; m < expected.size(); ++m)
    EXPECT_NEAR(traced.lengths[m], expected[m], tolerance)
      << "material " << m << " from " << start.PrintStr() << " to " << end.PrintStr();
}

void
ExpectSameCrossings(const std::vector<HullCrossing>& a, const std::vector<HullCrossing>& b)
{
  ASSERT_EQ(a.size(), b.size());
  for (std::size_t i = 0; i < a.size(); ++i)
  {
    EXPECT_EQ(a[i].fraction, b[i].fraction);
    EXPECT_EQ(a[i].triangle, b[i].triangle);
    EXPECT_EQ(a[i].before, b[i].before);
    EXPECT_EQ(a[i].after, b[i].after);
  }
}

/// Points drawn uniformly in a box, with a fixed seed.
class RandomPoints
{
public:
  RandomPoints(const Vector3& lower, const Vector3& upper, unsigned int seed)
    : lower_(lower), upper_(upper), generator_(seed)
  {
  }

  Vector3 operator()()
  {
    std::uniform_real_distribution<double> uniform(0.0, 1.0);
    const double u = uniform(generator_);
    const double v = uniform(generator_);
    const double w = uniform(generator_);
    return {lower_.x + u * (upper_.x - lower_.x),
            lower_.y + v * (upper_.y - lower_.y),
            lower_.z + w * (upper_.z - lower_.z)};
  }

private:
  Vector3 lower_;
  Vector3 upper_;
  std::mt19937 generator_;
};

/// Local cell that contains a point, or nullptr.
const Cell*
FindLocalCell(const Mesh& grid, const Vector3& point)
{
  for (const auto& cell : grid.GetLocalCells())
    if (grid.CheckPointInsideCell(*cell, point))
      return cell.get();
  return nullptr;
}

/// Block id of the cell that contains each point, over all ranks.
std::vector<unsigned int>
FindBlockIDs(const Mesh& grid, const std::vector<Vector3>& points)
{
  std::vector<unsigned int> local(points.size(), 0);
  for (std::size_t p = 0; p < points.size(); ++p)
    if (const Cell* cell = FindLocalCell(grid, points[p]))
      local[p] = cell->block_id;
  std::vector<unsigned int> global(points.size(), 0);
  mpi_comm.all_reduce(local, global, mpi::op::max<unsigned int>());
  return global;
}

/**
 * Length of a segment in each block id, obtained by walking from cell to cell with the mesh ray
 * tracer. Serial only.
 */
std::map<unsigned int, double>
WalkCells(const std::shared_ptr<Mesh>& grid, const Vector3& start, const Vector3& end)
{
  RayTracer ray_tracer(grid);
  std::map<unsigned int, double> lengths;
  const Cell* cell = FindLocalCell(*grid, start);
  if (cell == nullptr)
    throw std::logic_error("The start point is in no cell.");

  const double length = (end - start).Norm();
  Vector3 direction = (end - start) / length;
  Vector3 position = start;
  double remaining = length;
  for (int step = 0; step < 100000; ++step)
  {
    const auto trace = ray_tracer.TraceRay(*cell, position, direction);
    if (trace.particle_lost)
      throw std::logic_error("The cell walk lost the ray.");
    const double distance = std::min(trace.distance_to_surface, remaining);
    lengths[cell->block_id] += distance;
    remaining -= distance;
    if (remaining <= 1.0e-13 * length)
      return lengths;
    position = trace.pos_f;
    cell = &grid->GetGlobalCell(trace.destination_face_neighbor);
  }
  throw std::logic_error("The cell walk did not end.");
}

std::shared_ptr<Mesh>
BuildTwoMaterialTetMesh()
{
  auto grid = BuildMeshFromFile(std::filesystem::path(OPENSN_TEST_ROOT) / "assets" / "mesh" /
                                "uncollided_cube_coarse.msh");
  grid->SetUniformBlockID(0);
  // An interface that follows the faces of the tetrahedra near the plane x = 0.016.
  auto params = RPPLogicalVolume::GetInputParameters();
  ParameterBlock block;
  block.AddParameter("xmin", -1.0);
  block.AddParameter("xmax", 0.016);
  block.AddParameter("infy", true);
  block.AddParameter("infz", true);
  params.AssignParameters(block);
  grid->SetBlockIDFromLogicalVolume(RPPLogicalVolume(params), 5, true);
  return grid;
}

} // namespace

TEST(HullSegmentTracerTest, TriangleCrossingDirectionAndFraction)
{
  // The normal of this triangle is +z.
  const std::array<Vector3, 3> triangle = {
    Vector3(0.0, 0.0, 0.0), Vector3(1.0, 0.0, 0.0), Vector3(0.0, 1.0, 0.0)};
  double fraction = -1.0;
  bool forward = false;

  // Along the normal: from the back side to the front side.
  const HullSegmentFrame up({Vector3(0.25, 0.25, -1.0), Vector3(0.25, 0.25, 3.0)});
  ASSERT_TRUE(IntersectSegmentTriangle(up, triangle, fraction, forward));
  EXPECT_DOUBLE_EQ(fraction, 0.25);
  EXPECT_TRUE(forward);

  const HullSegmentFrame down({Vector3(0.25, 0.25, 3.0), Vector3(0.25, 0.25, -1.0)});
  ASSERT_TRUE(IntersectSegmentTriangle(down, triangle, fraction, forward));
  EXPECT_DOUBLE_EQ(fraction, 0.75);
  EXPECT_FALSE(forward);

  // Oblique, with the largest direction component along each axis in turn.
  const HullSegmentFrame oblique_x({Vector3(-0.25, 0.25, -0.25), Vector3(1.75, 0.25, 0.75)});
  ASSERT_TRUE(IntersectSegmentTriangle(oblique_x, triangle, fraction, forward));
  EXPECT_DOUBLE_EQ(fraction, 0.25);
  EXPECT_TRUE(forward);
  const HullSegmentFrame oblique_y({Vector3(0.25, 1.25, 0.5), Vector3(0.25, -2.75, -1.5)});
  ASSERT_TRUE(IntersectSegmentTriangle(oblique_y, triangle, fraction, forward));
  EXPECT_DOUBLE_EQ(fraction, 0.25);
  EXPECT_FALSE(forward);

  // Beside the triangle, short of it, past it, within its plane, and of zero length.
  const HullSegmentFrame beside({Vector3(2.0, 2.0, -1.0), Vector3(2.0, 2.0, 1.0)});
  EXPECT_FALSE(IntersectSegmentTriangle(beside, triangle, fraction, forward));
  const HullSegmentFrame before({Vector3(0.25, 0.25, -2.0), Vector3(0.25, 0.25, -1.0)});
  EXPECT_FALSE(IntersectSegmentTriangle(before, triangle, fraction, forward));
  const HullSegmentFrame past({Vector3(0.25, 0.25, 1.0), Vector3(0.25, 0.25, 2.0)});
  EXPECT_FALSE(IntersectSegmentTriangle(past, triangle, fraction, forward));
  const HullSegmentFrame in_plane({Vector3(-1.0, 0.25, 0.0), Vector3(2.0, 0.25, 0.0)});
  EXPECT_FALSE(IntersectSegmentTriangle(in_plane, triangle, fraction, forward));
  const HullSegmentFrame point({Vector3(0.25, 0.25, 0.0), Vector3(0.25, 0.25, 0.0)});
  EXPECT_FALSE(point.valid);
  EXPECT_FALSE(IntersectSegmentTriangle(point, triangle, fraction, forward));
}

TEST(HullSegmentTracerTest, SegmentInThePlaneOfATriangleDoesNotCrossIt)
{
  // The triangle lies in the plane x = y, which contains the segment. Its sheared vertices are
  // collinear with the segment, and its edge functions are zero only if no product is fused
  // with the subtraction: 0.1 * 0.7 is not exact in binary64.
  const std::array<Vector3, 3> triangle = {
    Vector3(0.1, 0.1, 0.2), Vector3(0.7, 0.7, 0.4), Vector3(-0.3, -0.3, 0.9)};
  const HullSegmentFrame frame({Vector3(0.0, 0.0, 0.0), Vector3(0.0, 0.0, 1.0)});
  double fraction = -1.0;
  bool forward = false;
  EXPECT_FALSE(IntersectSegmentTriangle(frame, triangle, fraction, forward));

  // In the plane y = x - z, the rounded shear gives a nonzero area and a fraction of 0.1 inside
  // the segment; the exact check of the end points rejects it.
  const std::array<Vector3, 3> oblique = {
    Vector3(0.0, -1.0, 1.0), Vector3(1.0, 0.0, 1.0), Vector3(1.0, 2.0, -1.0)};
  const HullSegmentFrame oblique_frame({Vector3(0.0, 0.0, 0.0), Vector3(2.0, -4.0, 6.0)});
  EXPECT_FALSE(IntersectSegmentTriangle(oblique_frame, oblique, fraction, forward));
}

TEST(HullSegmentTracerTest, DistantStartPointKeepsTheCrossing)
{
  // A segment from far away that crosses a triangle within round-off of its end point. Relative
  // to the start point, the box test of the hierarchy and the triangle test both work at a
  // round-off far above the padding of the boxes, which must not reject what the triangle test
  // accepts.
  HullTriangle triangle;
  triangle.vertices = {Vector3(0.5111034592017734, 0.4114364045561718, 0.4916506512456006),
                       Vector3(0.1279009069917657, 0.7945969138402078, 0.5309811532182183),
                       Vector3(0.3686242214017931, 0.5068352470307780, 0.3317904536539148)};
  triangle.back_material = 0;
  triangle.front_material = 1;
  const auto hull = std::make_shared<const MaterialHull>(std::vector<HullTriangle>{triangle},
                                                         std::vector<unsigned int>{0});
  const HullSegment segment = {
    Vector3(-904480244.0616072, -221725696.22271416, -364353128.53263843),
    Vector3(0.5111034590410644, 0.4114364048242622, 0.49165065128111846)};

  HullCrossings brute_force;
  HullSegmentTracer::Create("brute_force", hull)->Trace({segment}, {}, brute_force);
  HullCrossings bvh;
  HullSegmentTracer::Create("bvh", hull)->Trace({segment}, {}, bvh);
  EXPECT_EQ(brute_force.crossings.size(), 1U);
  ExpectSameCrossings(brute_force.crossings, bvh.crossings);
}

TEST(HullSegmentTracerTest, HullConstructedFromAnRvalueKeepsTheTracedHull)
{
  // A hull has no move constructor: constructing one from an rvalue copies it, so a tracer of
  // the original keeps valid triangle indices.
  hull_test::VoxelModel model(1, 1, 2, Vector3(0.0, 0.0, 0.0), Vector3(1.0, 1.0, 1.0));
  model.At(0, 0, 1) = 1;
  const auto hull = model.Hull(true);
  const size_t num_triangles = hull->GetTriangles().size();
  const auto tracer = HullSegmentTracer::Create("bvh", hull);
  const MaterialHull other(std::move(*hull)); // NOLINT(performance-move-const-arg)
  EXPECT_EQ(hull->GetTriangles().size(), num_triangles);
  EXPECT_EQ(other.GetTriangles().size(), num_triangles);
  const auto traced = TraceOne(*tracer, Vector3(0.3, 0.4, 0.25), Vector3(0.3, 0.4, 1.5), 1);
  EXPECT_EQ(traced.start_material, 0U);
  ASSERT_EQ(traced.crossings.size(), 1U);
  EXPECT_NEAR(traced.lengths[0], 0.75, 1.0e-15);
  EXPECT_NEAR(traced.lengths[1], 0.5, 1.0e-15);
}

TEST(HullSegmentTracerTest, SlabsMatchAnalyticLengths)
{
  // Three slabs of thickness 1, 1 and 1 along z, in a 1 x 1 x 3 box.
  hull_test::VoxelModel model(1, 1, 3, Vector3(0.0, 0.0, 0.0), Vector3(1.0, 1.0, 1.0));
  model.At(0, 0, 1) = 1;
  model.At(0, 0, 2) = 2;
  for (const auto* backend : backends)
  {
    const auto tracer = HullSegmentTracer::Create(backend, model.Hull(true));

    // Normal to the slabs: 0.75 in the first, 1 in the second, 0.5 in the third.
    auto traced = TraceOne(*tracer, Vector3(0.3, 0.4, 0.25), Vector3(0.3, 0.4, 2.5), 2);
    EXPECT_EQ(traced.start_material, 0U);
    ASSERT_EQ(traced.crossings.size(), 2U);
    EXPECT_NEAR(traced.lengths[0], 0.75, 1.0e-15);
    EXPECT_NEAR(traced.lengths[1], 1.0, 1.0e-15);
    EXPECT_NEAR(traced.lengths[2], 0.5, 1.0e-15);
    EXPECT_NEAR(traced.lengths[3], 0.0, 1.0e-15);

    // Oblique: the lengths scale with 1 / cos(theta) = L / dz.
    const Vector3 start(0.1, 0.2, 0.5);
    const Vector3 end(0.9, 0.7, 2.25);
    const double secant = (end - start).Norm() / 1.75;
    traced = TraceOne(*tracer, start, end, 2);
    EXPECT_EQ(traced.start_material, 0U);
    EXPECT_NEAR(traced.lengths[0], 0.5 * secant, 1.0e-14);
    EXPECT_NEAR(traced.lengths[1], 1.0 * secant, 1.0e-14);
    EXPECT_NEAR(traced.lengths[2], 0.25 * secant, 1.0e-14);

    // From outside the box: the part before the box is in the exterior.
    traced = TraceOne(*tracer, Vector3(0.5, 0.5, -2.0), Vector3(0.5, 0.5, 1.5), 1);
    EXPECT_EQ(traced.start_material, 3U);
    EXPECT_NEAR(traced.lengths[3], 2.0, 1.0e-15);
    EXPECT_NEAR(traced.lengths[0], 1.0, 1.0e-15);
    EXPECT_NEAR(traced.lengths[1], 0.5, 1.0e-15);
  }
}

TEST(HullSegmentTracerTest, EdgesAndVerticesOfAClosedSurfaceAreCrossedOnce)
{
  // A unit cube. The segments join points of a lattice that is offset by one half, so many of
  // them pass exactly through a vertex, an edge, a face diagonal or a face centre of the cube,
  // and none lies within a face.
  const hull_test::VoxelModel model(1, 1, 1, Vector3(0.0, 0.0, 0.0), Vector3(1.0, 1.0, 1.0));
  std::vector<Vector3> points;
  for (int k = -2; k <= 2; ++k)
    for (int j = -2; j <= 2; ++j)
      for (int i = -2; i <= 2; ++i)
        points.emplace_back(0.5 + i, 0.5 + j, 0.5 + k);

  for (const bool fan : {false, true})
  {
    const auto brute_force = HullSegmentTracer::Create("brute_force", model.Hull(fan));
    const auto bvh = HullSegmentTracer::Create("bvh", model.Hull(fan));
    std::size_t through_cube = 0;
    for (std::size_t a = 0; a < points.size(); ++a)
      for (std::size_t b = 0; b < points.size(); ++b)
      {
        if (a == b)
          continue;
        const auto& start = points[a];
        const auto& end = points[b];
        const auto traced = TraceOne(*brute_force, start, end, MaterialIndex(model, end));
        const auto expected = model.Lengths(start, end);

        ASSERT_EQ(traced.start_material, MaterialIndex(model, start))
          << "from " << start.PrintStr() << " to " << end.PrintStr();
        EXPECT_NEAR(traced.lengths[0], expected[0], 1.0e-13);
        EXPECT_NEAR(traced.lengths[1], expected[1], 1.0e-13);

        // The surface is entered and left once per pass through the cube. A segment that only
        // touches it may be reported as entering and leaving at the same point.
        const bool starts_inside = model.MaterialAt(start) == 0;
        const bool ends_inside = model.MaterialAt(end) == 0;
        if (starts_inside != ends_inside)
          EXPECT_EQ(traced.crossings.size(), 1U);
        else if (expected[0] > 1.0e-12 and not starts_inside)
        {
          EXPECT_EQ(traced.crossings.size(), 2U);
          ++through_cube;
        }
        else
          EXPECT_TRUE(traced.crossings.empty() or traced.crossings.size() == 2U);

        ExpectSameCrossings(traced.crossings,
                            TraceOne(*bvh, start, end, MaterialIndex(model, end)).crossings);
      }
    EXPECT_GT(through_cube, 100U);
  }
}

TEST(HullSegmentTracerTest, VoxelCenterSegmentsMatchAnalyticLengths)
{
  // Segments between the centres of the voxels of a non-convex, three-material problem. Many
  // pass exactly through hull vertices and edges, including the concave edge of the duct and
  // the edges where three materials meet.
  const auto model = hull_test::MakeDoglegVoxelModel();
  std::vector<Vector3> centers;
  for (int k = 0; k < 4; ++k)
    for (int j = 0; j < 4; ++j)
      for (int i = 0; i < 4; ++i)
        centers.push_back(model.Center(i, j, k));

  for (const bool fan : {false, true})
    for (const auto* backend : backends)
    {
      const auto tracer = HullSegmentTracer::Create(backend, model.Hull(fan));
      for (std::size_t a = 0; a < centers.size(); ++a)
        for (std::size_t b = 0; b < centers.size(); ++b)
          if (a != b)
            ExpectMatchesVoxelModel(*tracer, model, centers[a], centers[b], 1.0e-13);
    }
}

TEST(HullSegmentTracerTest, RandomSegmentsMatchAnalyticLengths)
{
  const auto model = hull_test::MakeDoglegVoxelModel();
  for (const auto* backend : backends)
  {
    const auto tracer = HullSegmentTracer::Create(backend, model.Hull(true));

    // Both end points in the domain.
    RandomPoints inside(Vector3(-1.0, -1.0, -1.0), Vector3(1.0, 1.0, 1.0), 2026);
    for (int s = 0; s < 2000; ++s)
    {
      const Vector3 start = inside();
      const Vector3 end = inside();
      ExpectMatchesVoxelModel(*tracer, model, start, end, 1.0e-13);
    }

    // End points in a larger box, so that some segments start or end in the exterior.
    RandomPoints around(Vector3(-2.0, -2.0, -2.0), Vector3(2.0, 2.0, 2.0), 106524);
    for (int s = 0; s < 2000; ++s)
    {
      const Vector3 start = around();
      const Vector3 end = around();
      ExpectMatchesVoxelModel(*tracer, model, start, end, 1.0e-13);
    }
  }
}

TEST(HullSegmentTracerTest, NonConvexRegionIsCrossedSeveralTimes)
{
  const auto model = hull_test::MakeDoglegVoxelModel();
  for (const auto* backend : backends)
  {
    const auto tracer = HullSegmentTracer::Create(backend, model.Hull(true));

    // Starts in the rest, crosses the first leg of the duct, leaves it through the concave
    // side, enters the second leg and ends there.
    const Vector3 start(-0.6, -0.9, -0.1);
    const Vector3 end(0.4, 0.9, -0.1);
    const auto traced = TraceOne(*tracer, start, end, 1);
    EXPECT_EQ(traced.start_material, 0U);
    ASSERT_EQ(traced.crossings.size(), 3U);
    const std::uint32_t expected_materials[4] = {0, 1, 0, 1};
    for (int c = 0; c < 3; ++c)
    {
      EXPECT_EQ(traced.crossings[c].before, expected_materials[c]);
      EXPECT_EQ(traced.crossings[c].after, expected_materials[c + 1]);
    }
    // The crossings are at y = -0.5, y = 0 and x = 0.
    EXPECT_NEAR(traced.crossings[0].fraction, 0.4 / 1.8, 1.0e-15);
    EXPECT_NEAR(traced.crossings[1].fraction, 0.9 / 1.8, 1.0e-15);
    EXPECT_NEAR(traced.crossings[2].fraction, 0.6, 1.0e-15);
    ExpectMatchesVoxelModel(*tracer, model, start, end, 1.0e-14);
  }
}

TEST(HullSegmentTracerTest, SegmentsThroughConcaveAndThreeMaterialEdges)
{
  const auto model = hull_test::MakeDoglegVoxelModel();
  for (const bool fan : {false, true})
    for (const auto* backend : backends)
    {
      const auto tracer = HullSegmentTracer::Create(backend, model.Hull(fan));

      // The concave edge of the duct is the line x = 0, y = 0. A segment through it from one
      // leg to the other stays in the duct.
      Vector3 start(-0.25, -0.25, -0.2);
      Vector3 end(0.25, 0.25, -0.2);
      auto traced = TraceOne(*tracer, start, end, 1);
      EXPECT_EQ(traced.start_material, 1U);
      EXPECT_NEAR(traced.lengths[1], (end - start).Norm(), 1.0e-15);
      EXPECT_NEAR(traced.lengths[0], 0.0, 1.0e-15);

      // Through the same edge from the rest into the duct: half the length in each.
      start = Vector3(-0.25, 0.25, -0.2);
      end = Vector3(0.25, -0.25, -0.2);
      traced = TraceOne(*tracer, start, end, 1);
      EXPECT_EQ(traced.start_material, 0U);
      EXPECT_NEAR(traced.lengths[0], 0.5 * (end - start).Norm(), 1.0e-15);
      EXPECT_NEAR(traced.lengths[1], 0.5 * (end - start).Norm(), 1.0e-15);

      // The rest, the duct and the column meet along the line x = 0.5, y = 0.5.
      start = Vector3(0.75, 0.25, 0.2);
      end = Vector3(0.25, 0.75, 0.2);
      traced = TraceOne(*tracer, start, end, 1);
      EXPECT_EQ(traced.start_material, 0U);
      EXPECT_NEAR(traced.lengths[0], 0.5 * (end - start).Norm(), 1.0e-15);
      EXPECT_NEAR(traced.lengths[1], 0.5 * (end - start).Norm(), 1.0e-15);
      EXPECT_NEAR(traced.lengths[2], 0.0, 1.0e-15);

      start = Vector3(0.25, 0.25, 0.2);
      end = Vector3(0.75, 0.75, 0.2);
      traced = TraceOne(*tracer, start, end, 2);
      EXPECT_EQ(traced.start_material, 1U);
      EXPECT_NEAR(traced.lengths[1], 0.5 * (end - start).Norm(), 1.0e-15);
      EXPECT_NEAR(traced.lengths[2], 0.5 * (end - start).Norm(), 1.0e-15);
      EXPECT_NEAR(traced.lengths[0], 0.0, 1.0e-15);
    }
}

TEST(HullSegmentTracerTest, StartPointOnAFacet)
{
  const auto model = hull_test::MakeDoglegVoxelModel();
  for (const auto* backend : backends)
  {
    const auto tracer = HullSegmentTracer::Create(backend, model.Hull(true));

    // A point on the face between the rest (y < -0.5) and the duct (y > -0.5).
    const Vector3 on_facet(-0.8, -0.5, -0.3);
    const Vector3 normal(0.0, 1.0, 0.0);
    const Vector3 in_duct(-0.3, -0.2, -0.2);
    const Vector3 in_rest(-0.7, -0.9, -0.4);

    // Whether or not the facet itself is reported, it weighs nothing: the segment is entirely
    // in the material it runs into.
    for (const auto& [end, material] : {std::pair{in_duct, 1U}, std::pair{in_rest, 0U}})
    {
      const double length = (end - on_facet).Norm();
      const auto traced = TraceOne(*tracer, on_facet, end, material);
      EXPECT_TRUE(traced.start_material == 0U or traced.start_material == 1U);
      EXPECT_NEAR(traced.lengths[material], length, 1.0e-15);
      EXPECT_NEAR(traced.lengths[1 - material], 0.0, 1.0e-15);

      // The lengths are continuous when the start point moves across the facet.
      for (const double offset : {-1.0e-9, 1.0e-9})
      {
        const Vector3 start = on_facet + offset * normal;
        const auto moved = TraceOne(*tracer, start, end, material);
        EXPECT_EQ(moved.start_material, offset > 0.0 ? 1U : 0U);
        EXPECT_NEAR(moved.lengths[material], length, 1.0e-8);
        EXPECT_NEAR(moved.lengths[1 - material], 0.0, 1.0e-8);
        ExpectMatchesVoxelModel(*tracer, model, start, end, 1.0e-14);
      }
    }
  }
}

TEST(HullSegmentTracerTest, ReversedSegmentGivesSameLengths)
{
  const auto model = hull_test::MakeDoglegVoxelModel();
  const auto tracer = HullSegmentTracer::Create("bvh", model.Hull(true));
  RandomPoints random(Vector3(-1.0, -1.0, -1.0), Vector3(1.0, 1.0, 1.0), 7);
  for (int s = 0; s < 500; ++s)
  {
    const Vector3 a = random();
    const Vector3 b = random();
    const auto forward = TraceOne(*tracer, a, b, MaterialIndex(model, b));
    const auto backward = TraceOne(*tracer, b, a, MaterialIndex(model, a));
    EXPECT_EQ(forward.start_material, MaterialIndex(model, a));
    EXPECT_EQ(backward.start_material, MaterialIndex(model, b));
    ASSERT_EQ(forward.crossings.size(), backward.crossings.size());
    for (std::size_t m = 0; m < forward.lengths.size(); ++m)
      EXPECT_NEAR(forward.lengths[m], backward.lengths[m], 1.0e-14);
  }
}

TEST(HullSegmentTracerTest, SegmentsEndingAtADomainCorner)
{
  // Thin voxels: the segments reach the corner at a shallow angle to the boundary plane z = 0.
  hull_test::VoxelModel model(4, 4, 4, Vector3(0.0, 0.0, 0.0), Vector3(1.0, 1.0, 1.0e-3));
  for (const auto& region : hull_test::DoglegRegions())
    for (int k = region.first[2]; k <= region.last[2]; ++k)
      for (int j = region.first[1]; j <= region.last[1]; ++j)
        for (int i = region.first[0]; i <= region.last[0]; ++i)
          model.At(i, j, k) = region.material;
  const Vector3 corner(0.0, 0.0, 0.0);

  for (const bool fan : {false, true})
    for (const auto* backend : backends)
    {
      const auto hull = model.Hull(fan);
      const auto tracer = HullSegmentTracer::Create(backend, hull);
      const auto excluded = hull->FindEndPointExclusions(corner);
      ASSERT_FALSE(excluded.empty());

      const auto expect_matches = [&](const Vector3& start)
      {
        // The end point is on the boundary, so its material is that of the corner voxel.
        const auto traced = TraceOne(*tracer, start, corner, 0, excluded);
        const auto expected = model.Lengths(start, corner);
        EXPECT_EQ(traced.start_material, MaterialIndex(model, start)) << start.PrintStr();
        for (std::size_t m = 0; m < expected.size(); ++m)
          EXPECT_NEAR(traced.lengths[m], expected[m], 1.0e-12) << start.PrintStr();
      };

      for (int k = 0; k < 4; ++k)
        for (int j = 0; j < 4; ++j)
          for (int i = 0; i < 4; ++i)
            expect_matches(model.Center(i, j, k));
      RandomPoints random(Vector3(0.0, 0.0, 0.0), Vector3(4.0, 4.0, 4.0e-3), 11);
      for (int s = 0; s < 1000; ++s)
        expect_matches(random());
    }
}

TEST(HullSegmentTracerTest, ExcludedTrianglesAreIgnored)
{
  const hull_test::VoxelModel model(1, 1, 1, Vector3(0.0, 0.0, 0.0), Vector3(1.0, 1.0, 1.0));
  for (const auto* backend : backends)
  {
    const auto tracer = HullSegmentTracer::Create(backend, model.Hull(false));
    const Vector3 start(0.3, 0.4, -1.0);
    const Vector3 end(0.3, 0.4, 2.0);
    const auto all = TraceOne(*tracer, start, end, 1);
    ASSERT_EQ(all.crossings.size(), 2U);
    EXPECT_EQ(all.start_material, 1U);

    // Without the triangle through which the segment enters, the remaining crossing reads as a
    // segment that starts inside the cube. A caller that knows the start material detects this.
    const auto without = TraceOne(*tracer, start, end, 1, {all.crossings.front().triangle});
    ASSERT_EQ(without.crossings.size(), 1U);
    EXPECT_EQ(without.crossings.front().triangle, all.crossings.back().triangle);
    EXPECT_EQ(without.start_material, 0U);

    // Without the triangle through which it leaves, no start material is consistent.
    const auto without_exit = TraceOne(*tracer, start, end, 1, {all.crossings.back().triangle});
    EXPECT_EQ(without_exit.start_material, HullSegmentTracer::INVALID_MATERIAL);
  }
}

TEST(HullSegmentTracerTest, SegmentsWithNonFiniteCoordinatesAreInvalid)
{
  const hull_test::VoxelModel model(1, 1, 1, Vector3(0.0, 0.0, 0.0), Vector3(1.0, 1.0, 1.0));
  const double nan = std::numeric_limits<double>::quiet_NaN();
  const double inf = std::numeric_limits<double>::infinity();
  const std::vector<HullSegment> segments = {{Vector3(0.5, 0.5, 0.5), Vector3(1.0, nan, 0.5)},
                                             {Vector3(0.5, 0.5, 0.5), Vector3(1.0, 0.5, inf)},
                                             {Vector3(nan, 0.5, 0.5), Vector3(0.5, 0.5, 0.5)},
                                             {Vector3(-inf, 0.5, 0.5), Vector3(0.5, 0.5, 0.5)}};
  for (const auto* backend : backends)
  {
    const auto tracer = HullSegmentTracer::Create(backend, model.Hull(false));
    HullCrossings crossings;
    std::vector<double> lengths;
    std::vector<std::uint32_t> start_materials;
    tracer->TraceLengths(segments, {}, 0, lengths, start_materials, crossings);
    ASSERT_EQ(start_materials.size(), segments.size());
    for (std::size_t s = 0; s < segments.size(); ++s)
    {
      EXPECT_EQ(start_materials[s], HullSegmentTracer::INVALID_MATERIAL) << "segment " << s;
      EXPECT_EQ(crossings.Begin(s), crossings.End(s)) << "segment " << s;
    }
    for (const double length : lengths)
      EXPECT_EQ(length, 0.0);
  }
}

TEST(HullSegmentTracerTest, UnsortedExclusionsAreRejected)
{
  const hull_test::VoxelModel model(1, 1, 1, Vector3(0.0, 0.0, 0.0), Vector3(1.0, 1.0, 1.0));
  const std::vector<HullSegment> segments = {{Vector3(0.3, 0.4, -1.0), Vector3(0.3, 0.4, 2.0)}};
  for (const auto* backend : backends)
  {
    const auto tracer = HullSegmentTracer::Create(backend, model.Hull(false));
    HullCrossings crossings;
    EXPECT_THROW(tracer->Trace(segments, {5, 2}, crossings), std::invalid_argument);
    std::vector<double> lengths;
    std::vector<std::uint32_t> start_materials;
    EXPECT_THROW(tracer->TraceLengths(segments, {5, 2}, 1, lengths, start_materials, crossings),
                 std::invalid_argument);
    // Repeated indices are sorted.
    EXPECT_NO_THROW(tracer->Trace(segments, {2, 2, 5}, crossings));
  }
}

TEST(HullSegmentTracerTest, ComputeMaterialLengthsDetectsInconsistentCrossings)
{
  // 0 -> 1 at one quarter and 1 -> 2 at one half of a segment of length 4 that ends in 2.
  const std::vector<HullCrossing> crossings = {{0.25, 0, 0, 1}, {0.5, 1, 1, 2}};
  std::vector<double> lengths(4);
  EXPECT_EQ(
    ComputeMaterialLengths(crossings.data(), crossings.data() + 2, 4.0, 2, 4, lengths.data()), 0U);
  EXPECT_DOUBLE_EQ(lengths[0], 1.0);
  EXPECT_DOUBLE_EQ(lengths[1], 1.0);
  EXPECT_DOUBLE_EQ(lengths[2], 2.0);
  EXPECT_DOUBLE_EQ(lengths[3], 0.0);

  // The order of the crossings does not matter.
  const std::vector<HullCrossing> reordered = {crossings[1], crossings[0]};
  std::vector<double> reordered_lengths(4);
  EXPECT_EQ(ComputeMaterialLengths(
              reordered.data(), reordered.data() + 2, 4.0, 2, 4, reordered_lengths.data()),
            0U);
  EXPECT_EQ(lengths, reordered_lengths);

  // No crossing: the segment is in its end material.
  EXPECT_EQ(ComputeMaterialLengths(nullptr, nullptr, 4.0, 2, 4, lengths.data()), 2U);
  EXPECT_DOUBLE_EQ(lengths[2], 4.0);

  // A missed crossing, a crossing counted twice, and a wrong end material.
  EXPECT_EQ(
    ComputeMaterialLengths(crossings.data() + 1, crossings.data() + 2, 4.0, 1, 4, lengths.data()),
    HullSegmentTracer::INVALID_MATERIAL);
  const std::vector<HullCrossing> doubled = {crossings[0], crossings[0], crossings[1]};
  EXPECT_EQ(ComputeMaterialLengths(doubled.data(), doubled.data() + 3, 4.0, 2, 4, lengths.data()),
            HullSegmentTracer::INVALID_MATERIAL);
  EXPECT_EQ(
    ComputeMaterialLengths(crossings.data(), crossings.data() + 2, 4.0, 3, 4, lengths.data()),
    HullSegmentTracer::INVALID_MATERIAL);
}

TEST(HullSegmentTracerTest, ComputeMaterialLengthsRejectsMissedPairsAndInvalidIndices)
{
  // A path of length 5 in material 0 through two slabs of material 1, [1, 2] and [3, 4].
  const std::vector<HullCrossing> all = {
    {0.2, 0, 0, 1}, {0.4, 1, 1, 0}, {0.6, 2, 0, 1}, {0.8, 3, 1, 0}};
  std::vector<double> lengths(2);
  EXPECT_EQ(ComputeMaterialLengths(all.data(), all.data() + 4, 5.0, 0, 2, lengths.data()), 0U);
  EXPECT_NEAR(lengths[0], 3.0, 1.0e-15);
  EXPECT_NEAR(lengths[1], 2.0, 1.0e-15);

  // Without the crossings at 1 and 4 the net counts still agree, but material 1 would have a
  // length of -1.
  const std::vector<HullCrossing> missed_pair = {all[1], all[2]};
  EXPECT_EQ(
    ComputeMaterialLengths(missed_pair.data(), missed_pair.data() + 2, 5.0, 0, 2, lengths.data()),
    HullSegmentTracer::INVALID_MATERIAL);
  // The lengths of an inconsistent segment are zero, not partial sums.
  EXPECT_EQ(lengths, std::vector<double>(2, 0.0));
  const std::vector<HullCrossing> unmatched = {{0.3, 0, 1, 0}};
  EXPECT_EQ(
    ComputeMaterialLengths(unmatched.data(), unmatched.data() + 1, 1.0, 1, 2, lengths.data()),
    HullSegmentTracer::INVALID_MATERIAL);
  EXPECT_EQ(lengths, std::vector<double>(2, 0.0));

  // Two crossings whose fractions round out of order leave a length just below zero, within the
  // documented -1e-9 L; the lengths still sum to L.
  const std::vector<HullCrossing> close = {{0.5, 0, 1, 0}, {0.5 + std::ldexp(1.0, -32), 1, 0, 1}};
  EXPECT_EQ(ComputeMaterialLengths(close.data(), close.data() + 2, 1.0, 0, 2, lengths.data()), 0U);
  EXPECT_LT(lengths[1], 0.0);
  EXPECT_GE(lengths[1], -1.0e-9);
  EXPECT_DOUBLE_EQ(lengths[0] + lengths[1], 1.0);

  // Material indices out of range are rejected before any length is written.
  EXPECT_EQ(ComputeMaterialLengths(nullptr, nullptr, 5.0, 2, 2, lengths.data()),
            HullSegmentTracer::INVALID_MATERIAL);
  EXPECT_EQ(lengths, std::vector<double>(2, 0.0));
  const std::vector<HullCrossing> bad_material = {{0.5, 0, 7, 0}};
  EXPECT_EQ(
    ComputeMaterialLengths(bad_material.data(), bad_material.data() + 1, 5.0, 0, 2, lengths.data()),
    HullSegmentTracer::INVALID_MATERIAL);
  EXPECT_EQ(lengths, std::vector<double>(2, 0.0));
}

TEST(HullSegmentTracerTest, VoxelReferenceCountsASharedFaceOnce)
{
  // Two unit voxels of material 0 side by side along x, and a segment of length 0.5 in the face
  // between them.
  const hull_test::VoxelModel model(2, 1, 1, Vector3(0.0, 0.0, 0.0), Vector3(1.0, 1.0, 1.0));
  const auto lengths = model.Lengths(Vector3(1.0, 0.25, 0.25), Vector3(1.0, 0.75, 0.25));
  ASSERT_EQ(lengths.size(), 2U);
  EXPECT_DOUBLE_EQ(lengths[0], 0.5);
  EXPECT_DOUBLE_EQ(lengths[1], 0.0);

  // Along an edge shared by four voxels, and on the outer faces of the grid.
  const hull_test::VoxelModel block(2, 2, 2, Vector3(0.0, 0.0, 0.0), Vector3(1.0, 1.0, 1.0));
  const auto edge = block.Lengths(Vector3(1.0, 1.0, 0.25), Vector3(1.0, 1.0, 1.75));
  EXPECT_DOUBLE_EQ(edge[0], 1.5);
  EXPECT_DOUBLE_EQ(edge[1], 0.0);
  const auto upper_face = block.Lengths(Vector3(2.0, 0.25, 0.25), Vector3(2.0, 1.75, 0.25));
  EXPECT_DOUBLE_EQ(upper_face[0], 1.5);
  EXPECT_DOUBLE_EQ(upper_face[1], 0.0);
  const auto lower_face = block.Lengths(Vector3(0.0, 0.25, 0.25), Vector3(0.0, 1.75, 0.25));
  EXPECT_DOUBLE_EQ(lower_face[0], 1.5);
  EXPECT_DOUBLE_EQ(lower_face[1], 0.0);
}

TEST(HullSegmentTracerTest, CreateAndBatchInterface)
{
  const auto model = hull_test::MakeDoglegVoxelModel();
  EXPECT_THROW(HullSegmentTracer::Create("embree", model.Hull(true)), std::invalid_argument);
  EXPECT_THROW(HullSegmentTracer::Create("bvh", nullptr), std::invalid_argument);

  // An empty hull is crossed by nothing.
  const auto empty =
    std::make_shared<MaterialHull>(std::vector<HullTriangle>{}, std::vector<unsigned int>{3});
  for (const auto* backend : backends)
  {
    const auto traced =
      TraceOne(*HullSegmentTracer::Create(backend, empty), Vector3(0.0), Vector3(1.0), 0);
    EXPECT_TRUE(traced.crossings.empty());
    EXPECT_EQ(traced.start_material, 0U);
    EXPECT_DOUBLE_EQ(traced.lengths[0], 1.0);
  }

  // A batch gives the same crossings as its segments traced one by one, and an empty batch and
  // a segment of zero length are valid.
  const auto tracer = HullSegmentTracer::Create("bvh", model.Hull(true));
  RandomPoints random(Vector3(-1.0, -1.0, -1.0), Vector3(1.0, 1.0, 1.0), 3);
  std::vector<HullSegment> segments;
  segments.reserve(51);
  for (int s = 0; s < 50; ++s)
    segments.push_back({random(), random()});
  segments.push_back({Vector3(0.1, 0.2, 0.3), Vector3(0.1, 0.2, 0.3)});

  HullCrossings batch;
  tracer->Trace(segments, {}, batch);
  ASSERT_EQ(batch.GetNumSegments(), segments.size());
  for (std::size_t s = 0; s < segments.size(); ++s)
  {
    HullCrossings single;
    tracer->Trace({segments[s]}, {}, single);
    ExpectSameCrossings(std::vector<HullCrossing>(batch.Begin(s), batch.End(s)), single.crossings);
  }
  EXPECT_EQ(batch.Begin(segments.size() - 1), batch.End(segments.size() - 1));

  tracer->Trace({}, {}, batch);
  EXPECT_EQ(batch.GetNumSegments(), 0U);
  EXPECT_TRUE(batch.crossings.empty());

  // The hierarchy has fewer boxes than twice the number of triangles.
  const BVHSegmentTracer bvh(model.Hull(true));
  EXPECT_GT(bvh.GetNumNodes(), 1U);
  EXPECT_LT(bvh.GetNumNodes(), 2U * model.Hull(true)->GetTriangles().size());
}

TEST(HullSegmentTracerTest, MeshHullMatchesVoxelReference)
{
  const auto grid = hull_test::BuildDoglegMesh();
  const auto model = hull_test::MakeDoglegVoxelModel();
  const auto hull = MaterialHull::Extract(*grid);
  const auto all_faces = MaterialHull::Extract(*grid, MaterialHull::FaceSelection::ALL_FACES);

  for (const auto* backend : backends)
  {
    const auto tracer = HullSegmentTracer::Create(backend, hull);
    const auto all_faces_tracer = HullSegmentTracer::Create(backend, all_faces);
    RandomPoints random(Vector3(-1.0, -1.0, -1.0), Vector3(1.0, 1.0, 1.0), 41);
    for (int s = 0; s < 500; ++s)
    {
      const Vector3 start = random();
      const Vector3 end = random();
      ExpectMatchesVoxelModel(*tracer, model, start, end, 1.0e-13);
      // Tracing against every cell face gives the same lengths: a face between two cells of
      // the same material changes nothing.
      ExpectMatchesVoxelModel(*all_faces_tracer, model, start, end, 1.0e-13);
    }
  }
}

TEST(HullSegmentTracerTest, MatchesCellWalkOnHexahedra)
{
  if (opensn::mpi_comm.size() != 1)
    GTEST_SKIP() << "The cell walk needs the whole mesh on one rank.";

  const auto grid = hull_test::BuildDoglegMesh();
  const auto hull = MaterialHull::Extract(*grid);
  const auto tracer = HullSegmentTracer::Create("bvh", hull);
  RandomPoints random(Vector3(-1.0, -1.0, -1.0), Vector3(1.0, 1.0, 1.0), 97);
  for (int s = 0; s < 300; ++s)
  {
    const Vector3 start = random();
    const Vector3 end = random();
    const auto end_block = FindBlockIDs(*grid, {end}).front();
    const auto traced = TraceOne(*tracer, start, end, hull->GetMaterialIndex(end_block));
    const auto walked = WalkCells(grid, start, end);
    ASSERT_NE(traced.start_material, HullSegmentTracer::INVALID_MATERIAL);
    for (std::uint32_t m = 0; m < hull->GetNumMaterials(); ++m)
    {
      const auto it = walked.find(hull->GetBlockIDs()[m]);
      EXPECT_NEAR(traced.lengths[m], it == walked.end() ? 0.0 : it->second, 1.0e-12);
    }
    EXPECT_NEAR(traced.lengths[hull->GetExteriorIndex()], 0.0, 1.0e-13);
  }
}

TEST(HullSegmentTracerTest, TetrahedralHullMatchesAllFacesAndCellWalk)
{
  const auto grid = BuildTwoMaterialTetMesh();
  const auto hull = MaterialHull::Extract(*grid);
  const auto all_faces = MaterialHull::Extract(*grid, MaterialHull::FaceSelection::ALL_FACES);
  ASSERT_LT(hull->GetTriangles().size(), all_faces->GetTriangles().size());

  const auto tracer = HullSegmentTracer::Create("bvh", hull);
  const auto brute_force = HullSegmentTracer::Create("brute_force", hull);
  const auto all_faces_tracer = HullSegmentTracer::Create("bvh", all_faces);

  const double side = 0.032;
  RandomPoints random(Vector3(0.01 * side, 0.01 * side, 0.01 * side),
                      Vector3(0.99 * side, 0.99 * side, 0.99 * side),
                      5);
  std::vector<Vector3> starts;
  std::vector<Vector3> ends;
  for (int s = 0; s < 300; ++s)
  {
    starts.push_back(random());
    ends.push_back(random());
  }
  const auto start_blocks = FindBlockIDs(*grid, starts);
  const auto end_blocks = FindBlockIDs(*grid, ends);

  double length_in_first = 0.0;
  double length_in_second = 0.0;
  for (std::size_t s = 0; s < starts.size(); ++s)
  {
    const auto end_material = hull->GetMaterialIndex(end_blocks[s]);
    const auto traced = TraceOne(*tracer, starts[s], ends[s], end_material);
    EXPECT_EQ(traced.start_material, hull->GetMaterialIndex(start_blocks[s]));
    length_in_first += traced.lengths[0];
    length_in_second += traced.lengths[1];
    EXPECT_NEAR(traced.lengths[2], 0.0, 1.0e-15 * side);
    EXPECT_NEAR(
      traced.lengths[0] + traced.lengths[1], (ends[s] - starts[s]).Norm(), 1.0e-13 * side);

    ExpectSameCrossings(traced.crossings,
                        TraceOne(*brute_force, starts[s], ends[s], end_material).crossings);

    // Every cell face, about ten times as many triangles.
    const auto all = TraceOne(*all_faces_tracer, starts[s], ends[s], end_material);
    EXPECT_EQ(all.start_material, traced.start_material);
    EXPECT_GE(all.crossings.size(), traced.crossings.size());
    for (std::size_t m = 0; m < traced.lengths.size(); ++m)
      EXPECT_NEAR(all.lengths[m], traced.lengths[m], 1.0e-13 * side);

    if (opensn::mpi_comm.size() == 1)
    {
      const auto walked = WalkCells(grid, starts[s], ends[s]);
      for (std::uint32_t m = 0; m < hull->GetNumMaterials(); ++m)
      {
        const auto it = walked.find(hull->GetBlockIDs()[m]);
        EXPECT_NEAR(traced.lengths[m], it == walked.end() ? 0.0 : it->second, 1.0e-11 * side);
      }
    }
  }
  // Both materials are sampled.
  EXPECT_GT(length_in_first, side);
  EXPECT_GT(length_in_second, side);
}

TEST(HullSegmentTracerTest, QuadraturePointsOfEveryCellMatchVoxelReference)
{
  // The points an uncollided calculation traces from: the volume quadrature points of every
  // cell and the quadrature points of its faces that look away from the source, which lie on a
  // hull facet when the face is a material interface or a boundary. The mesh is regular and the
  // source is at simple coordinates, so some paths pass exactly through an edge of the mesh: in
  // the xy plane the path from (-0.75, 0.625) to the source has a slope of -3/4 and goes
  // through the mesh edge at (-0.25, 0.25).
  struct Box
  {
    std::array<double, 3> lower, upper;
    unsigned int block_id;
  };
  const std::vector<Box> boxes = {{{-2.0, 0.25, -2.0}, {2.0, 0.75, 2.0}, 1},
                                  {{-0.5, 0.25, -0.25}, {0.25, 0.5, 0.5}, 2}};
  const Vector3 source(0.31, -0.17, 0.12);

  std::vector<double> nodes;
  for (int i = 0; i <= 8; ++i)
    nodes.push_back(-1.0 + 0.25 * i);
  const auto grid = BuildOrthogonalMesh({nodes, nodes, nodes});
  grid->SetUniformBlockID(0);
  hull_test::VoxelModel model(8, 8, 8, Vector3(-1.0, -1.0, -1.0), Vector3(0.25, 0.25, 0.25));
  for (const auto& box : boxes)
  {
    auto params = RPPLogicalVolume::GetInputParameters();
    ParameterBlock block;
    const char* lower_names[3] = {"xmin", "ymin", "zmin"};
    const char* upper_names[3] = {"xmax", "ymax", "zmax"};
    for (int axis = 0; axis < 3; ++axis)
    {
      block.AddParameter(lower_names[axis], box.lower[axis]);
      block.AddParameter(upper_names[axis], box.upper[axis]);
    }
    params.AssignParameters(block);
    grid->SetBlockIDFromLogicalVolume(RPPLogicalVolume(params), box.block_id, true);

    for (int k = 0; k < 8; ++k)
      for (int j = 0; j < 8; ++j)
        for (int i = 0; i < 8; ++i)
        {
          const Vector3 center = model.Center(i, j, k);
          if (center.x > box.lower[0] and center.x < box.upper[0] and center.y > box.lower[1] and
              center.y < box.upper[1] and center.z > box.lower[2] and center.z < box.upper[2])
            model.At(i, j, k) = static_cast<int>(box.block_id);
        }
  }

  const auto hull = MaterialHull::Extract(*grid);
  const auto tracer = HullSegmentTracer::Create("bvh", hull);
  const std::uint32_t source_material = MaterialIndex(model, source);
  const auto discretization = PieceWiseLinearDiscontinuous::New(grid, QuadratureOrder::FOURTH);

  std::size_t num_points = 0;
  std::size_t num_face_points_on_hull = 0;
  double worst_error = 0.0;
  const auto check = [&](const Cell& cell, const Vector3& point, const int face)
  {
    ++num_points;
    const auto traced = TraceOne(*tracer, point, source, source_material);
    const auto expected = model.Lengths(point, source);
    for (std::size_t m = 0; m < expected.size(); ++m)
    {
      // std::max would skip a NaN. Not ASSERT: every rank must reach the reductions below.
      const double error = std::abs(traced.lengths[m] - expected[m]);
      EXPECT_TRUE(std::isfinite(error)) << point.PrintStr() << " material " << m;
      worst_error = std::max(worst_error, std::isfinite(error) ? error : 1.0);
    }

    // A point in the cell starts in the material of the cell; a point on a face may also be
    // found on the far side of the face.
    const std::uint32_t cell_material = hull->GetMaterialIndex(cell.block_id);
    if (face < 0)
    {
      EXPECT_EQ(traced.start_material, cell_material) << point.PrintStr();
      return;
    }
    const auto& cell_face = cell.faces[face];
    const std::uint32_t far_material =
      cell_face.has_neighbor
        ? hull->GetMaterialIndex(grid->GetGlobalCell(cell_face.neighbor_id).block_id)
        : hull->GetExteriorIndex();
    EXPECT_TRUE(traced.start_material == cell_material or traced.start_material == far_material)
      << point.PrintStr();
    if (far_material != cell_material)
      ++num_face_points_on_hull;
  };

  for (const auto& cell : grid->GetLocalCells())
  {
    const auto& mapping = discretization->GetCellMapping(*cell);
    const auto volume_data = mapping.MakeVolumetricFiniteElementData();
    for (const auto qp : volume_data.GetQuadraturePointIndices())
      check(*cell, volume_data.QPointXYZ(qp), -1);
    for (std::size_t f = 0; f < cell->faces.size(); ++f)
    {
      if ((cell->faces[f].centroid - source).Dot(cell->faces[f].normal) <= 0.0)
        continue;
      const auto surface_data = mapping.MakeSurfaceFiniteElementData(f);
      for (const auto qp : surface_data.GetQuadraturePointIndices())
        check(*cell, surface_data.QPointXYZ(qp), static_cast<int>(f));
    }
  }

  // The lengths are sums of at most a few terms of order one.
  EXPECT_LT(worst_error, 1.0e-13);

  std::size_t total_points = 0;
  std::size_t total_face_points_on_hull = 0;
  mpi_comm.all_reduce(num_points, total_points, mpi::op::sum<std::size_t>());
  mpi_comm.all_reduce(
    num_face_points_on_hull, total_face_points_on_hull, mpi::op::sum<std::size_t>());
  // 512 cells with 264 volume points each. Along each axis a cell has one face that looks away
  // from the source, or two when the source lies between its two faces, which is the case of one
  // cell in eight: 512 (3 + 3 / 8) = 1728 faces of 24 points each.
  EXPECT_EQ(total_points, 512U * 264U + 1728U * 24U);
  EXPECT_GT(total_face_points_on_hull, 1000U);
}
