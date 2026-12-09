// SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#include "gtest/gtest.h"
#include "test/unit/framework/mesh/hull_test_utils.h"
#include "framework/mesh/mesh/mesh.h"
#include "framework/mesh/raytrace/material_hull.h"
#include "framework/runtime.h"
#include <algorithm>
#include <cmath>
#include <filesystem>
#include <tuple>

using namespace opensn;

namespace
{

double
TriangleArea(const HullTriangle& triangle)
{
  const auto& v = triangle.vertices;
  return 0.5 * (v[1] - v[0]).Cross(v[2] - v[0]).Norm();
}

std::shared_ptr<Mesh>
BuildTetMesh()
{
  auto grid = BuildMeshFromFile(std::filesystem::path(OPENSN_TEST_ROOT) / "assets" / "mesh" /
                                "uncollided_cube_coarse.msh");
  grid->SetUniformBlockID(0);
  return grid;
}

} // namespace

// These tests run on every rank, and at 1, 2 and 4 ranks in CI. Each expectation is derived from
// the geometry and not from the partitioning, so passing at every rank count shows that the hull
// is the same for every partitioning and on every rank.

TEST(MaterialHullTest, HomogeneousMeshGivesOnlyBoundaryFaces)
{
  const unsigned int n = 3;
  const auto grid = BuildBoxMesh(2.0, n, -1.0);
  grid->SetUniformBlockID(7);
  const auto hull = MaterialHull::Extract(*grid);

  ASSERT_EQ(hull->GetBlockIDs(), std::vector<unsigned int>({7}));
  EXPECT_EQ(hull->GetNumMaterials(), 1U);
  EXPECT_EQ(hull->GetMaterialIndex(7), 0U);
  EXPECT_THROW(hull->GetMaterialIndex(3), std::invalid_argument);

  // Each of the 6 n^2 boundary quadrilaterals is split into four triangles.
  ASSERT_EQ(hull->GetTriangles().size(), 6U * n * n * 4U);
  double area = 0.0;
  for (const auto& triangle : hull->GetTriangles())
  {
    EXPECT_EQ(triangle.back_material, 0U);
    EXPECT_EQ(triangle.front_material, hull->GetExteriorIndex());
    area += TriangleArea(triangle);

    // The normal points out of the domain, which is centered at the origin.
    const auto& v = triangle.vertices;
    EXPECT_GT((v[1] - v[0]).Cross(v[2] - v[0]).Dot(v[0] + v[1] + v[2]), 0.0);
  }
  EXPECT_NEAR(area, 24.0, 1.0e-12);
  EXPECT_NEAR(hull->GetSize(), 2.0 * std::sqrt(3.0), 1.0e-14);
  EXPECT_TRUE(IsClosedSurface(*hull, 0));
}

TEST(MaterialHullTest, InterfacesMatchIndependentConstruction)
{
  const auto grid = BuildDoglegMesh();
  const auto hull = MaterialHull::Extract(*grid);
  const auto model = MakeDoglegVoxelModel();

  ASSERT_EQ(hull->GetBlockIDs(), model.BlockIDs());

  // The coordinates are multiples of 1/4, so the vertices and face centroids are exact and the
  // triangles can be compared exactly with those written down from the voxel description.
  const auto expected = MakeTriangleKeys(model.Triangles(true));
  const auto actual = MakeTriangleKeys(hull->GetTriangles());
  ASSERT_EQ(actual.size(), expected.size());
  EXPECT_TRUE(actual == expected);

  // No triangle is emitted twice, and none separates a material from itself.
  EXPECT_TRUE(std::adjacent_find(actual.begin(), actual.end()) == actual.end());
  for (const auto& triangle : hull->GetTriangles())
    EXPECT_NE(triangle.back_material, triangle.front_material);

  // The duct has 10 voxels of side 0.5, hence 60 voxel faces, of which 26 are between two duct
  // voxels. Of the other 34, 4 are on the domain boundary (2 at each end of the duct), 2 face the
  // column and 28 face the rest. Each voxel face has an area of 0.25.
  EXPECT_NEAR(InterfaceArea(*hull, 0, 1), 7.0, 1.0e-12);
  EXPECT_NEAR(InterfaceArea(*hull, 1, 2), 0.5, 1.0e-12);
  EXPECT_NEAR(InterfaceArea(*hull, 1, hull->GetExteriorIndex()), 1.0, 1.0e-12);
  for (std::uint32_t material = 0; material < hull->GetNumMaterials(); ++material)
    EXPECT_TRUE(IsClosedSurface(*hull, material));
}

TEST(MaterialHullTest, TrianglesAreSortedByOwner)
{
  const auto grid = BuildDoglegMesh();
  const auto hull = MaterialHull::Extract(*grid);
  const auto& triangles = hull->GetTriangles();
  EXPECT_TRUE(std::is_sorted(
    triangles.begin(),
    triangles.end(),
    [](const HullTriangle& a, const HullTriangle& b)
    { return std::tie(a.owner_cell, a.face, a.side) < std::tie(b.owner_cell, b.face, b.side); }));
  for (const auto& triangle : triangles)
    EXPECT_EQ(triangle.boundary_id == MaterialHull::NO_BOUNDARY,
              triangle.front_material != hull->GetExteriorIndex());
}

TEST(MaterialHullTest, AllFacesSelectionKeepsEveryFace)
{
  const unsigned int n = 4;
  const auto grid = BuildDoglegMesh();
  const auto hull = MaterialHull::Extract(*grid, MaterialHull::FaceSelection::ALL_FACES);

  // 3 n^2 (n + 1) faces, four triangles each.
  EXPECT_EQ(hull->GetTriangles().size(), 3U * n * n * (n + 1U) * 4U);
  EXPECT_EQ(hull->GetBlockIDs(), std::vector<unsigned int>({0, 1, 2}));
}

TEST(MaterialHullTest, TriangularFacesAreKeptWhole)
{
  const auto grid = BuildTetMesh();
  const auto hull = MaterialHull::Extract(*grid);

  // Count the boundary faces of the tetrahedra over all ranks.
  std::size_t local_boundary_faces = 0;
  for (const auto& cell : grid->GetLocalCells())
    for (const auto& face : cell->faces)
      if (not face.has_neighbor)
      {
        // Not ASSERT_EQ: every rank must reach the reduction below.
        EXPECT_EQ(face.vertex_ids.size(), 3U);
        ++local_boundary_faces;
      }
  std::size_t boundary_faces = 0;
  mpi_comm.all_reduce(local_boundary_faces, boundary_faces, mpi::op::sum<std::size_t>());

  // One triangle per face, whose vertices are those of the face.
  ASSERT_EQ(hull->GetTriangles().size(), boundary_faces);
  double area = 0.0;
  for (const auto& triangle : hull->GetTriangles())
  {
    EXPECT_EQ(triangle.side, 0U);
    area += TriangleArea(triangle);
  }
  // The mesh is a cube of side 0.032.
  EXPECT_NEAR(area, 6.0 * 0.032 * 0.032, 1.0e-15);
  EXPECT_TRUE(IsClosedSurface(*hull, 0));
}

TEST(MaterialHullTest, TetrahedralInterfaceIsClosed)
{
  const auto grid = BuildTetMesh();
  // An interface that follows the faces of the tetrahedra near the plane x = 0.016.
  auto params = RPPLogicalVolume::GetInputParameters();
  ParameterBlock block;
  block.AddParameter("xmin", -1.0);
  block.AddParameter("xmax", 0.016);
  block.AddParameter("infy", true);
  block.AddParameter("infz", true);
  params.AssignParameters(block);
  grid->SetBlockIDFromLogicalVolume(RPPLogicalVolume(params), 5, true);
  const auto hull = MaterialHull::Extract(*grid);

  ASSERT_EQ(hull->GetBlockIDs(), std::vector<unsigned int>({0, 5}));
  EXPECT_GT(InterfaceArea(*hull, 0, 1), 0.032 * 0.032);
  EXPECT_TRUE(IsClosedSurface(*hull, 0));
  EXPECT_TRUE(IsClosedSurface(*hull, 1));
  EXPECT_NEAR(
    InterfaceArea(*hull, 0, 2) + InterfaceArea(*hull, 1, 2), 6.0 * 0.032 * 0.032, 1.0e-15);
}

TEST(MaterialHullTest, RejectsInvalidInput)
{
  const auto planar_grid = BuildSquareMesh(2.0, 2, -1.0);
  EXPECT_THROW(MaterialHull::Extract(*planar_grid), std::invalid_argument);

  HullTriangle triangle;
  triangle.vertices = {Vector3(0.0, 0.0, 0.0), Vector3(1.0, 0.0, 0.0), Vector3(0.0, 1.0, 0.0)};
  triangle.back_material = 0;
  triangle.front_material = 3;
  EXPECT_THROW(MaterialHull({triangle}, {0, 1}), std::invalid_argument);
  EXPECT_THROW(MaterialHull({}, {1, 0}), std::invalid_argument);
  EXPECT_THROW(MaterialHull({}, {1, 1}), std::invalid_argument);

  const MaterialHull empty({}, {});
  EXPECT_EQ(empty.GetNumMaterials(), 0U);
  EXPECT_EQ(empty.GetSize(), 0.0);
}

TEST(MaterialHullTest, DegenerateTriangleIsFoundAtItsPoints)
{
  // A triangle with two equal vertices is the segment from (0, 0, 0) to (0, 1, 0).
  const Vector3 a(0.0, 0.0, 0.0);
  const Vector3 c(0.0, 1.0, 0.0);
  const Vector3 point(0.0, 0.5, 0.0);
  EXPECT_EQ((ClosestPointOnTriangle(point, a, a, c) - point).Norm(), 0.0);
  EXPECT_EQ((ClosestPointOnTriangle(Vector3(1.0, 0.5, 0.0), a, a, c) - point).Norm(), 0.0);
  // Three collinear vertices.
  EXPECT_EQ(
    (ClosestPointOnTriangle(Vector3(0.0, 2.0, 0.0), a, Vector3(0.0, 0.5, 0.0), c) - c).Norm(), 0.0);
  // A point far from collinear vertices, where the squared distances to the three edges round to
  // the same value: the projection on the longest edge.
  const Vector3 far_closest = ClosestPointOnTriangle(Vector3(1.5, 1.0e9, 0.0),
                                                     Vector3(0.0, 0.0, 0.0),
                                                     Vector3(1.0, 0.0, 0.0),
                                                     Vector3(2.0, 0.0, 0.0));
  EXPECT_EQ(far_closest.x, 1.5);
  EXPECT_EQ(far_closest.y, 0.0);
  EXPECT_EQ(far_closest.z, 0.0);

  // A thin triangle, 2^-30 wide at x = 1: the point is inside, so it is its own closest point,
  // while the closest point of a point beyond AB is on AB.
  const Vector3 thin_b(1.0, 0.0, 0.0);
  const Vector3 thin_c(1.0, std::ldexp(1.0, -30), 0.0);
  const Vector3 inside(0.75, 3.0 * std::ldexp(1.0, -33), 0.0);
  EXPECT_LE((ClosestPointOnTriangle(inside, a, thin_b, thin_c) - inside).Norm(), 1.0e-20);
  const Vector3 below(0.75, -1.0e-3, 0.0);
  const Vector3 on_ab = ClosestPointOnTriangle(below, a, thin_b, thin_c);
  EXPECT_EQ(on_ab.x, 0.75);
  EXPECT_EQ(on_ab.y, 0.0);

  HullTriangle triangle;
  triangle.vertices = {a, a, c};
  triangle.back_material = 0;
  triangle.front_material = 1;
  const MaterialHull hull({triangle}, {0});
  EXPECT_EQ(hull.FindTrianglesAt(point), std::vector<std::uint32_t>{0});
  EXPECT_TRUE(hull.FindTrianglesAt(Vector3(0.0, 1.5, 0.0)).empty());
}

TEST(MaterialHullTest, ClosestPointOfAZeroAreaTriangleIgnoresContraction)
{
  // The cross product of two equal edges is zero only if neither of its products is fused with
  // the subtraction; the midpoint of AB is then on the segment the triangle reduces to.
  const Vector3 a(0.0, 0.0, 0.0);
  const Vector3 b(0.1, 0.2, 0.3);
  const Vector3 midpoint = 0.5 * (a + b);
  EXPECT_LE((ClosestPointOnTriangle(midpoint, a, b, b) - midpoint).Norm(), 1.0e-16);

  HullTriangle triangle;
  triangle.vertices = {a, b, b};
  triangle.back_material = 0;
  triangle.front_material = 1;
  const MaterialHull hull({triangle}, {0});
  EXPECT_EQ(hull.FindTrianglesAt(midpoint), std::vector<std::uint32_t>{0});
}

TEST(MaterialHullTest, ThinRotatedTriangleIsFoundAtItsEdgesAndInside)
{
  // A triangle 1.75 long and 1.63e-9 high in a rotated plane. The normal of such a triangle loses
  // most of its digits to cancellation in the cross product, unless it is computed accurately.
  const Vector3 u = Vector3(1.0, 2.0, 3.0).Normalized();
  const Vector3 v = u.Cross(Vector3(0.3, -0.5, 0.8)).Normalized();
  const Vector3 origin(0.2, -0.7, 0.4);
  const auto InPlane = [&](const double x, const double y) { return origin + x * u + y * v; };
  const Vector3 a = InPlane(0.0, 0.0);
  const Vector3 b = InPlane(1.75, 0.0);
  const Vector3 c = InPlane(0.6, 1.63e-9);

  HullTriangle triangle;
  triangle.vertices = {a, b, c};
  triangle.back_material = 0;
  triangle.front_material = 1;
  const MaterialHull hull({triangle}, {0});
  const std::vector<Vector3> points = {
    0.5 * (a + b), 0.5 * (b + c), 0.5 * (c + a), (a + b + c) / 3.0, 0.25 * a + 0.75 * b};
  for (const auto& point : points)
  {
    EXPECT_LE((ClosestPointOnTriangle(point, a, b, c) - point).Norm(), 1.0e-14) << point.PrintStr();
    EXPECT_EQ(hull.FindTrianglesAt(point), std::vector<std::uint32_t>{0}) << point.PrintStr();
  }

  // A point off the plane still projects onto it.
  const Vector3 normal = u.Cross(v);
  const Vector3 above = points[3] + 1.0e-3 * normal;
  EXPECT_NEAR((ClosestPointOnTriangle(above, a, b, c) - above).Norm(), 1.0e-3, 1.0e-14);
}

TEST(MaterialHullTest, ClosestPointOfADistantPointIsOnTheNearestEdge)
{
  // Seen from 1e9 above the plane, the squared distances to the edges round to the same value;
  // the closest point is still the projection of the point on edge CA.
  const Vector3 closest = ClosestPointOnTriangle(Vector3(-0.5, -0.125, 1.0e9),
                                                 Vector3(0.0, 0.0, 0.0),
                                                 Vector3(1.0, 0.0, 0.0),
                                                 Vector3(-1.0, 1.0, 0.0));
  EXPECT_NEAR(closest.x, -0.1875, 1.0e-12);
  EXPECT_NEAR(closest.y, 0.1875, 1.0e-12);
  EXPECT_NEAR(closest.z, 0.0, 1.0e-12);
}

TEST(MaterialHullTest, EndPointExclusions)
{
  const auto model = MakeDoglegVoxelModel();
  const auto hull = model.Hull(true);

  // A point inside a voxel touches no triangle.
  EXPECT_TRUE(hull->FindEndPointExclusions(model.Center(0, 0, 0)).empty());

  // A corner of the domain touches one fan triangle of each of the three boundary faces there.
  const auto corner = hull->FindEndPointExclusions(Vector3(-1.0, -1.0, -1.0));
  EXPECT_EQ(corner.size(), 6U);
  EXPECT_TRUE(std::is_sorted(corner.begin(), corner.end()));
  for (const auto t : corner)
    EXPECT_EQ(hull->GetTriangles()[t].front_material, hull->GetExteriorIndex());

  // The centre of a boundary face touches its four fan triangles.
  EXPECT_EQ(hull->FindEndPointExclusions(Vector3(-1.0, -0.75, -0.75)).size(), 4U);

  // A point on the face between the duct (voxel 0,1,1) and the rest (voxel 0,0,1).
  EXPECT_THROW(hull->FindEndPointExclusions(Vector3(-0.8, -0.5, -0.3)), std::invalid_argument);
  EXPECT_FALSE(hull->FindTrianglesAt(Vector3(-0.8, -0.5, -0.3)).empty());

  // A triangle between two cells of one material, as in a hull of every face, is found at the
  // point but not excluded; a boundary triangle at the same point is.
  HullTriangle interior;
  interior.vertices = {Vector3(0.0, 0.0, 0.0), Vector3(1.0, 0.0, 0.0), Vector3(0.0, 1.0, 0.0)};
  interior.back_material = 0;
  interior.front_material = 0;
  HullTriangle boundary = interior;
  boundary.front_material = 1;
  const MaterialHull two({interior, boundary}, {5});
  const Vector3 shared(0.25, 0.25, 0.0);
  EXPECT_EQ(two.FindTrianglesAt(shared).size(), 2U);
  EXPECT_EQ(two.FindEndPointExclusions(shared), std::vector<std::uint32_t>{1});
}

TEST(MaterialHullTest, FaceEndPointExclusionsMatchTheWholeHull)
{
  // Points inside a face, as face quadrature points are: the triangles of the face alone give
  // the exclusions of a search of the whole hull.
  const auto grid = BuildDoglegMesh();
  const auto hull = MaterialHull::Extract(*grid);
  const auto& triangles = hull->GetTriangles();
  size_t num_boundary_points = 0;
  for (const auto& triangle : triangles)
  {
    const auto& v = triangle.vertices;
    for (const auto& point : {(v[0] + v[1] + v[2]) / 3.0, 0.7 * v[0] + 0.2 * v[1] + 0.1 * v[2]})
    {
      if (triangle.front_material == hull->GetExteriorIndex())
      {
        const auto expected = hull->FindEndPointExclusions(point);
        EXPECT_FALSE(expected.empty());
        EXPECT_EQ(hull->FindFaceEndPointExclusions(point, triangle.owner_cell, triangle.face),
                  expected);
        ++num_boundary_points;
      }
      else
      {
        EXPECT_THROW(hull->FindEndPointExclusions(point), std::invalid_argument);
        EXPECT_THROW(hull->FindFaceEndPointExclusions(point, triangle.owner_cell, triangle.face),
                     std::invalid_argument);
      }
    }
  }
  EXPECT_GT(num_boundary_points, 0U);
  // A face without triangles in the hull, such as one between two cells of one material.
  EXPECT_TRUE(hull->FindFaceEndPointExclusions(triangles.front().vertices[0], 1U << 30, 0).empty());

  // The binary search needs the order of Extract: a hull of the same triangles in another order
  // refuses the face lookup.
  std::vector<HullTriangle> reversed(triangles.rbegin(), triangles.rend());
  const MaterialHull unsorted(std::move(reversed), hull->GetBlockIDs());
  const auto& last = triangles.back();
  EXPECT_THROW(
    unsorted.FindFaceEndPointExclusions(
      (last.vertices[0] + last.vertices[1] + last.vertices[2]) / 3.0, last.owner_cell, last.face),
    std::logic_error);
}
