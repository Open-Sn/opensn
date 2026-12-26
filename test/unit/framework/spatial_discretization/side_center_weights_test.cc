// SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#include "gmock/gmock.h"
#include "test/unit/common/mesh_builders.h"

#include "framework/math/spatial_discretization/cell_mappings/finite_element/piecewise_linear/side_center_weights.h"
#include "framework/math/spatial_discretization/finite_element/piecewise_linear/piecewise_linear_continuous.h"
#include "framework/math/spatial_discretization/finite_element/piecewise_linear/piecewise_linear_discontinuous.h"
#include "framework/math/spatial_discretization/finite_element/unit_cell_matrices.h"
#include "framework/mesh/mesh/mesh.h"
#include "framework/runtime.h"

#include <algorithm>
#include <cmath>
#include <filesystem>
#include <memory>
#include <numeric>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

using namespace opensn;

namespace
{

using Points = std::vector<Vector3>;

/// Twice the signed areas of the triangles between the edges of a polygon and each of its vertices.
DenseMatrix<double>
PolygonMeasures(const Points& points)
{
  const size_t n = points.size();
  DenseMatrix<double> measures(n, n);
  for (size_t e = 0; e < n; ++e)
    for (size_t i = 0; i < n; ++i)
      measures(e, i) = (points[e] - points[i]).Cross(points[(e + 1) % n] - points[i]).z;
  return measures;
}

std::filesystem::path
MeshFile(const std::string& name)
{
  return std::filesystem::path(OPENSN_TEST_ROOT) / "assets" / "mesh" / name;
}

/// Smallest pivot of the Cholesky factorization of a symmetric matrix relative to its diagonal, or
/// -1 if a pivot is not positive and finite.
double
SmallestPivot(DenseMatrix<double> a)
{
  double smallest = 1.0;
  for (size_t k = 0; k < a.Rows(); ++k)
  {
    const double diagonal = a(k, k);
    for (size_t p = 0; p < k; ++p)
      a(k, k) -= a(k, p) * a(k, p);
    // std::min would drop a NaN.
    if (not std::isfinite(a(k, k)) or a(k, k) <= 0.0)
      return -1.0;
    smallest = std::min(smallest, a(k, k) / diagonal);
    a(k, k) = std::sqrt(a(k, k));
    for (size_t i = k + 1; i < a.Rows(); ++i)
    {
      for (size_t p = 0; p < k; ++p)
        a(i, k) -= a(i, p) * a(k, p);
      a(i, k) /= a(k, k);
    }
  }
  return smallest;
}

const Points l_shape = {{0, 0, 0}, {3, 0, 0}, {3, 1, 0}, {1, 1, 0}, {1, 3, 0}, {0, 3, 0}};

} // namespace

// Convex polygons, and non-convex polygons whose vertex average sees every edge, keep the average.
TEST(SideCenterWeights, UniformWhenNoSideIsInverted)
{
  for (const auto& points : {Points{{0, 0, 0}, {1, 0, 0}, {1, 1, 0}, {0, 1, 0}},
                             Points{{0, 0, 0}, {4, 0, 0}, {4, 4, 0}, {2, 3, 0}, {0, 4, 0}}})
  {
    const auto weights = SideCenterWeights(PolygonMeasures(points));
    ASSERT_EQ(weights.size(), points.size());
    for (const auto weight : weights)
      EXPECT_EQ(weight, 1.0 / static_cast<double>(points.size()));
  }
}

// The weights of an L-shape with arms of length 3 and width 1 satisfy the stationarity condition of
// the product of the areas and the weights: 1 / w_i + sum_k a_ki / m_k is the same for each node.
// The L-shape is symmetric about its diagonal, and so are the weights.
TEST(SideCenterWeights, MaximizesTheProductOnAnLShape)
{
  const auto measures = PolygonMeasures(l_shape);
  const auto w = SideCenterWeights(measures);
  ASSERT_EQ(w.size(), 6);
  EXPECT_NEAR(std::accumulate(w.begin(), w.end(), 0.0), 1.0, 1.0e-14);
  std::vector<double> gradient(6);
  for (size_t i = 0; i < 6; ++i)
    gradient[i] = 1.0 / w[i];
  for (size_t k = 0; k < 6; ++k)
  {
    double measure = 0.0;
    for (size_t i = 0; i < 6; ++i)
      measure += measures(k, i) * w[i];
    EXPECT_GT(measure, 0.1);
    for (size_t i = 0; i < 6; ++i)
      gradient[i] += measures(k, i) / measure;
  }
  for (size_t i = 0; i < 6; ++i)
  {
    EXPECT_GT(w[i], 0.0);
    EXPECT_NEAR(gradient[i], gradient[0], 1.0e-9 * gradient[0]);
  }
  EXPECT_NEAR(w[1], w[5], 1.0e-13);
  EXPECT_NEAR(w[2], w[4], 1.0e-13);
}

// The weights follow the nodes when the nodes are reordered or the polygon is stretched and moved.
TEST(SideCenterWeights, IndependentOfOrderAndCoordinates)
{
  const auto reference = SideCenterWeights(PolygonMeasures(l_shape));
  for (size_t shift = 0; shift < 6; ++shift)
  {
    Points points;
    for (size_t i = 0; i < 6; ++i)
    {
      const auto& p = l_shape[(i + shift) % 6];
      points.emplace_back(1.0e-3 * p.x + 5.0, 200.0 * p.y - 7.0 * p.x, 0.0);
    }
    const auto w = SideCenterWeights(PolygonMeasures(points));
    ASSERT_EQ(w.size(), 6);
    for (size_t i = 0; i < 6; ++i)
      EXPECT_NEAR(w[i], reference[(i + shift) % 6], 1.0e-10);
  }
}

// An arrowhead whose reflex vertex almost reaches the tip has a small set of valid centers. No
// point sees every edge of a U-shape, or of two triangles that touch at a point where the polygon
// has two vertices. A cell that has a basis therefore never touches itself.
TEST(SideCenterWeights, SmallAndEmptyKernels)
{
  for (const double depth : {0.9, 0.99, 0.999})
  {
    const Points arrow = {{-1, 0, 0}, {0, depth, 0}, {1, 0, 0}, {0, 1, 0}};
    const auto w = SideCenterWeights(PolygonMeasures(arrow));
    ASSERT_EQ(w.size(), 4);
    Vector3 center;
    for (size_t i = 0; i < 4; ++i)
      center += w[i] * arrow[i];
    EXPECT_NEAR(center.x, 0.0, 1.0e-12);
    EXPECT_GT(center.y, depth);
    EXPECT_LT(center.y, 1.0);
  }
  EXPECT_TRUE(
    SideCenterWeights(
      PolygonMeasures(
        {{0, 0, 0}, {3, 0, 0}, {3, 3, 0}, {2, 3, 0}, {2, 1, 0}, {1, 1, 0}, {1, 3, 0}, {0, 3, 0}}))
      .empty());
  EXPECT_TRUE(
    SideCenterWeights(
      PolygonMeasures({{0, 0, 0}, {2, 0, 0}, {1.5, 1, 0}, {2, 2, 0}, {0, 2, 0}, {1.5, 1, 0}}))
      .empty());
}

// On L-shaped polygons and prisms the mass matrix is positive definite, the basis reproduces linear
// functions, and the measures of the cells and faces are exact. With the vertex average as the
// center, the mass matrix is indefinite and Cell::volume and CellFace::area are too large.
TEST(MovedSideCenter, LShapedCells)
{
  if (opensn::mpi_comm.size() != 1)
    GTEST_SKIP() << "This test requires one MPI rank.";
  const double height = 0.7;
  for (const auto& [name, area] : std::vector<std::pair<std::string, double>>{
         {"l_shaped_polygon.obj", 5.0}, {"l_shaped_polygon_split_edge.obj", 5.0}})
    for (const auto& grid :
         {BuildMeshFromFile(MeshFile(name)), BuildExtrudedMeshFromFile(MeshFile(name), height, 1)})
    {
      const bool extruded = grid->GetDimension() == 3;
      const auto& cell = *grid->GetLocalCells().front();
      const double volume = extruded ? area * height : area;
      EXPECT_NEAR(cell.volume, volume, 1.0e-13 * volume);

      const std::shared_ptr<SpatialDiscretization> sdm = PieceWiseLinearDiscontinuous::New(grid);
      const auto& mapping = sdm->GetCellMapping(cell);
      EXPECT_GT((mapping.GetSideCenter() - cell.centroid).Norm(), 0.1);
      const auto matrices = ComputeUnitCellIntegrals(*sdm, cell);
      EXPECT_GT(SmallestPivot(matrices.intV_shapeI_shapeJ), 1.0e-3);

      const auto& nodes = mapping.GetNodeLocations();
      const size_t n = nodes.size();
      const auto linear = [](const Vector3& x) { return 1.0 + 2.0 * x.x - 3.0 * x.y + 0.5 * x.z; };
      double integral = 0.0;
      double energy = 0.0;
      double measure = 0.0;
      for (size_t i = 0; i < n; ++i)
      {
        measure += matrices.intV_shapeI(i);
        integral += matrices.intV_shapeI(i) * linear(nodes[i]);
        for (size_t j = 0; j < n; ++j)
          energy += linear(nodes[i]) * matrices.intV_gradshapeI_gradshapeJ(i, j) * linear(nodes[j]);
      }
      EXPECT_NEAR(measure, volume, 1.0e-13 * volume);
      // Both meshes are the L-shape with corner (0, 0), arms of length 3 and width 1. Its centroid
      // is at x = y = (3 * 1.5 + 2 * 0.5) / 5 = 1.1.
      const double mean = linear({1.1, 1.1, extruded ? 0.5 * height : 0.0});
      EXPECT_NEAR(integral, volume * mean, 1.0e-12 * volume);
      EXPECT_NEAR(energy, volume * (extruded ? 13.25 : 13.0), 1.0e-11 * volume);

      double probe = 0.0;
      Vector<double> values;
      const Vector3 point(0.4, 2.1, extruded ? 0.2 : 0.0);
      mapping.ShapeValues(point, values);
      for (size_t i = 0; i < n; ++i)
        probe += values(i) * linear(nodes[i]);
      EXPECT_NEAR(probe, linear(point), 1.0e-12);

      if (extruded)
        for (size_t f = 0; f < cell.faces.size(); ++f)
        {
          const auto& face = cell.faces[f];
          double face_area = 0.0;
          for (size_t i = 0; i < n; ++i)
            face_area += matrices.intS_shapeI[f](i);
          EXPECT_NEAR(face.area, face_area, 1.0e-13);
          if (std::fabs(face.normal.z) > 0.5)
          {
            EXPECT_NEAR(face.area, area, 1.0e-13);
            EXPECT_GT((mapping.GetFaceSideCenter(f) - face.centroid).Norm(), 0.1);
          }
        }
    }
}

// A cell or a face without a valid center is an error.
TEST(MovedSideCenter, RejectsCellsThatAreNotStarShaped)
{
  if (opensn::mpi_comm.size() != 1)
    GTEST_SKIP() << "This test requires one MPI rank.";
  const auto file = MeshFile("u_shaped_polygon.obj");
  for (const auto& grid : {BuildMeshFromFile(file), BuildExtrudedMeshFromFile(file, 1.0, 1)})
  {
    EXPECT_NEAR(grid->GetLocalCells().front()->volume, 7.0, 1.0e-13);
    EXPECT_THROW(PieceWiseLinearDiscontinuous::New(grid), std::invalid_argument);
  }
}

// Only the ranks that own or ghost the U-shaped cell at the end of the row find the error, but
// every rank must throw it. Otherwise the other ranks would wait in the next collective call.
TEST(MovedSideCenter, RejectsACellOnEveryRank)
{
  const auto grid = BuildMeshFromFile(MeshFile("u_shaped_polygon_row.obj"));
  ASSERT_EQ(grid->GetGlobalNumberOfCells(), 12);
  EXPECT_THROW(PieceWiseLinearDiscontinuous::New(grid), std::invalid_argument);
  EXPECT_THROW(PieceWiseLinearContinuous::New(grid), std::invalid_argument);
}

// The moved center of the polygon rounds onto an edge if it is added to the coordinates, which are
// near 2^52. The basis must use the center relative to a vertex.
TEST(MovedSideCenter, PolygonFarFromOrigin)
{
  if (opensn::mpi_comm.size() != 1)
    GTEST_SKIP() << "This test requires one MPI rank.";
  const auto grid = BuildMeshFromFile(MeshFile("l_shaped_polygon_far_from_origin.obj"));
  const std::shared_ptr<SpatialDiscretization> sdm = PieceWiseLinearDiscontinuous::New(grid);
  const auto& cell = *grid->GetLocalCells().front();
  const auto matrices = ComputeUnitCellIntegrals(*sdm, cell);
  EXPECT_GT(SmallestPivot(matrices.intV_shapeI_shapeJ), 1.0e-3);
  // The gradients divide by the areas of the sides. The integral of |grad u|^2 for u = x - 2 y is
  // five times the area, which is 11.
  const auto& nodes = sdm->GetCellMapping(cell).GetNodeLocations();
  const auto u = [&](size_t i)
  { return (nodes[i].x - nodes[0].x) - 2.0 * (nodes[i].y - nodes[0].y); };
  double energy = 0.0;
  for (size_t i = 0; i < nodes.size(); ++i)
    for (size_t j = 0; j < nodes.size(); ++j)
      energy += u(i) * matrices.intV_gradshapeI_gradshapeJ(i, j) * u(j);
  EXPECT_NEAR(energy, 55.0, 1.0e-11);
}

// The vertex average of the polygon is outside one of its edges by less than the rounding of its
// coordinates, which are near 2^30. The check of the faces must still find the inverted triangle.
// Otherwise the face keeps its center, and the prism is rejected.
TEST(MovedSideCenter, FaceFarFromOrigin)
{
  if (opensn::mpi_comm.size() != 1)
    GTEST_SKIP() << "This test requires one MPI rank.";
  const auto grid =
    BuildExtrudedMeshFromFile(MeshFile("concave_polygon_far_from_origin.obj"), 1.0, 1);
  std::shared_ptr<SpatialDiscretization> sdm;
  ASSERT_NO_THROW(sdm = PieceWiseLinearDiscontinuous::New(grid));
  const auto& cell = *grid->GetLocalCells().front();
  const auto matrices = ComputeUnitCellIntegrals(*sdm, cell);
  EXPECT_GT(SmallestPivot(matrices.intV_shapeI_shapeJ), 0.0);
}

// The two cells that share an L-shaped face must integrate over it with identical matrices, or
// particles that leave one cell would not all enter the other. The faces list their vertices in
// opposite directions.
TEST(MovedSideCenter, SharedFaceMatricesAreIdentical)
{
  if (opensn::mpi_comm.size() != 1)
    GTEST_SKIP() << "This test requires one MPI rank.";
  const auto grid = BuildExtrudedMeshFromFile(MeshFile("l_shaped_polygon.obj"), 1.0, 2);
  ASSERT_EQ(grid->GetLocalCellCount(), 2);
  const std::shared_ptr<SpatialDiscretization> sdm = PieceWiseLinearDiscontinuous::New(grid);
  size_t num_shared = 0;
  const auto& cell = *grid->GetLocalCells().front();
  for (size_t f = 0; f < cell.faces.size(); ++f)
  {
    if (not cell.faces[f].has_neighbor)
      continue;
    ++num_shared;
    const auto& other = grid->GetGlobalCell(cell.faces[f].neighbor_id);
    const size_t g = Mesh::MapCellFace(cell, other, f);
    const auto& mapping = sdm->GetCellMapping(cell);
    const auto& other_mapping = sdm->GetCellMapping(other);
    const auto matrices = ComputeUnitCellIntegrals(*sdm, cell);
    const auto other_matrices = ComputeUnitCellIntegrals(*sdm, other);
    const auto other_node = [&](size_t fi)
    {
      const auto vertex = cell.vertex_ids[mapping.MapFaceNode(f, fi)];
      const auto it = std::find(other.vertex_ids.begin(), other.vertex_ids.end(), vertex);
      return static_cast<size_t>(it - other.vertex_ids.begin());
    };
    EXPECT_EQ(other_mapping.GetNumFaceNodes(g), 6);
    for (size_t fi = 0; fi < 6; ++fi)
      for (size_t fj = 0; fj < 6; ++fj)
        EXPECT_NEAR(
          matrices.intS_shapeI_shapeJ[f](mapping.MapFaceNode(f, fi), mapping.MapFaceNode(f, fj)),
          other_matrices.intS_shapeI_shapeJ[g](other_node(fi), other_node(fj)),
          1.0e-14);
  }
  EXPECT_EQ(num_shared, 1);
}
