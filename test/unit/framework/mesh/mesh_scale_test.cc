// SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#include "framework/mesh/mesh_generator/from_file_mesh_generator.h"
#include "framework/mesh/mesh/mesh.h"
#include "framework/mesh/unpartitioned_mesh/unpartitioned_mesh.h"
#include "framework/parameters/parameter_block.h"
#include "framework/runtime.h"
#include <gtest/gtest.h>
#include <algorithm>
#include <cmath>
#include <filesystem>
#include <limits>
#include <memory>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

using namespace opensn;
namespace fs = std::filesystem;

namespace
{

InputParameters
FromFileParameters(const fs::path& file_name, double scale)
{
  ParameterBlock block;
  block.AddParameter("filename", file_name.string());
  block.AddParameter("scale", scale);
  auto params = FromFileMeshGenerator::GetInputParameters();
  params.AssignParameters(block);
  return params;
}

std::shared_ptr<UnpartitionedMesh>
ReadUnpartitioned(const fs::path& file_name, double scale)
{
  return FromFileMeshGenerator(FromFileParameters(file_name, scale))
    .GenerateUnpartitionedMesh(nullptr);
}

struct GlobalGeometry
{
  double volume = 0.0;
  std::vector<double> low;
  std::vector<double> high;
};

/// Total volume and bounding box of the local cells of all ranks.
GlobalGeometry
MeasureMesh(const Mesh& grid)
{
  const double inf = std::numeric_limits<double>::infinity();
  double volume = 0.0;
  std::vector<double> low(3, inf);
  std::vector<double> high(3, -inf);
  for (const auto& cell : grid.GetLocalCells())
  {
    volume += cell->volume;
    for (const auto vertex_id : cell->vertex_ids)
    {
      const auto& vertex = grid.GlobalVertex(vertex_id);
      for (int d = 0; d < 3; ++d)
      {
        low[d] = std::min(low[d], vertex[d]);
        high[d] = std::max(high[d], vertex[d]);
      }
    }
  }
  GlobalGeometry global;
  global.low.resize(3);
  global.high.resize(3);
  mpi_comm.all_reduce(volume, global.volume, mpi::op::sum<double>());
  for (int d = 0; d < 3; ++d)
  {
    mpi_comm.all_reduce(low[d], global.low[d], mpi::op::min<double>());
    mpi_comm.all_reduce(high[d], global.high[d], mpi::op::max<double>());
  }
  return global;
}

/// Expects that a equals b times the factor exactly in every component.
::testing::AssertionResult
ExactlyScaled(const Vector3& a, const Vector3& b, double factor)
{
  if (a.x == factor * b.x and a.y == factor * b.y and a.z == factor * b.z)
    return ::testing::AssertionSuccess();
  return ::testing::AssertionFailure()
         << a.PrintStr() << " is not " << factor << " times " << b.PrintStr();
}

} // namespace

// Every reader must give the same mesh with all coordinates multiplied by the scale. A factor of
// two is exact in floating point, so the scaled vertices, centroids and bounding box must equal
// twice the unscaled ones exactly. The files cover OBJ, gmsh 2.2 and 4.1 (ASCII and binary, 2D
// and 3D with boundary cells), VTU, ExodusII, EnSight Gold and OpenFOAM.
TEST(MeshScaleTest, FromFileScalesEveryFormat)
{
  const auto assets = fs::path(OPENSN_TEST_ROOT) / "assets" / "mesh";
  const auto foam =
    fs::path(OPENSN_TEST_ROOT) / "python" / "framework" / "mesh" / "openfoam_meshes" / "hex";
  const std::vector<fs::path> files = {assets / "square_mesh2x2_quads.obj",
                                       assets / "rectangular_2d_2mat_gmsh_v2.msh",
                                       assets / "rectangular_2d_2mat_gmsh_v4_binary.msh",
                                       assets / "gmsh_hybrid_v22.msh",
                                       assets / "gmsh_hybrid_v41.msh",
                                       assets / "gmsh_all_tets.vtu",
                                       assets / "brick.e",
                                       assets / "sphere.case",
                                       foam};
  constexpr double factor = 2.0;
  for (const auto& file : files)
  {
    SCOPED_TRACE(file.filename().string());
    const auto plain = ReadUnpartitioned(file, 1.0);
    const auto scaled = ReadUnpartitioned(file, factor);

    ASSERT_GT(plain->GetVertices().size(), 0U);
    ASSERT_EQ(scaled->GetVertices().size(), plain->GetVertices().size());
    for (size_t v = 0; v < plain->GetVertices().size(); ++v)
      EXPECT_TRUE(ExactlyScaled(scaled->GetVertices()[v], plain->GetVertices()[v], factor))
        << "vertex " << v;

    ASSERT_EQ(scaled->GetNumberOfCells(), plain->GetNumberOfCells());
    for (size_t c = 0; c < plain->GetNumberOfCells(); ++c)
      EXPECT_TRUE(ExactlyScaled(
        scaled->GetRawCells()[c]->centroid, plain->GetRawCells()[c]->centroid, factor))
        << "cell " << c;

    ASSERT_EQ(scaled->GetRawBoundaryCells().size(), plain->GetRawBoundaryCells().size());
    for (size_t c = 0; c < plain->GetRawBoundaryCells().size(); ++c)
      EXPECT_TRUE(ExactlyScaled(scaled->GetRawBoundaryCells()[c]->centroid,
                                plain->GetRawBoundaryCells()[c]->centroid,
                                factor))
        << "boundary cell " << c;

    const auto& box = plain->GetBoundingBox();
    const auto& scaled_box = scaled->GetBoundingBox();
    EXPECT_EQ(scaled_box.xmin, factor * box.xmin);
    EXPECT_EQ(scaled_box.xmax, factor * box.xmax);
    EXPECT_EQ(scaled_box.ymin, factor * box.ymin);
    EXPECT_EQ(scaled_box.ymax, factor * box.ymax);
    EXPECT_EQ(scaled_box.zmin, factor * box.zmin);
    EXPECT_EQ(scaled_box.zmax, factor * box.zmax);
  }
}

// A scaled mesh stores the same centroids as ComputeCentroids gives for its scaled vertices, also
// when the factor is inexact. The round-off bound of the CMFD coarse mesh relies on this.
TEST(MeshScaleTest, ScaledCentroidsAreMeansOfScaledVertices)
{
  const auto assets = fs::path(OPENSN_TEST_ROOT) / "assets" / "mesh";
  for (const auto& file : {assets / "rectangular_2d_2mat_gmsh_v2.msh",
                           assets / "gmsh_hybrid_v41.msh",
                           assets / "gmsh_all_tets.vtu"})
  {
    SCOPED_TRACE(file.filename().string());
    const auto mesh = ReadUnpartitioned(file, 0.1);
    std::vector<Vector3> centroids;
    for (const auto& cell : mesh->GetRawCells())
      centroids.push_back(cell->centroid);
    ASSERT_FALSE(centroids.empty());

    mesh->ComputeCentroids();
    for (size_t c = 0; c < centroids.size(); ++c)
      EXPECT_TRUE(ExactlyScaled(centroids[c], mesh->GetRawCells()[c]->centroid, 1.0))
        << "cell " << c;
  }
}

// The partitioned mesh of a scaled file has its extent multiplied by the scale and its volume by
// the scale to the power of the dimension. A factor of 0.1, as for a mesh in millimeters, is
// inexact in floating point, so the comparison allows round-off relative to the summed volume.
TEST(MeshScaleTest, FromFileScalesPartitionedMesh)
{
  const auto assets = fs::path(OPENSN_TEST_ROOT) / "assets" / "mesh";
  constexpr double factor = 0.1;
  for (const auto& [file, dimension] : std::vector<std::pair<fs::path, int>>{
         {assets / "square_mesh2x2_quads.obj", 2}, {assets / "gmsh_hybrid_v41.msh", 3}})
  {
    SCOPED_TRACE(file.filename().string());
    const auto plain = MeasureMesh(*FromFileMeshGenerator(FromFileParameters(file, 1.0)).Execute());
    const auto scaled =
      MeasureMesh(*FromFileMeshGenerator(FromFileParameters(file, factor)).Execute());

    ASSERT_GT(plain.volume, 0.0);
    EXPECT_NEAR(scaled.volume, plain.volume * std::pow(factor, dimension), 1.0e-12 * scaled.volume);
    for (int d = 0; d < 3; ++d)
    {
      const double extent = std::max(std::abs(plain.low[d]), std::abs(plain.high[d]));
      EXPECT_NEAR(scaled.low[d], factor * plain.low[d], 1.0e-15 * factor * extent);
      EXPECT_NEAR(scaled.high[d], factor * plain.high[d], 1.0e-15 * factor * extent);
    }
  }
}

// Vertices 3 and 9 touch at a point but have different OBJ IDs. The strip's north and
// south edges share IDs with the face. West uses duplicate coordinates, east slightly
// offset duplicates. The strip height falls inside the boundary matching tolerance.
TEST(MeshScaleTest, ObjBoundaryLinesKeepDistinctFaceVertices)
{
  const auto file = fs::path(OPENSN_TEST_ROOT) / "assets" / "mesh" / "thin_strip.obj";
  const auto mesh = ReadUnpartitioned(file, 1.0e5);
  ASSERT_EQ(mesh->GetRawCells().size(), 2U);
  const auto& strip = *mesh->GetRawCells()[0];
  const auto& triangle = *mesh->GetRawCells()[1];
  EXPECT_EQ(strip.vertex_ids, (std::vector<uint64_t>{0, 1, 2, 3}));
  EXPECT_EQ(triangle.vertex_ids, (std::vector<uint64_t>{4, 5, 6}));

  const auto& names = mesh->GetBoundaryNameMap();
  ASSERT_EQ(strip.faces.size(), 4U);
  EXPECT_EQ(strip.faces[0].neighbor, names.at("south"));
  EXPECT_EQ(strip.faces[1].neighbor, names.at("east"));
  EXPECT_EQ(strip.faces[2].neighbor, names.at("north"));
  EXPECT_EQ(strip.faces[3].neighbor, names.at("west"));
  for (const auto& face : triangle.faces)
    EXPECT_EQ(face.neighbor, names.at("outer"));
}

TEST(MeshScaleTest, FromFileRejectsInvalidScale)
{
  const auto file = fs::path(OPENSN_TEST_ROOT) / "assets" / "mesh" / "square_mesh2x2_quads.obj";
  for (const double scale : {0.0,
                             -1.0,
                             std::numeric_limits<double>::infinity(),
                             std::numeric_limits<double>::quiet_NaN()})
  {
    SCOPED_TRACE(scale);
    EXPECT_THROW(FromFileMeshGenerator{FromFileParameters(file, scale)}, std::invalid_argument);
  }
}

TEST(MeshScaleTest, UnpartitionedScaleRejectsInvalidFactor)
{
  UnpartitionedMesh mesh;
  for (const double factor : {0.0,
                              -2.0,
                              std::numeric_limits<double>::infinity(),
                              std::numeric_limits<double>::quiet_NaN()})
  {
    SCOPED_TRACE(factor);
    EXPECT_THROW(mesh.Scale(factor), std::invalid_argument);
  }
}
