#include "gtest/gtest.h"
#include "test/unit/common/mesh_builders.h"
#include "framework/mesh/mesh/mesh.h"
#include "framework/mesh/mesh_generator/orthogonal_mesh_generator.h"
#include "framework/mesh/logical_volume/rpp_logical_volume.h"
#include "framework/parameters/parameter_block.h"
#include "framework/runtime.h"
#include <cmath>
#include <filesystem>
#include <functional>
#include <limits>
#include <stdexcept>
#include <string>
#include <utility>

using namespace opensn;

namespace
{

/// Helper for the PointInsideCellXD tests
void
TestPointInsideCell(const std::shared_ptr<Mesh> grid)
{
  // Centroid is contained within cell whose centroid it is
  for (const auto& cell : grid->GetLocalCells())
    for (const auto& other_cell : grid->GetLocalCells())
    {
      const auto same_cell = cell->global_id == other_cell->global_id;
      const auto within = grid->CheckPointInsideCell(*other_cell, cell->centroid);
      EXPECT_EQ(same_cell, within);
    }

  // Vertices are contained within cells
  for (const auto& cell : grid->GetLocalCells())
    for (const auto vi : cell->vertex_ids)
      for (const auto& other_cell : grid->GetLocalCells())
      {
        const auto has_vertex =
          std::find(other_cell->vertex_ids.begin(), other_cell->vertex_ids.end(), vi) !=
          other_cell->vertex_ids.end();
        const auto within = grid->CheckPointInsideCell(*other_cell, grid->GlobalVertex(vi));
        EXPECT_EQ(has_vertex, within);
      }

  // Face centroids are contained within cells (including neighbors)
  for (const auto& cell : grid->GetLocalCells())
    for (const auto& face : cell->faces)
      for (const auto& other_cell : grid->GetLocalCells())
      {
        const auto same_cell_or_neighbor =
          (cell->global_id == other_cell->global_id ||
           (face.has_neighbor && face.neighbor_id == other_cell->global_id));
        const auto within = grid->CheckPointInsideCell(*other_cell, face.centroid);
        EXPECT_EQ(same_cell_or_neighbor, within);
      }

  if (grid->GetDimension() > 1)
  {
    // Face edge centroids contained
    for (const auto& cell : grid->GetLocalCells())
      for (const auto& face : cell->faces)
        for (size_t side = 0; side < face.vertex_ids.size(); ++side)
        {
          const size_t sp1 = (side < (face.vertex_ids.size() - 1)) ? side + 1 : 0;
          const auto& v0 = grid->GlobalVertex(face.vertex_ids[side]);
          const auto& v1 = grid->GlobalVertex(face.vertex_ids[sp1]);
          const auto c = (v0 + v1) / 2.0;
          EXPECT_TRUE(grid->CheckPointInsideCell(*cell, c));
        }
  }

  if (grid->GetDimension() == 3)
  {
    // Tetrahedral centroids contained
    for (const auto& cell : grid->GetLocalCells())
    {
      for (const auto& face : cell->faces)
        for (size_t side = 0; side < face.vertex_ids.size(); ++side)
        {
          const size_t sp1 = (side < (face.vertex_ids.size() - 1)) ? side + 1 : 0;
          const auto& v0 = grid->GlobalVertex(face.vertex_ids[side]);
          const auto& v1 = face.centroid;
          const auto& v2 = grid->GlobalVertex(face.vertex_ids[sp1]);
          const auto& v3 = cell->centroid;
          const auto c = (v0 + v1 + v2 + v3) / 4.0;
          for (const auto& other_cell : grid->GetLocalCells())
          {
            const auto same_cell = cell->global_id == other_cell->global_id;
            const auto within = grid->CheckPointInsideCell(*other_cell, c);
            EXPECT_EQ(same_cell, within);
          }
        }
    }

    // Tetrahedral face centroids contained
    for (const auto& cell : grid->GetLocalCells())
      for (const auto& face : cell->faces)
        for (size_t side = 0; side < face.vertex_ids.size(); ++side)
        {
          const auto tet_face_vertices = grid->GetTetrahedralFaceVertices(*cell, face, side);
          for (const auto& v : tet_face_vertices)
            for (const auto& other_cell : grid->GetLocalCells())
            {
              const auto same_cell_or_neighbor =
                (cell->global_id == other_cell->global_id ||
                 (face.has_neighbor && face.neighbor_id == other_cell->global_id));
              const auto within = grid->CheckPointInsideCell(*other_cell, face.centroid);
              EXPECT_EQ(same_cell_or_neighbor, within);
            }
        }
  }
}

} // namespace

TEST(MeshTest, PointInsideCell1D)
{
  const auto grid_ptr = BuildOrthogonalMesh({{-1.0, -0.75, 0.0, 1.0, 2.0}});
  TestPointInsideCell(grid_ptr);
}

TEST(MeshTest, PointInsideCell2D)
{
  const auto grid_ptr = BuildOrthogonalMesh({{-1.0, -0.75, 0.0, 1.0}, {0.0, 0.5, 1.0}});
  TestPointInsideCell(grid_ptr);
}

TEST(MeshTest, PointInsideCell3D)
{
  const auto grid_ptr = BuildOrthogonalMesh({{-1.0, 1.0}, {0.0, 0.5, 1.0}, {-1.0, 0.0, 1.0}});
  TestPointInsideCell(grid_ptr);
}

// A point on a face shared by two cells must be inside at least one of them. The asset holds two
// tetrahedra from a mesh in cm whose shared face lies on the plane x + y = 31200, and the point is
// a dose-map Gauss point of that mesh that lies on the plane to round-off. With coordinates near
// 1.5e4, the signed distances to the face carry round-off of about 1e-11, and an absolute
// tolerance of 1e-12 rejected the point from both cells. Points 1e-6 cm off the face, far beyond
// the round-off, must be inside only the cell on their side.
TEST(MeshTest, PointOnSharedFace)
{
  if (mpi_comm.size() > 1)
    GTEST_SKIP() << "the test needs every cell of the mesh on one rank";
  const auto grid = BuildMeshFromFile(std::filesystem::path(OPENSN_TEST_ROOT) / "assets" / "mesh" /
                                      "tets_shared_face_cm.msh");
  ASSERT_EQ(grid->GetGlobalNumberOfCells(), 2);

  // The cell on each side of the plane: the one whose centroid has x + y below or above it.
  const Cell* below = nullptr;
  const Cell* above = nullptr;
  for (const auto& cell : grid->GetLocalCells())
    (cell->centroid.x + cell->centroid.y < 31200.0 ? below : above) = cell.get();
  ASSERT_NE(below, nullptr);
  ASSERT_NE(above, nullptr);

  const Vector3 on_face(0x1.b2dbc2ab962a0p+13, 0x1.0e121eaa34eb0p+14, 0x1.01bc2ab9629fcp+7);
  EXPECT_TRUE(grid->CheckPointInsideCell(*below, on_face) or
              grid->CheckPointInsideCell(*above, on_face));

  const Vector3 normal = Vector3(1.0, 1.0, 0.0).Normalized();
  const Vector3 beyond = on_face + normal * 1.0e-6;
  const Vector3 short_of = on_face - normal * 1.0e-6;
  EXPECT_TRUE(grid->CheckPointInsideCell(*above, beyond));
  EXPECT_FALSE(grid->CheckPointInsideCell(*below, beyond));
  EXPECT_TRUE(grid->CheckPointInsideCell(*below, short_of));
  EXPECT_FALSE(grid->CheckPointInsideCell(*above, short_of));
}

namespace
{

/// Checks a grid of points against the exact shape of a one-cell mesh, a polygon or its prism over
/// z in [0, 1]. No point is on the boundary, and some are far outside.
void
TestPointsAgainstShape(const std::string& file_name,
                       const std::function<bool(double, double)>& in_polygon)
{
  const auto path = std::filesystem::path(OPENSN_TEST_ROOT) / "assets" / "mesh" / file_name;
  const auto polygon = BuildMeshFromFile(path);
  const auto prism = BuildExtrudedMeshFromFile(path, 1.0, 1);
  ASSERT_EQ(polygon->GetLocalCellCount(), 1);
  ASSERT_EQ(prism->GetLocalCellCount(), 1);
  const auto& polygon_cell = polygon->GetLocalCell(0);
  const auto& prism_cell = prism->GetLocalCell(0);
  for (int i = 0; i < 41; ++i)
    for (int j = 0; j < 41; ++j)
    {
      const double x = -0.47 + 0.1 * i;
      const double y = -0.47 + 0.1 * j;
      const bool inside = in_polygon(x, y);
      EXPECT_EQ(polygon->CheckPointInsideCell(polygon_cell, {x, y, 0.0}), inside)
        << file_name << " " << x << " " << y;
      for (const double z : {-0.3, 0.01, 0.5, 0.97, 1.2})
        EXPECT_EQ(prism->CheckPointInsideCell(prism_cell, {x, y, z}),
                  inside and z > 0.0 and z < 1.0)
          << file_name << " " << x << " " << y << " " << z;
      // Points on the planes of the bottom and top faces are in the cell only if they are on them.
      for (const double z : {0.0, 1.0})
        EXPECT_EQ(prism->CheckPointInsideCell(prism_cell, {x, y, z}), inside)
          << file_name << " " << x << " " << y << " " << z;
    }

  // Every vertex and every point on an edge is within the cell.
  for (const auto& [grid, cell] :
       {std::pair{polygon.get(), &polygon_cell}, std::pair{prism.get(), &prism_cell}})
    for (const auto& face : cell->faces)
      for (std::size_t v = 0; v < face.vertex_ids.size(); ++v)
      {
        const auto& a = grid->GlobalVertex(face.vertex_ids[v]);
        const auto& b = grid->GlobalVertex(face.vertex_ids[(v + 1) % face.vertex_ids.size()]);
        for (const double s : {0.0, 0.1, 1.0 / 3.0, 0.5, 0.9})
          EXPECT_TRUE(grid->CheckPointInsideCell(*cell, a + s * (b - a)));
      }
}

} // namespace

// The average of the vertices of an L-shaped cell is outside the cell, and a U-shaped cell is not
// star-shaped about any point.
TEST(MeshTest, PointInsideNonConvexCell)
{
  if (opensn::mpi_comm.size() != 1)
    GTEST_SKIP() << "This test requires one MPI rank.";

  const auto in_l = [](double x, double y)
  { return x > 0.0 and y > 0.0 and x < 3.0 and y < 3.0 and (x < 1.0 or y < 1.0); };
  TestPointsAgainstShape("l_shaped_polygon.obj", in_l);
  TestPointsAgainstShape("l_shaped_polygon_split_edge.obj", in_l);
  TestPointsAgainstShape(
    "u_shaped_polygon.obj",
    [](double x, double y)
    { return x > 0.0 and y > 0.0 and x < 3.0 and y < 3.0 and (x < 1.0 or x > 2.0 or y < 1.0); });
}

// The cells of a mesh do not overlap and leave no gap. A point that is on no face is in exactly one
// cell, and a point on a shared face is in both of its cells. Some cells of the mesh are not
// convex.
TEST(MeshTest, PointInsideOneCellOfNonConvexMesh)
{
  if (opensn::mpi_comm.size() != 1)
    GTEST_SKIP() << "This test requires one MPI rank.";

  const auto path =
    std::filesystem::path(OPENSN_TEST_ROOT) / "assets" / "mesh" / "square2x2_partition_cyclic3.obj";
  for (const auto& grid : {BuildMeshFromFile(path), BuildExtrudedMeshFromFile(path, 0.8, 1)})
  {
    const double z = grid->GetDimension() == 3 ? 0.37 : 0.0;
    for (int i = 0; i < 60; ++i)
      for (int j = 0; j < 60; ++j)
      {
        const Vector3 point(-0.9871 + 0.0331 * i, -0.9853 + 0.0329 * j, z);
        int num_cells = 0;
        for (const auto& cell : grid->GetLocalCells())
          num_cells += grid->CheckPointInsideCell(*cell, point) ? 1 : 0;
        EXPECT_EQ(num_cells, 1) << point.PrintStr();
      }
    for (const auto& cell : grid->GetLocalCells())
      for (const auto& face : cell->faces)
      {
        if (face.vertex_ids.size() > 4)
          continue;
        EXPECT_TRUE(grid->CheckPointInsideCell(*cell, face.centroid));
        if (face.has_neighbor)
        {
          EXPECT_TRUE(
            grid->CheckPointInsideCell(grid->GetGlobalCell(face.neighbor_id), face.centroid));
        }
      }
  }
}

namespace
{

/// Helper for the PointInsideCellFaceXD tests
void
TestPointInsideCellFace(const std::shared_ptr<Mesh> grid)
{
  // Vertices contained within faces that have those vertices
  for (uint64_t vi = 0; vi < grid->GetGlobalVertexCount(); ++vi)
    for (const auto& cell : grid->GetLocalCells())
      for (std::size_t face_i = 0; face_i < cell->faces.size(); ++face_i)
      {
        const auto& face = cell->faces[face_i];
        const auto has_vertex =
          std::find(face.vertex_ids.begin(), face.vertex_ids.end(), vi) != face.vertex_ids.end();
        const auto within = grid->CheckPointInsideCellFace(*cell, face_i, grid->GlobalVertex(vi));
        EXPECT_EQ(has_vertex, within);
      }

  // Cell centroids not contained within any faces
  for (const auto& cell : grid->GetLocalCells())
    for (const auto& other_cell : grid->GetLocalCells())
    {
      for (std::size_t other_face_i = 0; other_face_i < other_cell->faces.size(); ++other_face_i)
        EXPECT_FALSE(grid->CheckPointInsideCellFace(*other_cell, other_face_i, cell->centroid));
    }

  if (grid->GetDimension() > 1)
  {
    // Face centroids contained within faces
    for (const auto& cell : grid->GetLocalCells())
      for (const auto& face : cell->faces)
        for (const auto& other_cell : grid->GetLocalCells())
          for (std::size_t other_face_i = 0; other_face_i < other_cell->faces.size();
               ++other_face_i)
          {
            const auto& other_face = other_cell->faces[other_face_i];
            const auto same_face = other_face.centroid.AbsoluteEquals(face.centroid);
            const auto within =
              grid->CheckPointInsideCellFace(*other_cell, other_face_i, face.centroid);
            EXPECT_EQ(same_face, within);
          }
  }

  if (grid->GetDimension() > 2)
  {
    // Face edge centroids contained within faces that have the vertices that contain the edge
    for (const auto& cell : grid->GetLocalCells())
      for (const auto& face : cell->faces)
        for (std::size_t i = 0; i < face.vertex_ids.size(); ++i)
        {
          const auto vi1 = face.vertex_ids[i];
          const auto vi2 =
            (i == face.vertex_ids.size() - 1) ? face.vertex_ids[0] : face.vertex_ids[i + 1];
          const auto edge_centroid = (grid->GlobalVertex(vi1) + grid->GlobalVertex(vi2)) / 2;
          for (const auto& other_cell : grid->GetLocalCells())
            for (std::size_t other_face_i = 0; other_face_i < other_cell->faces.size();
                 ++other_face_i)
            {
              const auto& other_face = other_cell->faces[other_face_i];
              const auto has_edges =
                (std::find(other_face.vertex_ids.begin(), other_face.vertex_ids.end(), vi1) !=
                 other_face.vertex_ids.end()) &&
                (std::find(other_face.vertex_ids.begin(), other_face.vertex_ids.end(), vi2) !=
                 other_face.vertex_ids.end());
              const auto within =
                grid->CheckPointInsideCellFace(*other_cell, other_face_i, edge_centroid);
              EXPECT_EQ(has_edges, within);
            }
        }
  }
}

} // namespace

TEST(MeshTest, PointInsideCellFace1D)
{
  if (opensn::mpi_comm.size() != 1)
    return;

  const auto grid_ptr = BuildOrthogonalMesh({{-1.0, 0.0, 1.0, 2.0}});
  TestPointInsideCellFace(grid_ptr);
}

TEST(MeshTest, PointInsideCellFace2D)
{
  const auto grid_ptr = BuildOrthogonalMesh({{-1.0, -0.75, 0.0}, {0.0, 0.5, 1.0}});
  TestPointInsideCellFace(grid_ptr);
}

TEST(MeshTest, PointInsideCellFace3D)
{
  const auto grid_ptr = BuildOrthogonalMesh({{-1.0, 1.0}, {0.0, 0.5, 1.0}, {-1.0, 0.0, 1.0}});
  TestPointInsideCellFace(grid_ptr);
}

TEST(MeshTest, PointInsideCellFaceTetrahedra)
{
  if (opensn::mpi_comm.size() != 1)
    return;

  // Triangular faces of general shape: the direction from the face centroid to the middle of an
  // edge is not normal to the edge.
  const auto grid_ptr = BuildMeshFromFile(std::filesystem::path(OPENSN_TEST_ROOT) / "assets" /
                                          "mesh" / "uncollided_cube_coarse.msh");
  TestPointInsideCellFace(grid_ptr);
}

namespace
{

/// Index of the face of the cell with the given outward normal.
std::size_t
FaceWithNormal(const Cell& cell, const Vector3& normal)
{
  for (std::size_t face_i = 0; face_i < cell.faces.size(); ++face_i)
    if (cell.faces[face_i].normal.AbsoluteEquals(normal, 1.0e-12))
      return face_i;
  ADD_FAILURE() << "The cell has no face with normal " << normal.PrintStr();
  return 0;
}

} // namespace

TEST(MeshTest, PointInsideCellEdgeTolerance)
{
  // The 1e-6 tolerance is a distance to the segment, independent of the edge length.
  const auto grid = BuildOrthogonalMesh({{0.0, 1.0, 101.0}, {0.0, 1.0, 2.0}});
  for (const auto& cell : grid->GetLocalCells())
  {
    const auto face_i = FaceWithNormal(*cell, Vector3(0.0, 1.0, 0.0));
    const auto& face = cell->faces[face_i];
    const auto at_distance = [&](double distance)
    {
      return grid->CheckPointInsideCellFace(*cell, face_i, face.centroid + distance * face.normal);
    };
    EXPECT_TRUE(at_distance(0.5e-6));
    EXPECT_TRUE(at_distance(-0.5e-6));
    EXPECT_FALSE(at_distance(2.0e-6));
    EXPECT_FALSE(at_distance(-2.0e-6));

    const auto& a = grid->GlobalVertex(face.vertex_ids[0]);
    const auto beyond = (a - face.centroid).Normalized();
    EXPECT_TRUE(grid->CheckPointInsideCellFace(*cell, face_i, a + 0.8e-6 * beyond));
    EXPECT_FALSE(grid->CheckPointInsideCellFace(*cell, face_i, a + 1.2e-6 * beyond));
  }
}

TEST(MeshTest, PointInsideCellFaceTolerance)
{
  // Four cells of size 2 x 1 x 1, so that every rank has one on up to four ranks. On the face
  // z = 1 of each cell, [x0, x0 + 2] x [y0, y0 + 1], the tolerance of the test is 1e-6, in the
  // direction normal to the face and in its plane.
  const auto grid_ptr = BuildOrthogonalMesh({{0.0, 2.0, 4.0}, {0.0, 1.0, 2.0}, {0.0, 1.0}});
  const double within = 0.5e-6;
  const double beyond = 2.0e-6;
  for (const auto& cell : grid_ptr->GetLocalCells())
  {
    const double x0 = cell->centroid.x - 1.0;
    const double y0 = cell->centroid.y - 0.5;
    const auto face_i = FaceWithNormal(*cell, Vector3(0.0, 0.0, 1.0));
    const auto on_face = [&](double dx, double dy, double z)
    { return grid_ptr->CheckPointInsideCellFace(*cell, face_i, Vector3(x0 + dx, y0 + dy, z)); };

    // Either side of the plane of the face
    EXPECT_TRUE(on_face(1.0, 0.5, 1.0 + within));
    EXPECT_TRUE(on_face(1.0, 0.5, 1.0 - within));
    EXPECT_FALSE(on_face(1.0, 0.5, 1.0 + beyond));
    EXPECT_FALSE(on_face(1.0, 0.5, 1.0 - beyond));

    // In the plane, either side of the edge dy = 0 and of the edge dx = 2
    EXPECT_TRUE(on_face(1.0, beyond, 1.0));
    EXPECT_TRUE(on_face(1.0, -within, 1.0));
    EXPECT_FALSE(on_face(1.0, -beyond, 1.0));
    EXPECT_TRUE(on_face(2.0 - beyond, 0.5, 1.0));
    EXPECT_TRUE(on_face(2.0 + within, 0.5, 1.0));
    EXPECT_FALSE(on_face(2.0 + beyond, 0.5, 1.0));

    // Beyond the vertex (2, 1), along the diagonal: the distance to the face decides, not the
    // distance to the line of each edge
    const double diagonal = std::sqrt(0.5);
    EXPECT_TRUE(on_face(2.0 + within * diagonal, 1.0 + within * diagonal, 1.0));
    EXPECT_FALSE(on_face(2.0 + beyond * diagonal, 1.0 + beyond * diagonal, 1.0));
    EXPECT_FALSE(on_face(2.0 + 0.9e-6, 1.0 + 0.9e-6, 1.0));

    // Out of the plane and out of the edge at once
    EXPECT_TRUE(on_face(1.0, -within, 1.0 + within));
    EXPECT_FALSE(on_face(1.0, -beyond, 1.0 + within));
    EXPECT_FALSE(on_face(1.0, -within, 1.0 + beyond));
  }
}

TEST(MeshTest, PointInsideCellFaceConcave)
{
  if (opensn::mpi_comm.size() != 1)
    return;

  // One cell: the L-shaped polygon (0,0), (3,0), (3,1), (1,1), (1,3), (0,3) extruded over
  // z in [0, 1]. Its top and bottom faces are concave, with a reflex vertex at (1, 1), and the
  // average of their vertices, (4/3, 4/3), is outside them.
  const auto grid_ptr = BuildExtrudedMeshFromFile(
    std::filesystem::path(OPENSN_TEST_ROOT) / "assets" / "mesh" / "l_shaped_polygon.obj", 1.0, 1);
  ASSERT_EQ(grid_ptr->GetLocalCells().size(), std::size_t(1));
  const auto& cell = *grid_ptr->GetLocalCells()[0];

  for (const double z : {0.0, 1.0})
  {
    const auto face_i = FaceWithNormal(cell, Vector3(0.0, 0.0, (z == 0.0) ? -1.0 : 1.0));
    ASSERT_EQ(cell.faces[face_i].vertex_ids.size(), std::size_t(6));
    const auto on_face = [&](double x, double y)
    { return grid_ptr->CheckPointInsideCellFace(cell, face_i, Vector3(x, y, z)); };

    // In the two arms and in the corner they share
    EXPECT_TRUE(on_face(1.5, 0.9));
    EXPECT_TRUE(on_face(2.9, 0.1));
    EXPECT_TRUE(on_face(0.9, 1.5));
    EXPECT_TRUE(on_face(0.1, 2.9));
    EXPECT_TRUE(on_face(0.5, 0.5));
    EXPECT_TRUE(on_face(0.999, 0.999));

    // In the notch, which the bounding box of the face contains
    EXPECT_FALSE(on_face(2.0, 2.0));
    EXPECT_FALSE(on_face(1.1, 1.1));
    EXPECT_FALSE(on_face(4.0 / 3.0, 4.0 / 3.0));
    EXPECT_FALSE(on_face(2.9, 1.1));
    EXPECT_FALSE(on_face(1.1, 2.9));

    // Outside the bounding box
    EXPECT_FALSE(on_face(-0.1, 0.5));
    EXPECT_FALSE(on_face(3.1, 0.5));
    EXPECT_FALSE(on_face(0.5, -0.1));
    EXPECT_FALSE(on_face(0.5, 3.1));

    // Either side of the edges that meet at the reflex vertex, and of that vertex
    EXPECT_TRUE(on_face(2.0, 1.0 + 0.5e-6));
    EXPECT_FALSE(on_face(2.0, 1.0 + 2.0e-6));
    EXPECT_TRUE(on_face(1.0 + 0.5e-6, 2.0));
    EXPECT_FALSE(on_face(1.0 + 2.0e-6, 2.0));
    EXPECT_TRUE(on_face(1.0 + 0.5e-6, 1.0 + 0.5e-6));
    EXPECT_FALSE(on_face(1.0 + 2.0e-6, 1.0 + 2.0e-6));

    // Vertices and middles of the edges
    const auto& vertex_ids = cell.faces[face_i].vertex_ids;
    for (std::size_t i = 0; i < vertex_ids.size(); ++i)
    {
      const auto& v1 = grid_ptr->GlobalVertex(vertex_ids[i]);
      const auto& v2 = grid_ptr->GlobalVertex(vertex_ids[(i + 1) % vertex_ids.size()]);
      EXPECT_TRUE(grid_ptr->CheckPointInsideCellFace(cell, face_i, v1));
      EXPECT_TRUE(grid_ptr->CheckPointInsideCellFace(cell, face_i, 0.5 * (v1 + v2)));
    }
  }

  // The vertices of one concave face are not on the other
  const auto bottom = FaceWithNormal(cell, Vector3(0.0, 0.0, -1.0));
  const auto top = FaceWithNormal(cell, Vector3(0.0, 0.0, 1.0));
  for (const auto vid : cell.faces[top].vertex_ids)
    EXPECT_FALSE(grid_ptr->CheckPointInsideCellFace(cell, bottom, grid_ptr->GlobalVertex(vid)));
}

namespace
{

/// RPP logical volume that is infinite in x and y and spans [zmin, zmax] in z.
std::shared_ptr<RPPLogicalVolume>
MakeZSlabVolume(double zmin, double zmax)
{
  auto params = RPPLogicalVolume::GetInputParameters();
  ParameterBlock block;
  block.AddParameter("infx", true);
  block.AddParameter("infy", true);
  block.AddParameter("zmin", zmin);
  block.AddParameter("zmax", zmax);
  params.AssignParameters(block);
  return std::make_shared<RPPLogicalVolume>(params);
}

/// Global number of boundary faces with their centroid at z that are named `name`.
int
CountNamedBoundaryFaces(const Mesh& grid, const std::string& name, double z)
{
  int local_count = 0;
  const auto& id_map = grid.GetBoundaryIDMap();
  for (const auto& cell : grid.GetLocalCells())
    for (const auto& face : cell->faces)
    {
      if (face.has_neighbor or std::fabs(face.centroid.z - z) > 1.0e-12)
        continue;
      const auto it = id_map.find(face.neighbor_id);
      if (it != id_map.end() and it->second == name)
        ++local_count;
    }
  int global_count = 0;
  mpi_comm.all_reduce(local_count, global_count, mpi::op::sum<int>());
  return global_count;
}

/// Checks that each ghost cell has `outside_id` if its centroid has z > 1 and `inside_id`
/// otherwise. Returns the global number of ghost cells with z > 1.
int
CheckGhostBlockIDs(const Mesh& grid, unsigned int outside_id, unsigned int inside_id)
{
  int local_count = 0;
  for (const auto ghost_id : grid.GetGhostGlobalIDs())
  {
    const auto& cell = grid.GetGlobalCell(ghost_id);
    const bool outside = cell.centroid.z > 1.0;
    EXPECT_EQ(cell.block_id, outside ? outside_id : inside_id);
    local_count += outside ? 1 : 0;
  }
  int global_count = 0;
  mpi_comm.all_reduce(local_count, global_count, mpi::op::sum<int>());
  return global_count;
}

} // namespace

TEST(MeshTest, SetBlockIDFromLogicalVolumeSense)
{
  // Eight cells of length 0.5 on [0, 4]; the volume holds the centroids of the first two.
  const auto grid = BuildLineMesh(4.0, 8, 0.0);
  grid->SetUniformBlockID(0);
  const auto volume = MakeZSlabVolume(0.0, 1.0);

  // sense = false selects the cells whose centroids are outside the volume, ghost cells too.
  grid->SetBlockIDFromLogicalVolume(*volume, 7, false);
  auto block_volumes = grid->ComputeVolumePerBlockID();
  EXPECT_EQ(block_volumes.size(), 2U);
  EXPECT_NEAR(block_volumes[0], 1.0, 1.0e-12);
  EXPECT_NEAR(block_volumes[7], 3.0, 1.0e-12);
  // Ghost cells outside the volume exist exactly when there are two or more ranks.
  EXPECT_EQ(CheckGhostBlockIDs(*grid, 7, 0) > 0, mpi_comm.size() > 1);

  // sense = true selects the cells whose centroids are inside the volume.
  grid->SetBlockIDFromLogicalVolume(*volume, 3, true);
  block_volumes = grid->ComputeVolumePerBlockID();
  EXPECT_EQ(block_volumes.size(), 2U);
  EXPECT_NEAR(block_volumes[3], 1.0, 1.0e-12);
  EXPECT_NEAR(block_volumes[7], 3.0, 1.0e-12);
  EXPECT_EQ(CheckGhostBlockIDs(*grid, 7, 3) > 0, mpi_comm.size() > 1);
}

TEST(MeshTest, SetBoundaryIDFromLogicalVolumeSense)
{
  // The boundary faces of the line mesh are at z = 0 and z = 4; the volume holds z = 0 only.
  const auto grid = BuildLineMesh(4.0, 8, 0.0);
  const auto volume = MakeZSlabVolume(-0.5, 0.5);

  // sense = false selects the boundary faces whose centroids are outside the volume.
  grid->SetBoundaryIDFromLogicalVolume(*volume, "outside_face", false);
  EXPECT_EQ(CountNamedBoundaryFaces(*grid, "outside_face", 0.0), 0);
  EXPECT_EQ(CountNamedBoundaryFaces(*grid, "outside_face", 4.0), 1);

  // sense = true selects the boundary faces whose centroids are inside the volume.
  grid->SetBoundaryIDFromLogicalVolume(*volume, "inside_face", true);
  EXPECT_EQ(CountNamedBoundaryFaces(*grid, "inside_face", 0.0), 1);
  EXPECT_EQ(CountNamedBoundaryFaces(*grid, "outside_face", 4.0), 1);
}

TEST(MeshTest, SetBoundaryIDFromInteriorLogicalVolumeSense)
{
  // The volume holds no boundary face, so sense = false selects both and sense = true none.
  const auto grid = BuildLineMesh(4.0, 8, 0.0);
  const auto volume = MakeZSlabVolume(1.0, 3.0);

  grid->SetBoundaryIDFromLogicalVolume(*volume, "outer", false);
  EXPECT_EQ(grid->GetBoundaryNameMap().count("outer"), 1U);
  EXPECT_EQ(CountNamedBoundaryFaces(*grid, "outer", 0.0), 1);
  EXPECT_EQ(CountNamedBoundaryFaces(*grid, "outer", 4.0), 1);

  grid->SetBoundaryIDFromLogicalVolume(*volume, "inner", true);
  EXPECT_EQ(grid->GetBoundaryNameMap().count("inner"), 0U);
  EXPECT_EQ(CountNamedBoundaryFaces(*grid, "outer", 0.0), 1);
  EXPECT_EQ(CountNamedBoundaryFaces(*grid, "outer", 4.0), 1);
}

namespace
{

/// Checks that each boundary face of each ghost cell is named `name(face)`. Returns the global
/// number of such faces.
template <typename NameOf>
int
CheckGhostBoundaryNames(const Mesh& grid, const NameOf& name)
{
  int local_count = 0;
  const auto& names = grid.GetBoundaryIDMap();
  for (const auto ghost_id : grid.GetGhostGlobalIDs())
    for (const auto& face : grid.GetGlobalCell(ghost_id).faces)
    {
      if (face.has_neighbor)
        continue;
      const auto it = names.find(face.neighbor_id);
      EXPECT_TRUE(it != names.end() and it->second == name(face));
      ++local_count;
    }
  int global_count = 0;
  mpi_comm.all_reduce(local_count, global_count, mpi::op::sum<int>());
  return global_count;
}

} // namespace

// The boundary setters give the boundary faces of ghost cells the IDs that their owners get.
TEST(MeshTest, BoundarySettersNameGhostFaces)
{
  const auto grid = BuildSquareMesh(2.0, 4, 0.0);
  // Ghost cells with boundary faces exist exactly when there are two or more ranks.
  const bool parallel = mpi_comm.size() > 1;

  grid->SetUniformBoundaryID("outer");
  EXPECT_EQ(CheckGhostBoundaryNames(*grid, [](const CellFace&) { return "outer"; }) > 0, parallel);

  grid->SetBoundaryIDFromLogicalVolume(*MakeZSlabVolume(-1.0, 1.0), "slab", true);
  EXPECT_EQ(CheckGhostBoundaryNames(*grid, [](const CellFace&) { return "slab"; }) > 0, parallel);

  grid->SetOrthogonalBoundaries();
  const auto orthogonal_name = [](const CellFace& face) -> std::string
  {
    const auto& n = face.normal;
    if (std::fabs(n.x) > 0.5)
      return n.x < 0.0 ? "xmin" : "xmax";
    return n.y < 0.0 ? "ymin" : "ymax";
  };
  EXPECT_EQ(CheckGhostBoundaryNames(*grid, orthogonal_name) > 0, parallel);
}

// SetOrthogonalBoundaries names each boundary face by its normal, so it needs every boundary face
// on the face of the bounding box that the normal points to. The re-entrant faces of an L-shaped
// domain are inside the box and are rejected on every rank. A box mesh is accepted.
TEST(MeshTest, SetOrthogonalBoundariesRejectsFacesInsideTheBox)
{
  const auto l_shape = BuildMeshFromFile(std::filesystem::path(OPENSN_TEST_ROOT) / "assets" /
                                         "mesh" / "l_shaped_quads.msh");
  EXPECT_THROW(l_shape->SetOrthogonalBoundaries(), std::runtime_error);

  const auto square = BuildSquareMesh(2.0, 4, 0.0);
  ASSERT_NO_THROW(square->SetOrthogonalBoundaries());
  const auto& names = square->GetBoundaryIDMap();
  for (const auto& cell : square->GetLocalCells())
    for (const auto& face : cell->faces)
      if (not face.has_neighbor)
      {
        EXPECT_TRUE(names.contains(face.neighbor_id));
      }
}

TEST(MeshTest, OrthogonalMeshRejectsNonFiniteCoordinates)
{
  const double nan = std::numeric_limits<double>::quiet_NaN();
  const double inf = std::numeric_limits<double>::infinity();
  for (const auto& nodes :
       std::vector<std::vector<double>>{{nan, 1.0}, {0.0, nan}, {-inf, 0.0}, {0.0, inf}})
  {
    auto params = OrthogonalMeshGenerator::GetInputParameters();
    ParameterBlock input;
    input.AddParameter("node_sets", std::vector<std::vector<double>>{nodes});
    params.AssignParameters(input);
    EXPECT_THROW(OrthogonalMeshGenerator generator(params), std::invalid_argument);
  }
}
