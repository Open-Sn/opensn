// SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#include "framework/mesh/io/mesh_io.h"
#include "framework/mesh/unpartitioned_mesh/unpartitioned_mesh.h"
#include <gtest/gtest.h>
#include <array>
#include <filesystem>
#include <memory>
#include <stdexcept>
#include <vector>

using namespace opensn;

namespace
{

std::shared_ptr<UnpartitionedMesh>
ReadMesh(const std::string& file_name)
{
  UnpartitionedMesh::Options options;
  options.file_name = std::filesystem::path(OPENSN_TEST_ROOT) / "assets" / "mesh" / file_name;
  return MeshIO::FromGmsh(options);
}

/**
 * Adds to a mesh a prism with its own vertices: the counterclockwise polygon `base` of the x-y
 * plane, extruded from z0 to z1. Its faces are ordered outward.
 */
void
AddPrism(UnpartitionedMesh& mesh,
         const std::vector<std::array<double, 2>>& base,
         const double z0,
         const double z1)
{
  auto& vertices = mesh.GetVertices();
  const auto first = static_cast<uint64_t>(vertices.size());
  const auto n = static_cast<uint64_t>(base.size());
  for (const double z : {z0, z1})
    for (const auto& p : base)
      vertices.emplace_back(p[0], p[1], z);
  auto cell = std::make_shared<UnpartitionedMesh::LightWeightCell>(CellType::POLYHEDRON,
                                                                   CellType::POLYHEDRON);
  std::vector<uint64_t> bottom;
  std::vector<uint64_t> top;
  for (uint64_t i = 0; i < n; ++i)
  {
    cell->vertex_ids.push_back(first + i);
    bottom.push_back(first + n - 1 - i);
    top.push_back(first + n + i);
  }
  for (uint64_t i = 0; i < n; ++i)
    cell->vertex_ids.push_back(first + n + i);
  cell->faces.emplace_back(bottom);
  cell->faces.emplace_back(top);
  for (uint64_t i = 0; i < n; ++i)
  {
    const uint64_t j = (i + 1) % n;
    cell->faces.emplace_back(
      std::vector<uint64_t>{first + i, first + j, first + n + j, first + n + i});
  }
  mesh.AddCell(cell);
}

/// Adds to a mesh a polygon with its own vertices, from the counterclockwise polygon `base`.
void
AddPolygon(UnpartitionedMesh& mesh, const std::vector<std::array<double, 2>>& base)
{
  auto& vertices = mesh.GetVertices();
  const auto first = static_cast<uint64_t>(vertices.size());
  const auto n = static_cast<uint64_t>(base.size());
  for (const auto& p : base)
    vertices.emplace_back(p[0], p[1], 0.0);
  auto cell =
    std::make_shared<UnpartitionedMesh::LightWeightCell>(CellType::POLYGON, CellType::POLYGON);
  for (uint64_t i = 0; i < n; ++i)
  {
    cell->vertex_ids.push_back(first + i);
    cell->faces.emplace_back(std::vector<uint64_t>{first + i, first + (i + 1) % n});
  }
  mesh.AddCell(cell);
}

/// Adds to a mesh a box with its own vertices.
void
AddBox(UnpartitionedMesh& mesh, const Vector3& low, const Vector3& high)
{
  AddPrism(
    mesh, {{low.x, low.y}, {high.x, low.y}, {high.x, high.y}, {low.x, high.y}}, low.z, high.z);
}

} // namespace

// Two tetrahedra on opposite sides of their shared face, and two triangles on opposite sides of
// their shared edge, are accepted and connected.
TEST(MeshQualityTest, ValidNeighborsAreConnected)
{
  for (const auto* file_name : {"two_tets_valid.msh", "two_triangles_valid.msh"})
  {
    SCOPED_TRACE(file_name);
    std::shared_ptr<UnpartitionedMesh> mesh;
    ASSERT_NO_THROW(mesh = ReadMesh(file_name));
    ASSERT_EQ(mesh->GetNumberOfCells(), 2);
    size_t num_connected_faces = 0;
    for (const auto& cell : mesh->GetRawCells())
      for (const auto& face : cell->faces)
        num_connected_faces += face.has_neighbor ? 1 : 0;
    EXPECT_EQ(num_connected_faces, 2);
  }
}

// The same two cells with the second one moved to the same side of the shared face as the first
// overlap it. Each cell is valid on its own, so only the connectivity can detect the fold.
TEST(MeshQualityTest, FoldedNeighborsAreRejected)
{
  EXPECT_THROW(ReadMesh("two_tets_folded.msh"), std::logic_error);
  EXPECT_THROW(ReadMesh("two_triangles_folded.msh"), std::logic_error);
}

// Building the connectivity of a folded mesh again after the error raises the error again, instead
// of skipping the faces that the first attempt connected.
TEST(MeshQualityTest, FoldIsRejectedOnRepeatedCall)
{
  auto mesh = std::make_shared<UnpartitionedMesh>();
  mesh->GetVertices() = {Vector3(0.0, 0.0, 0.0),
                         Vector3(1.0, 0.0, 0.0),
                         Vector3(0.0, 1.0, 0.0),
                         Vector3(0.0, 0.0, 1.0),
                         Vector3(0.2, 0.2, 0.5)};
  // Both tetrahedra have their apex above the base (0, 1, 2), so they overlap. Faces are
  // counterclockwise seen from outside.
  for (const uint64_t apex : {3, 4})
  {
    auto cell = std::make_shared<UnpartitionedMesh::LightWeightCell>(CellType::POLYHEDRON,
                                                                     CellType::TETRAHEDRON);
    cell->vertex_ids = {0, 1, 2, apex};
    for (const std::vector<uint64_t>& face :
         {std::vector<uint64_t>{0, 2, 1}, {0, 1, apex}, {1, 2, apex}, {0, apex, 2}})
      cell->faces.emplace_back(face);
    mesh->AddCell(cell);
  }
  EXPECT_THROW(mesh->BuildMeshConnectivity(), std::logic_error);
  EXPECT_THROW(mesh->BuildMeshConnectivity(), std::logic_error);
}

// A third tetrahedron on a face that two others already share is rejected, instead of leaving its
// copy of the face unconnected as if it were on the boundary.
TEST(MeshQualityTest, FaceOfThreeCellsIsRejected)
{
  EXPECT_THROW(ReadMesh("three_tets_shared_face.msh"), std::logic_error);
}

// Four tetrahedra on one face, with their apices above, below, above, and below it, form two pairs
// on opposite sides of the face. Neither pair is folded and no copy of the face is left
// unconnected, so the mesh is rejected only because the face belongs to four cells.
TEST(MeshQualityTest, FaceOfFourCellsIsRejected)
{
  EXPECT_THROW(ReadMesh("four_tets_shared_face.msh"), std::logic_error);
}

// A cell whose faces are ordered inward, a tetrahedron with negative volume or a clockwise
// triangle, is rejected.
TEST(MeshQualityTest, InvertedCellIsRejected)
{
  EXPECT_THROW(ReadMesh("tet_inverted.msh"), std::logic_error);
  EXPECT_THROW(ReadMesh("triangle_inverted.msh"), std::logic_error);
}

// A tetrahedron whose four vertices lie in one plane has zero volume and is rejected, although
// none of its edges is short.
TEST(MeshQualityTest, FlatCellIsRejected)
{
  EXPECT_THROW(ReadMesh("tet_flat.msh"), std::logic_error);
}

// A flat tetrahedron in a tilted plane, with vertices near 2^21 that are exactly coplanar, is
// rejected as well. Computed from absolute coordinates, its volume is a rounding residual of 1e-11
// to 1e-10, far above the tolerance, and the cell can pass as valid or be reported as inverted.
TEST(MeshQualityTest, FlatCellFarFromOriginIsRejected)
{
  EXPECT_THROW(ReadMesh("tet_flat_far.msh"), std::logic_error);
}

// A needle-shaped tetrahedron, with an edge of length sqrt(3) and a width of about 1e-6, has volume
// 1e-12. That is about 2e-13 of the cube of its longest edge, but its faces are thin, so the volume
// is far above the rounding error of its computation. The cell is valid and is accepted.
TEST(MeshQualityTest, NeedleCellIsAccepted)
{
  std::shared_ptr<UnpartitionedMesh> mesh;
  ASSERT_NO_THROW(mesh = ReadMesh("tet_thin.msh"));
  EXPECT_EQ(mesh->GetNumberOfCells(), 1);
}

// A cell next to two smaller cells whose shared vertex lies inside its edge or face (a hanging
// node) is not connected to them. Each cell is valid on its own, so only a comparison of the
// unconnected faces detects the crack, which would otherwise become a boundary inside the domain.
TEST(MeshQualityTest, HangingNodeIsRejected)
{
  for (const auto* file_name : {"two_quads_hanging_node.msh", "hexes_hanging_node.msh"})
  {
    SCOPED_TRACE(file_name);
    EXPECT_THROW(ReadMesh(file_name), std::logic_error);
  }
}

// The same domains with the large cell split as well are conforming: every pair of cells that
// touch shares a face.
TEST(MeshQualityTest, ConformingRefinementIsAccepted)
{
  for (const auto* file_name : {"two_quads_conforming.msh", "hexes_conforming.msh"})
  {
    SCOPED_TRACE(file_name);
    std::shared_ptr<UnpartitionedMesh> mesh;
    ASSERT_NO_THROW(mesh = ReadMesh(file_name));
    ASSERT_EQ(mesh->GetNumberOfCells(), 4);
    size_t num_connected_faces = 0;
    for (const auto& cell : mesh->GetRawCells())
      for (const auto& face : cell->faces)
        num_connected_faces += face.has_neighbor ? 1 : 0;
    // Four shared faces, each counted once by each of its cells.
    EXPECT_EQ(num_connected_faces, 8);
  }
}

// Two boxes side by side, offset along y, whose faces on the plane x = 1 overlap in a strip. No
// vertex of either face lies strictly inside the other and neither center lies in the other face,
// so the overlap is found from the area of the intersection. Offset further, so that the faces
// only touch along an edge, the boxes are accepted.
TEST(MeshQualityTest, StaggeredFacesAreRejected)
{
  auto overlapping = std::make_shared<UnpartitionedMesh>();
  AddBox(*overlapping, Vector3(0.0, 0.0, 0.0), Vector3(1.0, 3.0, 1.0));
  AddBox(*overlapping, Vector3(1.0, 2.0, 0.0), Vector3(2.0, 5.0, 1.0));
  EXPECT_THROW(overlapping->BuildMeshConnectivity(), std::logic_error);

  auto touching = std::make_shared<UnpartitionedMesh>();
  AddBox(*touching, Vector3(0.0, 0.0, 0.0), Vector3(1.0, 3.0, 1.0));
  AddBox(*touching, Vector3(1.0, 3.0, 0.0), Vector3(2.0, 5.0, 1.0));
  EXPECT_NO_THROW(touching->BuildMeshConnectivity());
}

// Two boxes whose faces on the plane x = 1 overlap only in a square 1e-4 wide at a corner. The
// overlap is small next to the faces but thousands of times wider than the tolerance, so the boxes
// are rejected.
TEST(MeshQualityTest, SmallCornerOverlapIsRejected)
{
  auto mesh = std::make_shared<UnpartitionedMesh>();
  AddBox(*mesh, Vector3(0.0, 0.0, 0.0), Vector3(1.0, 1.0, 1.0));
  AddBox(*mesh, Vector3(1.0, 0.9999, 0.9999), Vector3(2.0, 1.9999, 1.9999));
  EXPECT_THROW(mesh->BuildMeshConnectivity(), std::logic_error);
}

// Two prisms whose faces near the plane x = 1 are tilted by 4.999e-7 and 5.001e-7. The faces
// coincide to within 2e-10, far below the tolerance, although their normals differ. They are
// compared and rejected, however the normals round.
TEST(MeshQualityTest, NearlyParallelFacesAreCompared)
{
  const double tilt_a = 4.999e-7;
  const double tilt_b = 5.001e-7;
  auto mesh = std::make_shared<UnpartitionedMesh>();
  AddPrism(*mesh, {{0.0, 0.0}, {1.0, 0.0}, {1.0 + tilt_a, 1.0}, {0.0, 1.0}}, 0.0, 1.0);
  AddPrism(*mesh, {{1.0, 0.0}, {2.0, 0.0}, {2.0, 1.0}, {1.0 + tilt_b, 1.0}}, 0.0, 1.0);
  EXPECT_THROW(mesh->BuildMeshConnectivity(), std::logic_error);
}

// A unit square, and a quadrilateral whose sloped edge, from (-2, 4) to (2, 0), crosses the line
// x = 0 of the square's right edge at y = 2. The cells are at least 1 apart near the square, but
// the sloped edge faces the right edge, has its center on that line, and covers it when projected
// onto it. The faces are compared where they overlap, so the cells are accepted, in 2D and as
// prisms in 3D. So are two cells that touch along an edge and open into a wedge-shaped gap with a
// width of 1e-3 across the unit length of their faces.
TEST(MeshQualityTest, FacesApartOverTheirOverlapAreAccepted)
{
  const std::vector<std::array<double, 2>> square = {
    {-1.0, 0.0}, {0.0, 0.0}, {0.0, 1.0}, {-1.0, 1.0}};
  const std::vector<std::array<double, 2>> sloped = {
    {2.0, 0.0}, {3.0, 0.0}, {3.0, 4.0}, {-2.0, 4.0}};

  auto polygons = std::make_shared<UnpartitionedMesh>();
  polygons->SetDimension(2);
  AddPolygon(*polygons, square);
  AddPolygon(*polygons, sloped);
  EXPECT_NO_THROW(polygons->BuildMeshConnectivity());

  auto prisms = std::make_shared<UnpartitionedMesh>();
  AddPrism(*prisms, square, 0.0, 1.0);
  AddPrism(*prisms, sloped, 0.0, 1.0);
  EXPECT_NO_THROW(prisms->BuildMeshConnectivity());

  auto wedge = std::make_shared<UnpartitionedMesh>();
  AddPrism(*wedge, {{0.0, 0.0}, {1.0, 0.0}, {1.0, 1.0}, {0.0, 1.0}}, 0.0, 1.0);
  AddPrism(*wedge, {{1.0, 0.0}, {2.0, 0.0}, {2.0, 1.0}, {1.001, 1.0}}, 0.0, 1.0);
  EXPECT_NO_THROW(wedge->BuildMeshConnectivity());
}

// A prism with a U-shaped, concave bottom face, and a small box below it. The average of the
// U's vertices lies in its notch. A box below the notch touches the plane of the U only outside
// the U and is accepted. A box below an arm of the U overlaps the face and is rejected.
TEST(MeshQualityTest, ConcaveFaceIsComparedByItsArea)
{
  const std::vector<std::array<double, 2>> u_shape = {
    {0.0, 0.0}, {3.0, 0.0}, {3.0, 3.0}, {2.0, 3.0}, {2.0, 1.0}, {1.0, 1.0}, {1.0, 3.0}, {0.0, 3.0}};

  auto in_notch = std::make_shared<UnpartitionedMesh>();
  AddPrism(*in_notch, u_shape, 0.0, 1.0);
  AddBox(*in_notch, Vector3(1.25, 1.5, -1.0), Vector3(1.75, 2.0, 0.0));
  EXPECT_NO_THROW(in_notch->BuildMeshConnectivity());

  auto under_arm = std::make_shared<UnpartitionedMesh>();
  AddPrism(*under_arm, u_shape, 0.0, 1.0);
  AddBox(*under_arm, Vector3(0.25, 1.5, -1.0), Vector3(0.75, 2.0, 0.0));
  EXPECT_THROW(under_arm->BuildMeshConnectivity(), std::logic_error);
}
