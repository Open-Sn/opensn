#include "framework/mesh/logical_volume/surface_mesh_logical_volume.h"
#include "framework/mesh/surface_mesh/surface_mesh.h"
#include <gtest/gtest.h>
#include <array>
#include <filesystem>
#include <fstream>
#include <memory>
#include <string>
#include <unistd.h>
#include <utility>

using namespace opensn;
namespace fs = std::filesystem;

namespace
{

auto meshes_loc = fs::path(OPENSN_TEST_ROOT) / "assets" / "mesh";

}

TEST(SurfaceMeshTest, ImportOBJ)
{
  SurfaceMesh mesh;
  EXPECT_EQ(mesh.ImportFromOBJFile(meshes_loc / "test_surface1.obj"), 0);
  EXPECT_EQ(mesh.GetVertices().size(), 8);
  EXPECT_EQ(mesh.GetTriangles().size(), 6);

  mesh.UpdateInternalConnectivity();
  const auto& faces = mesh.GetTriangles();
  EXPECT_EQ(faces.at(0).e_index[0][2], 1);
  EXPECT_EQ(faces.at(0).e_index[0][3], 1);
  EXPECT_EQ(faces.at(1).e_index[1][2], 0);
  EXPECT_EQ(faces.at(1).e_index[1][3], 0);
}

TEST(SurfaceMeshTest, ImportOBJMissingFile)
{
  SurfaceMesh mesh;
  EXPECT_THROW(mesh.ImportFromOBJFile(meshes_loc / "does_not_exist.obj"), std::runtime_error);
}

namespace
{

/// Writes an OBJ file with the given text to a temporary path and returns the path.
fs::path
WriteOBJ(const std::string& name, const std::string& text)
{
  const auto path = fs::temp_directory_path() /
                    ("opensn_surface_mesh_" + name + "_" + std::to_string(getpid()) + ".obj");
  std::ofstream(path) << text;
  return path;
}

} // namespace

TEST(SurfaceMeshTest, ImportOBJFaceForms)
{
  // A face of plain vertex indices, with no normal records, and one with a leading plus sign.
  for (const auto& [name, face] :
       {std::pair{"plain", "f 1 2 3\n"}, std::pair{"plus", "f +1 +2 +3\n"}})
  {
    const auto path = WriteOBJ(name, std::string("v 0 0 0\nv 1 0 0\nv 0 1 0\n") + face);
    SurfaceMesh mesh;
    EXPECT_EQ(mesh.ImportFromOBJFile(path), 0);
    ASSERT_EQ(mesh.GetTriangles().size(), 1);
    EXPECT_EQ(mesh.GetTriangles().front().v_index[2], 2);
    fs::remove(path);
  }

  // A texture index without texture coordinates is rejected.
  const auto path = WriteOBJ("texture", "v 0 0 0\nv 1 0 0\nv 0 1 0\nf 1/1 2/1 3/1\n");
  SurfaceMesh mesh;
  EXPECT_THROW(mesh.ImportFromOBJFile(path), std::invalid_argument);
  fs::remove(path);
}

TEST(SurfaceMeshTest, ConnectivityAtSharedVertex)
{
  // A fan of four triangles around vertex 1. Each interior side has the neighbor across it, and
  // the outer sides have none.
  const auto path = WriteOBJ("fan",
                             "v 0 0 0\nv 1 0 0\nv 0 1 0\nv -1 0 0\nv 0 -1 0\n"
                             "f 1 2 3\nf 1 3 4\nf 1 4 5\nf 1 5 2\n");
  SurfaceMesh mesh;
  ASSERT_EQ(mesh.ImportFromOBJFile(path), 0);
  fs::remove(path);
  const auto& faces = mesh.GetTriangles();
  ASSERT_EQ(faces.size(), 4);
  for (int f = 0; f < 4; ++f)
  {
    EXPECT_EQ(faces[f].e_index[0][2], (f + 3) % 4);
    EXPECT_EQ(faces[f].e_index[0][3], 2);
    EXPECT_EQ(faces[f].e_index[1][2], -1);
    EXPECT_EQ(faces[f].e_index[2][2], (f + 1) % 4);
    EXPECT_EQ(faces[f].e_index[2][3], 0);
  }
}

TEST(SurfaceMeshTest, ReadGmshLineEndings)
{
  for (const std::string newline : {"\n", "\r\n"})
  {
    const auto path =
      fs::temp_directory_path() / ("opensn_surface_" + std::to_string(getpid()) + ".msh");
    {
      std::ofstream out(path, std::ios::binary);
      for (const auto* line : {"$MeshFormat",
                               "2.2 0 8",
                               "$EndMeshFormat",
                               "$Nodes",
                               "4",
                               "1 0 0 0",
                               "2 1 0 0",
                               "3 0 1 0",
                               "4 0 0 1",
                               "$EndNodes",
                               "$Elements",
                               "4",
                               "1 2 2 7 1 1 3 2",
                               "2 2 2 7 2 1 2 4",
                               "3 2 2 7 3 2 3 4",
                               "4 2 2 7 4 3 1 4",
                               "$EndElements"})
        out << line << newline;
    }
    SurfaceMesh skin;
    EXPECT_NO_THROW(skin.ImportFromMshFiles(path.c_str(), true));
    fs::remove(path);
    ASSERT_EQ(skin.GetPolygons().size(), 4U);
    EXPECT_EQ(skin.GetVertices().size(), 4U);
    for (const auto& face : skin.GetPolygons())
      for (const auto& edge : face->edges)
        EXPECT_GE(edge[2], 0);
  }
}

TEST(SurfaceMeshTest, ReadGmshSparseNodeTags)
{
  // The two surfaces differ only in the external vertex tags and record order.
  const std::array<std::string, 2> surfaces{
    "$Nodes\n5\n1 0 0 0\n2 1 0 0\n3 1 1 0\n4 0 1 0\n5 0.5 0.5 1\n$EndNodes\n"
    "$Elements\n5\n1 3 1 7 1 4 3 2\n2 2 1 7 1 2 5\n3 2 1 7 2 3 5\n"
    "4 2 1 7 3 4 5\n5 2 1 7 4 1 5\n$EndElements\n",
    "$Nodes\n5\n3 0 1 0\n17 0 0 0\n1 1 1 0\n81 1 0 0\n41 0.5 0.5 1\n$EndNodes\n"
    "$Elements\n5\n1 3 1 7 17 3 1 81\n2 2 1 7 17 81 41\n3 2 1 7 81 1 41\n"
    "4 2 1 7 1 3 41\n5 2 1 7 3 17 41\n$EndElements\n"};
  std::array<SurfaceMesh, 2> skins;
  for (size_t i = 0; i < skins.size(); ++i)
  {
    const auto path =
      fs::temp_directory_path() / ("opensn_sparse_surface_" + std::to_string(getpid()) + ".msh");
    std::ofstream(path) << "$MeshFormat\n2.2 0 8\n$EndMeshFormat\n" << surfaces[i];
    EXPECT_NO_THROW(skins[i].ImportFromMshFiles(path.c_str(), true));
    fs::remove(path);
    ASSERT_EQ(skins[i].GetVertices().size(), 5U);
    ASSERT_EQ(skins[i].GetPolygons().size(), 5U);
  }
  for (size_t j = 0; j < 5; ++j)
  {
    const auto& a = skins[0].GetPolygons()[j]->v_indices;
    const auto& b = skins[1].GetPolygons()[j]->v_indices;
    ASSERT_EQ(a.size(), b.size());
    for (size_t k = 0; k < a.size(); ++k)
      EXPECT_DOUBLE_EQ((skins[0].GetVertices().at(a[k]) - skins[1].GetVertices().at(b[k])).Norm(),
                       0.0);
  }
}

TEST(SurfaceMeshTest, ReadTriangleNumberingAndComments)
{
  for (const int first : {0, 1})
  {
    const auto name =
      (fs::temp_directory_path() / ("opensn_triangle_" + std::to_string(getpid()))).string();
    {
      std::ofstream node(name + ".1.node");
      node << "# square plate\n4 2 0 1\n"
           << first << " 0 0 1\n"
           << first + 1 << " 1 0 1\n"
           << "  # top edge\n\n"
           << first + 2 << " 1 1 1\n"
           << first + 3 << " 0 1 1\n";
      std::ofstream ele(name + ".1.ele");
      ele << "# two triangles\n2 3 0\n"
          << first << " " << first << " " << first + 1 << " " << first + 2 << " # lower\n"
          << first + 1 << " " << first << " " << first + 2 << " " << first + 3 << "\n";
    }
    SurfaceMesh mesh;
    EXPECT_NO_THROW(mesh.ImportFromTriangleFiles(name.c_str(), true));
    fs::remove(name + ".1.node");
    fs::remove(name + ".1.ele");
    ASSERT_EQ(mesh.GetVertices().size(), 4U);
    ASSERT_EQ(mesh.GetPolygons().size(), 2U);
    const auto& lower = *mesh.GetPolygons()[0];
    EXPECT_DOUBLE_EQ(lower.face_centroid.x, 2.0 / 3.0);
    EXPECT_DOUBLE_EQ(lower.face_centroid.y, 1.0 / 3.0);
    EXPECT_EQ(lower.edges[2][2], 1);
    EXPECT_EQ(mesh.GetPolygons()[1]->edges[0][2], 0);
  }
}

TEST(SurfaceMeshTest, LogicalVolumeThinFilm)
{
  // A closed rectangular foil. The short edges are less than one millionth of
  // a side face diagonal and must remain distinct during triangulation.
  const auto path = WriteOBJ("foil",
                             "v 0 0 0\nv 0 1 0\nv 0 1 1\nv 0 0 1\n"
                             "v 0.00000025 0 0\nv 0.00000025 1 0\n"
                             "v 0.00000025 1 1\nv 0.00000025 0 1\n"
                             "f 4 3 2 1\nf 5 6 7 8\nf 1 2 6 5\n"
                             "f 2 3 7 6\nf 3 4 8 7\nf 4 1 5 8\n");
  auto surface = std::make_shared<SurfaceMesh>();
  EXPECT_EQ(surface->ImportFromOBJFile(path), 0);
  fs::remove(path);
  ParameterBlock block("");
  block.AddParameter("surface_mesh", surface);
  auto params = SurfaceMeshLogicalVolume::GetInputParameters();
  params.AssignParameters(block);
  const SurfaceMeshLogicalVolume film(params);
  EXPECT_TRUE(film.Inside({1.25e-7, 0.5, 0.5}));
  EXPECT_TRUE(film.Inside({2.5e-7, 0.5, 0.5}));
  EXPECT_FALSE(film.Inside({3.e-7, 0.5, 0.5}));
  EXPECT_FALSE(film.Inside({1.e-7, 1.2, 0.5}));
}
