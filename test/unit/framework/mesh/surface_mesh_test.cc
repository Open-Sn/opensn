#include "framework/mesh/surface_mesh/surface_mesh.h"
#include <gtest/gtest.h>
#include <filesystem>
#include <fstream>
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
