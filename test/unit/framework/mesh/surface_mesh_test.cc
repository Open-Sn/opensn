#include "framework/mesh/surface_mesh/surface_mesh.h"
#include <gtest/gtest.h>
#include <filesystem>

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
