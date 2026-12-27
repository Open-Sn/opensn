#include "framework/mesh/io/mesh_io.h"
#include "framework/mesh/io/gmsh_section_line.h"
#include "framework/mesh/surface_mesh/surface_mesh.h"
#include "framework/mesh/unpartitioned_mesh/unpartitioned_mesh.h"
#include "framework/mesh/mesh/mesh.h"
#include "framework/runtime.h"
#include "test/unit/common/mesh_builders.h"
#include <gtest/gtest.h>
#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <iterator>
#include <limits>
#include <map>
#include <memory>
#include <set>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

using namespace opensn;
namespace fs = std::filesystem;

TEST(MeshIOTest, OpenFOAMProcessorDirectories)
{
  if (opensn::mpi_comm.size() != 1)
    return;
  const auto source =
    fs::path(OPENSN_TEST_ROOT) / "python" / "framework" / "mesh" / "openfoam_meshes" / "pyr";
  const auto now = std::chrono::steady_clock::now().time_since_epoch().count();
  const auto path = fs::temp_directory_path() / ("opensn_foam_paths_" + std::to_string(now));
  fs::create_directories(path / "postprocessor");
  try
  {
    UnpartitionedMesh::Options options;
    for (const auto* name : {"postprocessor/model", "preprocessor", "processor2Study"})
    {
      SCOPED_TRACE(name);
      fs::copy(source, path / name, fs::copy_options::recursive);
      options.file_name = path / name;
      EXPECT_EQ(MeshIO::FromOpenFOAM(options)->GetNumberOfCells(), 1);
    }
    for (const auto* name : {"processor0", "processors8", "processors8_0-3"})
    {
      SCOPED_TRACE(name);
      fs::copy(source, path / name, fs::copy_options::recursive);
      options.file_name = path / name;
      EXPECT_THROW(MeshIO::FromOpenFOAM(options), std::logic_error);
    }
    // A symbolic link to a processor directory names the same decomposed mesh.
    fs::create_directory_symlink(path / "processor0", path / "alias");
    options.file_name = path / "alias";
    EXPECT_THROW(MeshIO::FromOpenFOAM(options), std::logic_error);
    // A polyMesh link in a processor directory can point to a mesh outside it.
    fs::create_directories(path / "processor1" / "constant");
    fs::create_directory_symlink(path / "preprocessor" / "constant" / "polyMesh",
                                 path / "processor1" / "constant" / "polyMesh");
    options.file_name = path / "processor1";
    EXPECT_THROW(MeshIO::FromOpenFOAM(options), std::logic_error);
  }
  catch (...)
  {
    fs::remove_all(path);
    throw;
  }
  fs::remove_all(path);
}

TEST(MeshIOTest, OpenFOAMCaseWithFileExtension)
{
  if (opensn::mpi_comm.size() != 1)
    GTEST_SKIP() << "The fixture reads a single unpartitioned cell.";
  const auto source =
    fs::path(OPENSN_TEST_ROOT) / "python" / "framework" / "mesh" / "openfoam_meshes" / "pyr";
  const auto now = std::chrono::steady_clock::now().time_since_epoch().count();
  const auto path = fs::temp_directory_path() / ("opensn_foam_" + std::to_string(now) + ".case");
  fs::copy(source, path, fs::copy_options::recursive);
  try
  {
    // A trailing slash must not affect whether a directory is recognized.
    for (const auto& name : {path / "", path})
    {
      SCOPED_TRACE(name.string());
      const auto mesh = BuildMeshFromFile(name);
      EXPECT_EQ(mesh->GetLocalCellCount(), 1);
    }
  }
  catch (...)
  {
    fs::remove_all(path);
    throw;
  }
  fs::remove_all(path);
}

TEST(MeshIOTest, ReadOpenFOAMMeshes)
{
  auto meshes_loc =
    fs::path(OPENSN_TEST_ROOT) / "python" / "framework" / "mesh" / "openfoam_meshes";

  {
    UnpartitionedMesh::Options options;
    options.file_name = meshes_loc / "hex";
    auto mesh = MeshIO::FromOpenFOAM(options);
    ASSERT_TRUE(mesh != nullptr);
    EXPECT_EQ(mesh->GetVertices().size(), 1331);
    EXPECT_EQ(mesh->GetNumberOfCells(), 1000);
  }

  {
    UnpartitionedMesh::Options options;
    options.file_name = meshes_loc / "pyr";
    auto mesh = MeshIO::FromOpenFOAM(options);
    ASSERT_TRUE(mesh != nullptr);
    EXPECT_EQ(mesh->GetVertices().size(), 5);
    EXPECT_EQ(mesh->GetNumberOfCells(), 1);
  }

  {
    UnpartitionedMesh::Options options;
    options.file_name = meshes_loc / "tets";
    auto mesh = MeshIO::FromOpenFOAM(options);
    ASSERT_TRUE(mesh != nullptr);
    EXPECT_EQ(mesh->GetVertices().size(), 75);
    EXPECT_EQ(mesh->GetNumberOfCells(), 231);
  }

  {
    UnpartitionedMesh::Options options;
    options.file_name = meshes_loc / "wedge";
    auto mesh = MeshIO::FromOpenFOAM(options);
    ASSERT_TRUE(mesh != nullptr);
    EXPECT_EQ(mesh->GetVertices().size(), 231);
    EXPECT_EQ(mesh->GetNumberOfCells(), 100);
  }
}

// OpenFOAM Foundation 14 and OpenFOAM.com v2312 write short lists on a single line.
// A compact list must not consume the count or labels of the following zone.
TEST(MeshIOTest, ReadOpenFOAMCompactCellZones)
{
  if (opensn::mpi_comm.size() != 1)
    return;
  const auto source =
    fs::path(OPENSN_TEST_ROOT) / "python" / "framework" / "mesh" / "openfoam_meshes" / "wedge";
  const auto now = std::chrono::steady_clock::now().time_since_epoch().count();
  const auto path = fs::temp_directory_path() / ("opensn_zones_" + std::to_string(now));
  fs::copy(source, path, fs::copy_options::recursive);
  std::shared_ptr<UnpartitionedMesh> mesh;
  try
  {
    // The final three zones contain one, three and eight labels.
    std::ofstream file(path / "constant" / "polyMesh" / "cellZones");
    file << "4\n(base\n{\n    type cellZone;\n    cellLabels List<label>\n88\n(\n";
    for (int i = 0; i < 88; ++i)
      file << i << '\n';
    file << ");\n}\n"
            "liner\n{\n    cellLabels List<label> 1(88);\n}\n"
            "gap\n{\n    cellLabels List<label> 3(89 90 91);\n}\n"
            "outer\n{\n    cellLabels List<label> 8(92 93 94 95 96 97 98 99);\n}\n)\n";
    file.close();
    UnpartitionedMesh::Options options;
    options.file_name = path;
    mesh = MeshIO::FromOpenFOAM(options);
  }
  catch (...)
  {
    fs::remove_all(path);
    throw;
  }
  fs::remove_all(path);
  const auto& cells = mesh->GetRawCells();
  ASSERT_EQ(cells.size(), 100);
  for (size_t i = 0; i < cells.size(); ++i)
    EXPECT_EQ(cells[i]->block_id, i < 88 ? 0 : i < 89 ? 1 : i < 92 ? 2 : 3) << "cell " << i;
}

// Gmsh writes physical names between double quotes without escapes. A name without its closing
// quote is malformed.
TEST(MeshIOTest, GmshQuotedName)
{
  const std::array<std::pair<const char*, const char*>, 3> valid{
    {{R"( "outer wall" 3)", "outer wall"}, {R"("a\b")", R"(a\b)"}, {R"("")", ""}}};
  for (const auto& [text, expected] : valid)
  {
    SCOPED_TRACE(text);
    std::istringstream in(text);
    std::string name;
    EXPECT_TRUE(ReadGmshQuotedName(in, name));
    EXPECT_EQ(name, expected);
  }
  for (const auto* text : {R"("outer wall)", R"(outer)", R"(")", ""})
  {
    SCOPED_TRACE(text);
    std::istringstream in(text);
    std::string name;
    EXPECT_FALSE(ReadGmshQuotedName(in, name));
  }
}

// A negative list count must be rejected, not wrapped to a huge unsigned count that a uniform
// list would then try to fill.
TEST(MeshIOTest, ReadOpenFOAMMalformedCellLabelCount)
{
  if (opensn::mpi_comm.size() != 1)
    return;
  const auto source =
    fs::path(OPENSN_TEST_ROOT) / "python" / "framework" / "mesh" / "openfoam_meshes" / "wedge";
  const auto now = std::chrono::steady_clock::now().time_since_epoch().count();
  const auto path = fs::temp_directory_path() / ("opensn_negative_zone_" + std::to_string(now));
  fs::copy(source, path, fs::copy_options::recursive);
  // A count above the number of cells is rejected before a uniform list repeats its value. Values
  // after the declared count are rejected rather than skipped.
  for (const auto* list : {"-1{0}", "4000000000000{0}", "1(0 1)", "1{0 1}"})
  {
    SCOPED_TRACE(list);
    {
      std::ofstream file(path / "constant" / "polyMesh" / "cellZones");
      file << "1\n(base\n{\n    type cellZone;\n    cellLabels List<label> " << list << ";\n}\n)\n";
    }
    UnpartitionedMesh::Options options;
    options.file_name = path;
    EXPECT_THROW(MeshIO::FromOpenFOAM(options), std::logic_error);
  }
  fs::remove_all(path);
}

namespace
{

// Two adjacent unit cells. The first has image-data ordering (pixel or voxel).
// The second uses conventional perimeter ordering (quadrilateral or hexahedron).
void
CheckVTKImageCells(bool volume)
{
  if (opensn::mpi_comm.size() != 1)
    GTEST_SKIP() << "The image-cell fixture uses a serial mesh.";
  const auto now = std::chrono::steady_clock::now().time_since_epoch().count();
  const auto path =
    fs::temp_directory_path() / ("opensn_vtk_image_" + std::to_string(now) + ".vtu");
  {
    std::ofstream out(path);
    out << "<VTKFile type=\"UnstructuredGrid\" version=\"0.1\" byte_order=\"LittleEndian\">\n"
        << "<UnstructuredGrid><Piece NumberOfPoints=\"" << (volume ? 12 : 6)
        << "\" NumberOfCells=\"2\">\n"
        << R"(<CellData><DataArray type="Int32" Name="BlockID" format="ascii">)"
        << "0 1</DataArray></CellData>\n"
        << "<Points><DataArray type=\"Float64\" NumberOfComponents=\"3\" format=\"ascii\">\n";
    for (int z = 0; z <= (volume ? 1 : 0); ++z)
      for (int y = 0; y <= 1; ++y)
        for (int x = 0; x <= 2; ++x)
          out << x << " " << y << " " << z << "\n";
    out << "</DataArray></Points><Cells>\n"
        << R"(<DataArray type="Int64" Name="connectivity" format="ascii">)"
        << (volume ? "0 1 3 4 6 7 9 10  1 2 5 4 7 8 11 10" : "0 1 3 4  1 2 5 4") << "</DataArray>\n"
        << R"(<DataArray type="Int64" Name="offsets" format="ascii">)" << (volume ? "8 16" : "4 8")
        << "</DataArray>\n"
        << R"(<DataArray type="UInt8" Name="types" format="ascii">)" << (volume ? "11 12" : "8 9")
        << "</DataArray>\n"
        << "</Cells></Piece></UnstructuredGrid></VTKFile>\n";
  }

  std::shared_ptr<Mesh> grid;
  try
  {
    grid = BuildMeshFromFile(path);
  }
  catch (...)
  {
    fs::remove(path);
    throw;
  }
  fs::remove(path);

  ASSERT_EQ(grid->GetLocalCellCount(), 2);
  for (const auto& cell : grid->GetLocalCells())
  {
    EXPECT_EQ(cell->GetSubType(), volume ? CellType::HEXAHEDRON : CellType::QUADRILATERAL);
    EXPECT_NEAR(cell->volume, 1.0, 1.e-13);
    size_t neighbors = 0;
    for (const auto& face : cell->faces)
    {
      EXPECT_NEAR(face.normal.Dot(face.centroid - cell->centroid), 0.5, 1.e-13);
      if (face.has_neighbor)
      {
        ++neighbors;
        EXPECT_NEAR(face.centroid.x, 1.0, 1.e-13);
      }
    }
    EXPECT_EQ(neighbors, 1);
  }
}

} // namespace

TEST(MeshIOTest, ReadVTKPixelAndQuad)
{
  CheckVTKImageCells(false);
}

TEST(MeshIOTest, ReadVTKVoxelAndHex)
{
  CheckVTKImageCells(true);
}

TEST(MeshIOTest, ReadVTUMeshes)
{
  auto meshes_loc = fs::path(OPENSN_TEST_ROOT) / "assets" / "mesh";
  {
    UnpartitionedMesh::Options options;
    options.file_name = meshes_loc / "gmsh_all_hexes.vtu";
    auto mesh = MeshIO::FromVTU(options);
    ASSERT_TRUE(mesh != nullptr);
    EXPECT_EQ(mesh->GetVertices().size(), 18021);
    EXPECT_EQ(mesh->GetNumberOfCells(), 16764);
  }

  {
    UnpartitionedMesh::Options options;
    options.file_name = meshes_loc / "gmsh_all_tets.vtu";
    auto mesh = MeshIO::FromVTU(options);
    ASSERT_TRUE(mesh != nullptr);
    EXPECT_EQ(mesh->GetVertices().size(), 2566);
    EXPECT_EQ(mesh->GetNumberOfCells(), 11512);
  }
}

namespace
{

// Two triangles exported by separate ranks. The reverse cell ID
// ordering exercises remapping of the block labels along with the vertices.
std::shared_ptr<UnpartitionedMesh>
ReadPVTUWithIDs(const std::string& second_nodes, int second_cell, bool corner_only = false)
{
  const auto now = std::chrono::steady_clock::now().time_since_epoch().count();
  const auto path = fs::temp_directory_path() / ("opensn_pvtu_ids_" + std::to_string(now));
  fs::create_directories(path);
  std::shared_ptr<UnpartitionedMesh> mesh;
  try
  {
    std::ofstream(path / "mesh.pvtu")
      << R"(<VTKFile type="PUnstructuredGrid" version="0.1" byte_order="LittleEndian">
<PUnstructuredGrid GhostLevel="0">
  <PPointData GlobalIds="node"><PDataArray type="Int64" Name="node"/></PPointData>
  <PCellData GlobalIds="cell">
    <PDataArray type="Int64" Name="cell"/>
    <PDataArray type="Int32" Name="BlockID"/>
  </PCellData>
  <PPoints><PDataArray type="Float64" NumberOfComponents="3"/></PPoints>
  <Piece Source="first.vtu"/><Piece Source="second.vtu"/>
</PUnstructuredGrid></VTKFile>)";
    const auto* second_xyz = corner_only ? "1 0 0 2 0 0 2 1 0" : "1 0 0 1 1 0 0 1 0";
    for (const bool first : {true, false})
    {
      std::ofstream out(path / (first ? "first.vtu" : "second.vtu"));
      out << R"(<VTKFile type="UnstructuredGrid" version="0.1" byte_order="LittleEndian">
<UnstructuredGrid><Piece NumberOfPoints="3" NumberOfCells="1">
<PointData GlobalIds="node"><DataArray type="Int64" Name="node" format="ascii">)"
          << (first ? "91 15 62" : second_nodes) << R"(</DataArray></PointData>
<CellData GlobalIds="cell"><DataArray type="Int64" Name="cell" format="ascii">)"
          << (first ? 28 : second_cell)
          << R"(</DataArray><DataArray type="Int32" Name="BlockID" format="ascii">)"
          << (first ? 1 : 2) << R"(</DataArray></CellData>
<Points><DataArray type="Float64" NumberOfComponents="3" format="ascii">)"
          << (first ? "0 0 0 1 0 0 0 1 0" : second_xyz) << R"(</DataArray></Points>
<Cells>
<DataArray type="Int64" Name="connectivity" format="ascii">0 1 2</DataArray>
<DataArray type="Int64" Name="offsets" format="ascii">3</DataArray>
<DataArray type="UInt8" Name="types" format="ascii">5</DataArray>
</Cells></Piece></UnstructuredGrid></VTKFile>)";
    }
    UnpartitionedMesh::Options options;
    options.file_name = path / "mesh.pvtu";
    mesh = MeshIO::FromPVTU(options);
  }
  catch (...)
  {
    fs::remove_all(path);
    throw;
  }
  fs::remove_all(path);
  return mesh;
}

} // namespace

TEST(MeshIOTest, PVTUSharedGlobalPointIDs)
{
  if (opensn::mpi_comm.size() != 1)
    GTEST_SKIP() << "The test reads both PVTU pieces on one rank.";
  for (const bool shared : {false, true})
  {
    SCOPED_TRACE(shared);
    // A corner contact with distinct IDs must retain both vertices.
    const auto mesh = ReadPVTUWithIDs(shared ? "15 8 62" : "35 8 123", 4, not shared);
    EXPECT_EQ(mesh->GetVertices().size(), shared ? 4 : 6);
    const auto& cells = mesh->GetRawCells();
    ASSERT_EQ(cells.size(), 2);
    for (size_t c = 0; c < 2; ++c)
    {
      EXPECT_EQ(cells[c]->block_id, 2 - c);
      size_t neighbors = 0;
      for (const auto& face : cells[c]->faces)
        if (face.has_neighbor)
        {
          ++neighbors;
          EXPECT_EQ(face.neighbor, 1 - c);
        }
      EXPECT_EQ(neighbors, shared ? 1 : 0);
    }
  }
}

TEST(MeshIOTest, PVTUConflictingGlobalIDs)
{
  if (opensn::mpi_comm.size() != 1)
    GTEST_SKIP() << "The test reads both PVTU pieces on one rank.";
  // Node 91 has different coordinates on the two pieces.
  EXPECT_THROW(ReadPVTUWithIDs("91 8 62", 4), std::invalid_argument);
  EXPECT_THROW(ReadPVTUWithIDs("15 8 62", 28), std::invalid_argument);
  // Coincident edges with different IDs must still fail the conformity check.
  EXPECT_THROW(ReadPVTUWithIDs("35 8 123", 4), std::logic_error);
}

TEST(MeshIOTest, ExodusBoundarySideGeometry)
{
  if (opensn::mpi_comm.size() != 1)
    GTEST_SKIP() << "Exodus export requires serial execution.";

  // Compare the exact corners of every labeled face, independent of vertex
  // numbering, element order and face orientation. Use dyadic coordinates
  // or existing Exodus files so reader precision is the same on both sides.
  const auto surfaces = [](const Mesh& mesh)
  {
    using Corners = std::set<std::array<double, 3>>;
    std::multiset<std::pair<std::string, Corners>> result;
    for (const auto& cell : mesh.GetLocalCells())
      for (const auto& face : cell->faces)
        if (not face.has_neighbor)
        {
          Corners points;
          for (auto id : face.vertex_ids)
          {
            const auto& p = mesh.GlobalVertex(id);
            points.insert({p.x, p.y, p.z});
          }
          const auto& names = mesh.GetBoundaryIDMap();
          const auto name = names.find(face.neighbor_id);
          result.emplace(name == names.end() ? "" : name->second, points);
        }
    return result;
  };

  const auto assets = fs::path(OPENSN_TEST_ROOT) / "assets" / "mesh";
  for (const auto& grid : {BuildLineMesh(1., 2, 0.),
                           BuildBoxMesh(1., 2, 0.),
                           BuildSquareMesh(1., 2, 0.),
                           BuildMeshFromFile(assets / "two_triangles_valid.msh"),
                           BuildMeshFromFile(assets / "fuel_pyramid.e"),
                           BuildMeshFromFile(assets / "fuel_wedge.e")})
  {
    SCOPED_TRACE(grid->GetLocalCellCount());
    for (auto& cell : grid->GetLocalCells())
    {
      // Each Exodus element block must have just one cell type.
      cell->block_id = static_cast<unsigned int>(cell->GetSubType());
      for (size_t f = 0; f < cell->faces.size(); ++f)
        if (not cell->faces[f].has_neighbor)
        {
          grid->SetBoundaryName(f, "side" + std::to_string(f));
          cell->faces[f].neighbor_id = f;
        }
    }

    const auto expected = surfaces(*grid);
    const auto now = std::chrono::steady_clock::now().time_since_epoch().count();
    const auto path = fs::temp_directory_path() / ("opensn_sides_" + std::to_string(now) + ".e");
    std::shared_ptr<Mesh> loaded;
    try
    {
      MeshIO::ToExodusII(grid, path.string(), false, true);
      loaded = BuildMeshFromFile(path);
    }
    catch (...)
    {
      fs::remove(path);
      throw;
    }
    fs::remove(path);
    EXPECT_EQ(loaded->GetLocalCellCount(), grid->GetLocalCellCount());
    EXPECT_TRUE(surfaces(*loaded) == expected);
  }
}

TEST(MeshIOTest, ExodusDistinctCornerIDs)
{
  if (opensn::mpi_comm.size() != 1)
    GTEST_SKIP() << "Exodus export requires serial execution.";

  // Two boxes touch only at (1,1,1). Each has its own vertex at the contact.
  const auto grid = BuildBoxMesh(1., 1, 0.);
  auto& cells = grid->GetLocalCells();
  ASSERT_EQ(cells.size(), 1);
  cells.push_back(std::make_shared<Cell>(*cells.front()));
  for (uint64_t v = 0; v < 8; ++v)
    grid->AddGlobalVertex(v + 8, grid->GlobalVertex(v) + Vector3(1., 1., 1.));
  grid->SetGlobalVertexCount(16);
  for (uint64_t c = 0; c < 2; ++c)
  {
    grid->SetBoundaryName(c, "box" + std::to_string(c));
    cells[c]->global_id = c;
    cells[c]->local_id = c;
    cells[c]->block_id = 1;
    for (auto& v : cells[c]->vertex_ids)
      v += 8 * c;
    for (auto& face : cells[c]->faces)
    {
      face.neighbor_id = c;
      for (auto& v : face.vertex_ids)
        v += 8 * c;
    }
  }

  const auto now = std::chrono::steady_clock::now().time_since_epoch().count();
  const auto path = fs::temp_directory_path() / ("opensn_touch_" + std::to_string(now) + ".e");
  std::shared_ptr<UnpartitionedMesh> mesh;
  try
  {
    MeshIO::ToExodusII(grid, path.string(), false, true);
    UnpartitionedMesh::Options options;
    options.file_name = path;
    mesh = MeshIO::FromExodusII(options);
  }
  catch (...)
  {
    fs::remove(path);
    throw;
  }
  fs::remove(path);
  EXPECT_EQ(mesh->GetVertices().size(), 16);
  ASSERT_EQ(mesh->GetRawCells().size(), 2);
  for (size_t c = 0; c < 2; ++c)
  {
    const auto expected = mesh->GetBoundaryNameMap().at("box" + std::to_string(c));
    const auto& faces = mesh->GetRawCells()[c]->faces;
    ASSERT_EQ(faces.size(), 6);
    for (const auto& face : faces)
    {
      EXPECT_FALSE(face.has_neighbor);
      EXPECT_EQ(face.neighbor, expected);
    }
  }
}

// gmsh_hybrid_*.msh, made by test/assets/mesh/gmsh_hybrid.py, hold tetrahedra, hexahedra, prisms,
// and pyramids filling [0, 2] x [0, 1] x [0, 1] and [1, 2] x [0, 1] x [1, 1.5]: volume 2.5,
// boundary area 12. The same mesh is read from MSH 2.2, MSH 4.1 ASCII, and MSH 4.1 binary files.
// A prism or pyramid with a wrong face order would have an inward face, a non-positive volume,
// or a face that does not match its neighbor's, which would add to the boundary area.
TEST(MeshIOTest, ReadGmshPrismsAndPyramids)
{
  if (opensn::mpi_comm.size() != 1)
    return;
  const auto meshes_loc = fs::path(OPENSN_TEST_ROOT) / "assets" / "mesh";
  for (const auto* name :
       {"gmsh_hybrid_v22.msh", "gmsh_hybrid_v41.msh", "gmsh_hybrid_v41_binary.msh"})
  {
    SCOPED_TRACE(name);
    const auto grid = BuildMeshFromFile(meshes_loc / name);
    std::map<CellType, size_t> counts;
    double volume = 0.0;
    double boundary_area = 0.0;
    uint64_t outer_id = std::numeric_limits<uint64_t>::max();
    for (const auto& [id, boundary_name] : grid->GetBoundaryIDMap())
      if (boundary_name == "outer")
        outer_id = id;
    ASSERT_NE(outer_id, std::numeric_limits<uint64_t>::max());
    for (const auto& cell : grid->GetLocalCells())
    {
      ++counts[cell->GetSubType()];
      EXPECT_GT(cell->volume, 0.0);
      volume += cell->volume;
      for (const auto& face : cell->faces)
      {
        EXPECT_GT((face.centroid - cell->centroid).Dot(face.normal), 0.0)
          << "inward face on cell " << cell->global_id;
        if (not face.has_neighbor)
        {
          EXPECT_EQ(face.neighbor_id, outer_id);
          boundary_area += face.area;
        }
      }
    }
    EXPECT_EQ(counts[CellType::TETRAHEDRON], 340);
    EXPECT_EQ(counts[CellType::HEXAHEDRON], 27);
    EXPECT_EQ(counts[CellType::WEDGE], 78);
    EXPECT_EQ(counts[CellType::PYRAMID], 9);
    EXPECT_NEAR(volume, 2.5, 1.0e-12);
    EXPECT_NEAR(boundary_area, 12.0, 1.0e-12);
  }
}

TEST(MeshIOTest, ReadGmshCRLF)
{
  if (opensn::mpi_comm.size() != 1)
    GTEST_SKIP() << "The Gmsh fixture is read on one rank.";
  const auto base = fs::path(OPENSN_TEST_ROOT) / "assets" / "mesh";
  for (const auto* name :
       {"gmsh_hybrid_v22.msh", "gmsh_hybrid_v41.msh", "gmsh_hybrid_v41_binary.msh"})
  {
    SCOPED_TRACE(name);
    std::ifstream in(base / name, std::ios::binary);
    ASSERT_TRUE(in.is_open());
    std::string contents(std::istreambuf_iterator<char>(in), {});
    // Only change section delimiters, preserving every byte of binary numeric data.
    for (const auto* marker : {"$MeshFormat",
                               "$EndMeshFormat",
                               "$PhysicalNames",
                               "$EndPhysicalNames",
                               "$Entities",
                               "$EndEntities",
                               "$Nodes",
                               "$EndNodes",
                               "$Elements",
                               "$EndElements"})
    {
      const std::string token(marker);
      const auto at = contents.find(token + "\n");
      if (at != std::string::npos)
        contents.insert(at + token.size(), "\r");
    }
    const auto now = std::chrono::steady_clock::now().time_since_epoch().count();
    const auto path =
      fs::temp_directory_path() / ("opensn_gmsh_crlf_" + std::to_string(now) + "_" + name);
    std::ofstream(path, std::ios::binary) << contents;
    UnpartitionedMesh::Options options;
    options.file_name = path;
    std::shared_ptr<UnpartitionedMesh> grid;
    EXPECT_NO_THROW(grid = MeshIO::FromGmsh(options));
    fs::remove(path);
    ASSERT_NE(grid, nullptr);
    EXPECT_EQ(grid->GetNumberOfCells(), 454);
    EXPECT_EQ(grid->GetBoundaryIDMap().at(2), "outer");
    for (const auto& cell : grid->GetRawCells())
      for (const auto& face : cell->faces)
        if (not face.has_neighbor)
        {
          EXPECT_EQ(face.neighbor, 2);
        }
  }
}

// Exercise mixed low and sparse tags in nonmonotonic order, including the
// transition from a compact prefix to sparse numbering during node input.
TEST(MeshIOTest, ReadGmshSparseNodeTags)
{
  if (opensn::mpi_comm.size() != 1)
    return;
  const std::vector<std::string> cases = {
    "$MeshFormat\n2.2 0 8\n$EndMeshFormat\n"
    "$Nodes\n4\n3 0 1 0\n17 0 0 0\n1 1 1 0\n81 1 0 0\n$EndNodes\n"
    "$Elements\n2\n1 2 2 7 1 17 81 1\n2 2 2 7 1 17 1 3\n$EndElements\n",
    "$MeshFormat\n4.1 0 8\n$EndMeshFormat\n"
    "$Entities\n0 0 1 0\n1 0 0 0 1 1 0 1 7 0\n$EndEntities\n"
    "$Nodes\n1 4 1 81\n2 1 0 4\n3\n17\n1\n81\n"
    "0 1 0\n0 0 0\n1 1 0\n1 0 0\n$EndNodes\n"
    "$Elements\n1 2 1 2\n2 1 2 2\n1 17 81 1\n2 17 1 3\n$EndElements\n"};
  for (const auto& contents : cases)
  {
    SCOPED_TRACE(contents);
    const auto now = std::chrono::steady_clock::now().time_since_epoch().count();
    const auto path =
      fs::temp_directory_path() / ("opensn_gmsh_sparse_" + std::to_string(now) + ".msh");
    std::ofstream(path) << contents;
    std::shared_ptr<Mesh> grid;
    try
    {
      grid = BuildMeshFromFile(path);
    }
    catch (...)
    {
      fs::remove(path);
      throw;
    }
    fs::remove(path);

    ASSERT_EQ(grid->GetLocalCellCount(), 2);
    for (const auto& cell : grid->GetLocalCells())
    {
      EXPECT_EQ(cell->block_id, 7);
      EXPECT_NEAR(cell->volume, 0.5, 1.0e-12);
      size_t neighbors = 0;
      for (const auto& face : cell->faces)
        if (face.has_neighbor)
        {
          ++neighbors;
          EXPECT_NEAR(face.area, std::sqrt(2.0), 1.0e-12);
        }
      EXPECT_EQ(neighbors, 1);
    }
  }
}

// Gmsh numbers physical groups separately in each dimension, so a volume group can have the same
// tag as a boundary group. Here the gmsh_hybrid_*.msh files get a physical volume name "solid"
// with the tag (2) of the physical surface "outer wall\west", listed before or after it. The
// boundary must keep its full name, including the space and the backslash, which Gmsh does not
// escape, and every boundary face must belong to it.
TEST(MeshIOTest, ReadGmshPhysicalNamesWithSharedTags)
{
  if (opensn::mpi_comm.size() != 1)
    return;
  const auto meshes_loc = fs::path(OPENSN_TEST_ROOT) / "assets" / "mesh";
  const std::string original = "$PhysicalNames\n1\n2 2 \"outer\"\n$EndPhysicalNames\n";
  const std::vector<std::string> replacements = {
    "$PhysicalNames\n2\n2 2 \"outer wall\\west\"\n3 2 \"solid\"\n$EndPhysicalNames\n",
    "$PhysicalNames\n2\n3 2 \"solid\"\n2 2 \"outer wall\\west\"\n$EndPhysicalNames\n"};
  for (const auto* name :
       {"gmsh_hybrid_v22.msh", "gmsh_hybrid_v41.msh", "gmsh_hybrid_v41_binary.msh"})
    for (size_t r = 0; r < replacements.size(); ++r)
    {
      SCOPED_TRACE(std::string(name) + ", order " + std::to_string(r));
      std::string contents;
      {
        std::ifstream in(meshes_loc / name, std::ios::binary);
        ASSERT_TRUE(in.is_open());
        contents.assign(std::istreambuf_iterator<char>(in), std::istreambuf_iterator<char>());
      }
      const auto position = contents.find(original);
      ASSERT_NE(position, std::string::npos);
      contents.replace(position, original.size(), replacements[r]);

      const auto now = std::chrono::steady_clock::now().time_since_epoch().count();
      const auto path =
        fs::temp_directory_path() / ("opensn_gmsh_shared_tags_" + std::to_string(now) + "_" + name);
      {
        std::ofstream out(path, std::ios::binary);
        out << contents;
      }
      std::shared_ptr<Mesh> grid;
      try
      {
        grid = BuildMeshFromFile(path);
      }
      catch (...)
      {
        fs::remove(path);
        throw;
      }
      fs::remove(path);

      uint64_t outer_id = std::numeric_limits<uint64_t>::max();
      for (const auto& [id, boundary_name] : grid->GetBoundaryIDMap())
      {
        EXPECT_NE(boundary_name, "solid");
        if (boundary_name == "outer wall\\west")
          outer_id = id;
      }
      EXPECT_EQ(outer_id, 2);
      if (outer_id != 2)
        continue;
      size_t num_boundary_faces = 0;
      for (const auto& cell : grid->GetLocalCells())
        for (const auto& face : cell->faces)
          if (not face.has_neighbor)
          {
            EXPECT_EQ(face.neighbor_id, outer_id);
            ++num_boundary_faces;
          }
      EXPECT_GT(num_boundary_faces, 0);
    }
}

/// In MSH 4.1, the cells of an entity without a physical tag get block ID 0, and the cells of an
/// entity with several physical tags get the first. The ASCII reader must not read the number of
/// bounding entities that follows an empty tag list as a tag.
TEST(MeshIOTest, ReadGmshUntaggedAndMultiTaggedEntities)
{
  if (opensn::mpi_comm.size() != 1)
    return;
  const auto source = fs::path(OPENSN_TEST_ROOT) / "assets" / "mesh" / "gmsh_hybrid_v41.msh";
  std::string contents;
  {
    std::ifstream in(source, std::ios::binary);
    ASSERT_TRUE(in.is_open());
    contents.assign(std::istreambuf_iterator<char>(in), std::istreambuf_iterator<char>());
  }
  // Volume 1 loses its physical tag. Volume 2 gets the physical tags 2 and 1. Volume 3 keeps 1.
  const std::vector<std::pair<std::string, std::string>> edits = {
    {" 1 1 6 -1 2 -3 4 -5 6 ", " 0 6 -1 2 -3 4 -5 6 "},
    {" 1 1 6 -2 7 -8 9 -10 11 ", " 2 2 1 6 -2 7 -8 9 -10 11 "}};
  for (const auto& [original, replacement] : edits)
  {
    const auto position = contents.find(original);
    ASSERT_NE(position, std::string::npos);
    contents.replace(position, original.size(), replacement);
  }

  const auto now = std::chrono::steady_clock::now().time_since_epoch().count();
  const auto path =
    fs::temp_directory_path() / ("opensn_gmsh_entity_tags_" + std::to_string(now) + ".msh");
  {
    std::ofstream out(path, std::ios::binary);
    out << contents;
  }
  std::shared_ptr<Mesh> grid;
  try
  {
    grid = BuildMeshFromFile(path);
  }
  catch (...)
  {
    fs::remove(path);
    throw;
  }
  fs::remove(path);

  // Volume 1 is x < 1, volume 2 is x > 1 and z < 1, and volume 3 is z > 1.
  std::map<unsigned int, size_t> cells_per_block[3];
  for (const auto& cell : grid->GetLocalCells())
  {
    const auto& c = cell->centroid;
    const int volume = c.z > 1.0 ? 2 : (c.x < 1.0 ? 0 : 1);
    ++cells_per_block[volume][cell->block_id];
  }
  const unsigned int expected[3] = {0, 2, 1};
  for (int v = 0; v < 3; ++v)
  {
    SCOPED_TRACE("volume " + std::to_string(v + 1));
    ASSERT_EQ(cells_per_block[v].size(), 1U);
    EXPECT_EQ(cells_per_block[v].begin()->first, expected[v]);
  }
}

// A corrupt physical-tag count of a binary MSH 4.1 entity is rejected before the reader stores
// the extra tags it announces.
TEST(MeshIOTest, ReadGmshV41BinaryRejectsHugePhysicalTagCount)
{
  if (opensn::mpi_comm.size() != 1)
    GTEST_SKIP() << "The Gmsh fixture is read on one rank.";
  const auto source = fs::path(OPENSN_TEST_ROOT) / "assets" / "mesh" / "gmsh_hybrid_v41_binary.msh";
  std::string contents;
  {
    std::ifstream in(source, std::ios::binary);
    ASSERT_TRUE(in.is_open());
    contents.assign(std::istreambuf_iterator<char>(in), std::istreambuf_iterator<char>());
  }
  ASSERT_NE(contents.find("4.1 1 8\n"), std::string::npos);

  // $Entities holds four size_t counts, then each point: an int tag, three doubles, a size_t tag
  // count, and that many int tags; then each curve: an int tag and six doubles before its count.
  const auto ReadSizeAt = [&](size_t offset)
  {
    uint64_t value = 0;
    std::memcpy(&value, contents.data() + offset, sizeof(value));
    return value;
  };
  const std::string section = "$Entities\n";
  const auto entities = contents.find(section);
  ASSERT_NE(entities, std::string::npos);
  size_t offset = entities + section.size();
  const auto num_points = ReadSizeAt(offset);
  ASSERT_GT(ReadSizeAt(offset + 8), 0U);
  offset += 4 * sizeof(uint64_t);
  for (uint64_t i = 0; i < num_points; ++i)
  {
    offset += sizeof(int32_t) + 3 * sizeof(double);
    const auto num_tags = ReadSizeAt(offset);
    offset += sizeof(uint64_t) + num_tags * sizeof(int32_t);
  }
  offset += sizeof(int32_t) + 6 * sizeof(double);
  ASSERT_LE(ReadSizeAt(offset), 1U);
  const uint64_t huge_count = 2'000'000;
  std::memcpy(contents.data() + offset, &huge_count, sizeof(huge_count));

  const auto now = std::chrono::steady_clock::now().time_since_epoch().count();
  const auto path =
    fs::temp_directory_path() / ("opensn_gmsh_huge_tags_" + std::to_string(now) + ".msh");
  std::ofstream(path, std::ios::binary) << contents;
  UnpartitionedMesh::Options options;
  options.file_name = path;
  std::string message;
  try
  {
    MeshIO::FromGmsh(options);
  }
  catch (const std::logic_error& error)
  {
    message = error.what();
  }
  fs::remove(path);
  EXPECT_NE(message.find("too many physical tags"), std::string::npos) << message;
}

TEST(MeshIOTest, ReadGmshV22ZeroTags)
{
  if (opensn::mpi_comm.size() != 1)
    GTEST_SKIP() << "The Gmsh fixture is read on one rank.";

  // The sides of the pyramid mix zero, one and two tags. Its volume has none.
  const auto now = std::chrono::steady_clock::now().time_since_epoch().count();
  const auto path = fs::temp_directory_path() / ("opensn_untagged_" + std::to_string(now) + ".msh");
  std::ofstream(path) << "$MeshFormat\n2.2 0 8\n$EndMeshFormat\n"
                         "$Nodes\n5\n1 0 0 0\n2 1 0 0\n3 1 1 0\n4 0 1 0\n5 0.5 0.5 1\n$EndNodes\n"
                         "$Elements\n6\n1 3 0 1 4 3 2\n2 2 0 1 2 5\n3 2 1 7 2 3 5\n"
                         "4 2 2 8 19 3 4 5\n5 2 0 4 1 5\n6 7 0 1 2 3 4 5\n$EndElements\n";
  UnpartitionedMesh::Options options;
  options.file_name = path;
  std::shared_ptr<UnpartitionedMesh> grid;
  SurfaceMesh skin;
  EXPECT_NO_THROW(grid = MeshIO::FromGmsh(options));
  EXPECT_NO_THROW(skin.ImportFromMshFiles(path.c_str(), true));
  fs::remove(path);

  ASSERT_EQ(skin.GetPolygons().size(), 5U);
  EXPECT_EQ(skin.GetPolygons()[0]->v_indices, (std::vector<int>{0, 3, 2, 1}));
  EXPECT_EQ(skin.GetPolygons()[1]->v_indices, (std::vector<int>{0, 1, 4}));
  ASSERT_NE(grid, nullptr);
  ASSERT_EQ(grid->GetRawCells().size(), 1U);
  EXPECT_EQ(grid->GetRawCells()[0]->block_id, 0U);
  ASSERT_EQ(grid->GetRawBoundaryCells().size(), 5U);
  const std::array<unsigned int, 5> expected{0, 0, 7, 8, 0};
  for (size_t i = 0; i < expected.size(); ++i)
    EXPECT_EQ(grid->GetRawBoundaryCells()[i]->block_id, expected[i]);
}

TEST(MeshIOTest, WriteOBJPrecision)
{
  if (opensn::mpi_comm.size() != 1)
    GTEST_SKIP() << "The OBJ fixture is exported on one rank.";

  const auto now = std::chrono::steady_clock::now().time_since_epoch().count();
  const auto base = fs::temp_directory_path() / ("opensn_obj_precision_" + std::to_string(now));
  const auto msh = base.string() + ".msh";
  const auto obj = base.string() + ".obj";
  // The first two vertices are distinct even on this very thin tetrahedron.
  std::ofstream(msh) << "$MeshFormat\n2.2 0 8\n$EndMeshFormat\n$Nodes\n4\n"
                        "1 -2.384185791015625e-7 0 0\n2 0 0 0\n3 0 1 0.11783\n"
                        "4 0 0.1875 0.9414\n$EndNodes\n$Elements\n1\n"
                        "1 4 2 1 1 1 2 3 4\n$EndElements\n";
  const auto grid = BuildMeshFromFile(msh);
  fs::remove(msh);
  MeshIO::ToOBJ(grid, obj.c_str());
  SurfaceMesh surface;
  EXPECT_NO_THROW(surface.ImportFromOBJFile(obj, false));
  fs::remove(obj);

  ASSERT_EQ(surface.GetVertices().size(), 4U);
  for (size_t i = 0; i < 4; ++i)
    EXPECT_EQ((surface.GetVertices()[i] - grid->GlobalVertex(i)).Norm(), 0.0);
  // Each normal read back must be one of the exported face normals.
  ASSERT_EQ(surface.GetTriangles().size(), 4U);
  for (const auto& f : surface.GetTriangles())
  {
    double nearest = 2.0;
    for (const auto& cell : grid->GetLocalCells())
      for (const auto& face : cell->faces)
        nearest = std::min(nearest, (f.assigned_normal - face.normal).Norm());
    EXPECT_LT(nearest, 1.e-15);
  }
}
