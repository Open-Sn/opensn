// SPDX-FileCopyrightText: 2024 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#include "framework/mesh/io/mesh_io.h"
#include "framework/runtime.h"
#include "framework/logging/log.h"
#include "framework/utils/error.h"
#include <cstdint>
#include <fstream>
#include <map>
#include <string>
#include <utility>

namespace opensn
{

std::shared_ptr<UnpartitionedMesh>
MeshIO::FromGmshV22(const UnpartitionedMesh::Options& options)
{
  const std::string fname = "Gmsh 2.2 mesh reader";
  const std::string node_section_name = "$Nodes";
  const std::string elements_section_name = "$Elements";
  const std::string format_section_name = "$MeshFormat";
  const std::string physical_names_section_name = "$PhysicalNames";

  // Opening file
  std::ifstream file(options.file_name);
  OpenSnRuntimeErrorIf(not file.is_open(),
                       fname + ": Failed to open \"" + options.file_name + "\".");

  // Check file format version
  std::string file_line;
  std::istringstream iss;
  while (std::getline(file, file_line))
    if (format_section_name == file_line)
      break;

  std::getline(file, file_line);
  iss = std::istringstream(file_line);
  double gmsh_version = 0.0;
  OpenSnLogicalErrorIf(!(iss >> gmsh_version) or gmsh_version != 2.2,
                       fname + ": \"" + options.file_name + "\" is not a Gmsh 2.2 file.");

  auto mesh = std::make_shared<UnpartitionedMesh>();
  log.Log() << "Making unpartitioned mesh from Gmsh file " << options.file_name << " (format v2.2)";

  // Read physical section name
  file.seekg(0);
  bool has_physical_names_section = false;
  while (std::getline(file, file_line))
    if (physical_names_section_name == file_line)
    {
      has_physical_names_section = true;
      break;
    }

  // Map from [dim, physical tag] to physical name. Gmsh numbers physical groups separately in
  // each dimension, so the tag alone does not identify a name.
  std::map<std::pair<int, int>, std::string> physical_names;
  if (has_physical_names_section)
  {
    std::getline(file, file_line);
    iss = std::istringstream(file_line);
    int num_physical_names = 0;
    OpenSnLogicalErrorIf(not(iss >> num_physical_names),
                         fname + ": Failed to read the number of physical names.");

    for (int n = 0; n < num_physical_names; n++)
    {
      std::getline(file, file_line);
      iss = std::istringstream(file_line);

      int dim = 0;
      OpenSnLogicalErrorIf(not(iss >> dim),
                           fname + ": Failed to read the dimension of physical name " +
                             std::to_string(n) + ".");

      int phys_name_id = 0;
      OpenSnLogicalErrorIf(not(iss >> phys_name_id),
                           fname + ": Failed to read the tag of physical name " +
                             std::to_string(n) + ".");

      std::string name;
      OpenSnLogicalErrorIf(not(iss >> name),
                           fname + ": Failed to read physical name " + std::to_string(n) + ".");
      name = name.substr(1, name.length() - 2);

      physical_names[{dim, phys_name_id}] = name;
    }
  }

  // Read node data
  file.clear();
  file.seekg(0);
  while (std::getline(file, file_line))
    if (node_section_name == file_line)
      break;

  std::getline(file, file_line);
  iss = std::istringstream(file_line);
  int num_nodes = 0;
  OpenSnLogicalErrorIf(not(iss >> num_nodes), fname + ": Failed to read the number of nodes.");
  OpenSnLogicalErrorIf(num_nodes <= 0,
                       fname + ": The $Nodes section reports " + std::to_string(num_nodes) +
                         " nodes. At least one node is required.");

  auto& vertices = mesh->GetVertices();
  vertices.clear();
  vertices.resize(num_nodes);

  for (int n = 0; n < num_nodes; n++)
  {
    std::getline(file, file_line);
    iss = std::istringstream(file_line);

    int vert_index = 0;
    OpenSnLogicalErrorIf(not(iss >> vert_index),
                         fname + ": Failed to read the index of node " + std::to_string(n + 1) +
                           ".");

    double x = 0.0, y = 0.0, z = 0.0;
    OpenSnLogicalErrorIf(not(iss >> x >> y >> z),
                         fname + ": Failed to read the coordinates of node " +
                           std::to_string(vert_index) + ".");
    vertices[vert_index - 1] = {x, y, z};
  }

  auto IsElementType1D = [](int type) { return type == 1; };
  auto IsElementType2D = [](int type) { return type == 2 or type == 3; };
  auto IsElementType3D = [](int type) { return type >= 4 and type <= 7; };
  auto IsElementSupported = [](int type) { return type >= 1 and type <= 7; };
  auto CellTypeFromMSHTypeID = [](int type)
  {
    switch (type)
    {
      case 1:
        return CellType::SLAB;
      case 2:
        return CellType::TRIANGLE;
      case 3:
        return CellType::QUADRILATERAL;
      case 4:
        return CellType::TETRAHEDRON;
      case 5:
        return CellType::HEXAHEDRON;
      case 6:
        return CellType::WEDGE;
      case 7:
        return CellType::PYRAMID;
      default:
        return CellType::GHOST;
    }
  };
  auto ReadNodes = [&iss, &fname](int num_nodes)
  {
    std::vector<int> raw_nodes(num_nodes, 0);
    for (int i = 0; i < num_nodes; ++i)
      OpenSnLogicalErrorIf(not(iss >> raw_nodes[i]),
                           fname + ": Failed to read node " + std::to_string(i) +
                             " of an element.");

    std::vector<uint64_t> nodes(num_nodes, 0);
    for (int i = 0; i < num_nodes; ++i)
      if ((raw_nodes[i] - 1) >= 0)
        nodes[i] = raw_nodes[i] - 1;
    return nodes;
  };

  // Determine dimension of mesh. Only 2D and 3D meshes are supported. If the mesh is 1D, no
  // elements will be read.
  bool mesh_is_2D = true;
  file.seekg(0);
  while (std::getline(file, file_line))
    if (elements_section_name == file_line)
      break;

  std::getline(file, file_line);
  iss = std::istringstream(file_line);
  int num_elems = 0;
  OpenSnLogicalErrorIf(not(iss >> num_elems), fname + ": Failed to read the number of elements.");

  for (int n = 0; n < num_elems; n++)
  {
    int element_type = 0, num_tags = 0, physical_reg = 0, tag = 0, element_index = 0;

    std::getline(file, file_line);
    iss = std::istringstream(file_line);

    OpenSnLogicalErrorIf(not(iss >> element_index >> element_type >> num_tags),
                         fname + ": Failed to read the index, type, and number of tags of " +
                           "element " + std::to_string(n + 1) + ".");

    OpenSnLogicalErrorIf(not(iss >> physical_reg),
                         fname + ": Failed to read the physical tag of element " +
                           std::to_string(element_index) + ".");

    for (int i = 1; i < num_tags; i++)
      OpenSnLogicalErrorIf(not(iss >> tag),
                           fname + ": Failed to read the tags of element " +
                             std::to_string(element_index) + ".");

    // Skip point type element
    if (element_type == 15)
      continue;

    if (IsElementType3D(element_type))
    {
      mesh_is_2D = false;
      log.Log() << "Mesh identified as 3D";
      break;
    }

    OpenSnLogicalErrorIf(not IsElementSupported(element_type),
                         fname + ": Element " + std::to_string(element_index) + " has type " +
                           std::to_string(element_type) + ", which is not supported.");
  }

  // Read element data
  file.seekg(0);
  while (std::getline(file, file_line))
    if (elements_section_name == file_line)
      break;

  std::getline(file, file_line);
  iss = std::istringstream(file_line);
  OpenSnLogicalErrorIf(not(iss >> num_elems), fname + ": Failed to read the number of elements.");

  for (int n = 0; n < num_elems; n++)
  {
    std::getline(file, file_line);
    iss = std::istringstream(file_line);

    int element_index = 0, element_type = 0, num_tags = 0;
    OpenSnLogicalErrorIf(not(iss >> element_index >> element_type >> num_tags),
                         fname + ": Failed to read the index, type, and number of tags of " +
                           "element " + std::to_string(n + 1) + ".");

    unsigned int physical_region = 0;
    OpenSnLogicalErrorIf(not(iss >> physical_region),
                         fname + ": Failed to read the physical tag of element " +
                           std::to_string(element_index) + ".");

    int tag = 0;
    for (int i = 1; i < num_tags; i++)
      OpenSnLogicalErrorIf(not(iss >> tag),
                           fname + ": Failed to read the tags of element " +
                             std::to_string(element_index) + ".");

    // Skip point type elements
    if (element_type == 15)
      continue;

    int num_cell_nodes = 0;
    if (element_type == 1) // 2-node edge
      num_cell_nodes = 2;
    else if (element_type == 2) // 3-node triangle
      num_cell_nodes = 3;
    else if (element_type == 3 or element_type == 4) // 4-node quadrangle or tet
      num_cell_nodes = 4;
    else if (element_type == 5) // 8-node hexahedron
      num_cell_nodes = 8;
    else if (element_type == 6) // 6-node prism
      num_cell_nodes = 6;
    else if (element_type == 7) // 5-node pyramid
      num_cell_nodes = 5;

    auto& raw_boundary_cells = mesh->GetRawBoundaryCells();
    auto& raw_cells = mesh->GetRawCells();

    // Make the cell on either the volume or the boundary
    std::shared_ptr<UnpartitionedMesh::LightWeightCell> raw_cell;
    if (mesh_is_2D)
    {
      if (IsElementType1D(element_type))
      {
        raw_cell =
          std::make_shared<UnpartitionedMesh::LightWeightCell>(CellType::SLAB, CellType::SLAB);
        raw_boundary_cells.push_back(raw_cell);
        log.Log0Verbose2() << "Added to raw_boundary_cells";
      }
      else if (IsElementType2D(element_type))
      {
        raw_cell = std::make_shared<UnpartitionedMesh::LightWeightCell>(
          CellType::POLYGON, CellTypeFromMSHTypeID(element_type));
        raw_cells.push_back(raw_cell);
        log.Log0Verbose2() << "Added to raw_cells";
      }
    }
    else
    {
      if (IsElementType2D(element_type))
      {
        raw_cell = std::make_shared<UnpartitionedMesh::LightWeightCell>(
          CellType::POLYGON, CellTypeFromMSHTypeID(element_type));
        raw_boundary_cells.push_back(raw_cell);
        log.Log0Verbose2() << "Added to raw_boundary_cells";
      }
      else if (IsElementType3D(element_type))
      {
        raw_cell = std::make_shared<UnpartitionedMesh::LightWeightCell>(
          CellType::POLYHEDRON, CellTypeFromMSHTypeID(element_type));
        raw_cells.push_back(raw_cell);
        log.Log0Verbose2() << "Added to raw_cells";
      }
    }

    if (raw_cell == nullptr)
      continue;

    auto& cell = *raw_cell;
    cell.block_id = physical_region;
    cell.vertex_ids = ReadNodes(num_cell_nodes);
    for (const auto vid : cell.vertex_ids)
      OpenSnLogicalErrorIf(vid >= vertices.size(),
                           fname + ": Element " + std::to_string(element_index) +
                             " references vertex index " + std::to_string(vid + 1) + ", but only " +
                             std::to_string(vertices.size()) +
                             " vertices were read from the $Nodes section.");

    // Populate faces
    if (element_type == 1) // 2-node edge
    {
      UnpartitionedMesh::LightWeightFace face0;
      UnpartitionedMesh::LightWeightFace face1;

      face0.vertex_ids = {cell.vertex_ids.at(0)};
      face1.vertex_ids = {cell.vertex_ids.at(1)};

      cell.faces.push_back(face0);
      cell.faces.push_back(face1);
    }
    else if (element_type == 2 or element_type == 3) // 3-node triangle or 4-node quadrangle
    {
      size_t num_verts = cell.vertex_ids.size();
      for (size_t e = 0; e < num_verts; e++)
      {
        size_t ep1 = (e < (num_verts - 1)) ? e + 1 : 0;
        UnpartitionedMesh::LightWeightFace face;

        face.vertex_ids = {cell.vertex_ids[e], cell.vertex_ids[ep1]};

        cell.faces.push_back(std::move(face));
      }
    }
    else if (element_type == 4) // 4-node tetrahedron
    {
      auto& v = cell.vertex_ids;
      std::vector<UnpartitionedMesh::LightWeightFace> lw_faces(4);
      lw_faces[0].vertex_ids = {v[0], v[2], v[1]}; // base-face
      lw_faces[1].vertex_ids = {v[0], v[3], v[2]};
      lw_faces[2].vertex_ids = {v[3], v[1], v[2]};
      lw_faces[3].vertex_ids = {v[3], v[0], v[1]};

      for (auto& lw_face : lw_faces)
        cell.faces.push_back(lw_face);
    }
    else if (element_type == 5) // 8-node hexahedron
    {
      auto& v = cell.vertex_ids;
      std::vector<UnpartitionedMesh::LightWeightFace> lw_faces(6);
      lw_faces[0].vertex_ids = {v[5], v[1], v[2], v[6]}; // East face
      lw_faces[1].vertex_ids = {v[0], v[4], v[7], v[3]}; // West face
      lw_faces[2].vertex_ids = {v[0], v[3], v[2], v[1]}; // North face
      lw_faces[3].vertex_ids = {v[4], v[5], v[6], v[7]}; // South face
      lw_faces[4].vertex_ids = {v[2], v[3], v[7], v[6]}; // Top face
      lw_faces[5].vertex_ids = {v[0], v[1], v[5], v[4]}; // Bottom face

      for (auto& lw_face : lw_faces)
        cell.faces.push_back(lw_face);
    }
    else if (element_type == 6 or element_type == 7) // prism or pyramid
      AddGmshPrismOrPyramidFaces(element_type, cell);
    else
      OpenSnRuntimeError(fname + ": Gmsh element type " + std::to_string(element_type) +
                         " is not supported.");

  } // for elements

  file.close();

  // create boundary names and IDs
  unsigned int dimension = mesh_is_2D ? 2 : 3;
  for (const auto& [dim_and_tag, name] : physical_names)
    if (dim_and_tag.first == static_cast<int>(dimension) - 1)
      mesh->AddBoundary(dim_and_tag.second, name);

  mesh->SetDimension(dimension);
  mesh->SetType(UNSTRUCTURED);
  mesh->ComputeCentroids();
  mesh->CheckQuality();
  mesh->BuildMeshConnectivity();

  // remap boundary cells onto cell faces
  std::map<std::set<uint64_t>, unsigned int> bnd_cell_to_bnd_id_map;
  for (auto& bnd_cell : mesh->GetRawBoundaryCells())
  {
    std::set<uint64_t> key;
    for (auto& vid : bnd_cell->vertex_ids)
      key.insert(vid);
    bnd_cell_to_bnd_id_map[key] = bnd_cell->block_id;
  }
  auto& raw_cells = mesh->GetRawCells();
  for (auto& cell_ptr : raw_cells)
    for (auto& face : cell_ptr->faces)
      if (not face.has_neighbor)
      {
        std::set<uint64_t> key;
        for (auto& vid : face.vertex_ids)
          key.insert(vid);

        auto it = bnd_cell_to_bnd_id_map.find(key);
        if (it != bnd_cell_to_bnd_id_map.end())
          face.neighbor = it->second;
      }

  log.Log() << "Done processing " << options.file_name << "\n"
            << "Number of nodes read: " << mesh->GetVertices().size() << "\n"
            << "Number of cells read: " << mesh->GetRawCells().size();

  return mesh;
}

} // namespace opensn
