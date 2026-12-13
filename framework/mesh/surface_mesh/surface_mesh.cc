// SPDX-FileCopyrightText: 2024 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#include "framework/mesh/surface_mesh/surface_mesh.h"
#include "framework/runtime.h"
#include "framework/logging/log.h"
#include "framework/utils/timer.h"
#include "framework/utils/error.h"
#include "framework/parameters/input_parameters.h"
#include <algorithm>
#include <cctype>
#include <charconv>
#include <cstdint>
#include <limits>
#include <map>
#include <string_view>
#include <utility>
#include <iostream>
#include <fstream>
#include <sstream>

namespace opensn
{

InputParameters
SurfaceMesh::GetInputParameters()
{
  InputParameters params;
  return params;
}

std::shared_ptr<SurfaceMesh>
SurfaceMesh::Create(const ParameterBlock& params)
{
  return CreateObject<SurfaceMesh>("SurfaceMesh", params);
}

SurfaceMesh::SurfaceMesh(const InputParameters& params)
{
}

SurfaceMesh::SurfaceMesh() = default;

SurfaceMesh::~SurfaceMesh()
{
  poly_faces_.clear();
}

std::ostream&
operator<<(std::ostream& os, SurfaceMesh& obj)
{
  std::vector<SurfaceMesh::Face>::const_iterator curface;
  for (curface = obj.GetTriangles().begin(); curface != obj.GetTriangles().end(); ++curface)
  {
    long index = std::distance(obj.GetTriangles().begin(), curface);
    os << "Face " << index << " v:";
    os << curface->v_index[0] << "->";
    os << curface->v_index[1] << "->";
    os << curface->v_index[2] << "  ";

    os << "e:";
    for (int e = 0; e < 3; ++e)
    {
      os << "[" << curface->e_index[e][0] << ",";
      os << curface->e_index[e][1] << ",";
      os << curface->e_index[e][2] << ",";
      os << curface->e_index[e][3] << "]";
    }
    os << std::endl;
  }

  return os;
}

void
SurfaceMesh::UpdateInternalConnectivity()
{
  // Neighbor indices are local to the triangle or polygon list. Sides are indexed by their
  // directed vertex pair, so the reverse of a side is found directly, also at a vertex shared by
  // many faces.
  const auto connect_faces = [&](size_t face_count, const auto& face_edges)
  {
    using EdgeLocation = std::pair<size_t, size_t>;
    std::map<std::pair<int, int>, std::vector<EdgeLocation>> sides;
    for (size_t face = 0; face < face_count; ++face)
    {
      auto& edges = face_edges(face);
      for (size_t side = 0; side < edges.size(); ++side)
      {
        auto& edge = edges[side];
        edge[2] = -1;
        edge[3] = -1;
        sides[{edge[0], edge[1]}].emplace_back(face, side);
      }
    }

    for (size_t face = 0; face < face_count; ++face)
      for (auto& edge : face_edges(face))
      {
        const auto reverse = sides.find({edge[1], edge[0]});
        if (reverse == sides.end())
          continue;
        for (const auto& [neighbor, side] : reverse->second)
          if (neighbor != face)
          {
            edge[2] = static_cast<int>(neighbor);
            edge[3] = static_cast<int>(side);
          }
      }
  };

  connect_faces(faces_.size(), [&](size_t i) -> auto& { return faces_[i].e_index; });
  connect_faces(poly_faces_.size(), [&](size_t i) -> auto& { return poly_faces_[i]->edges; });
}

int
SurfaceMesh::ImportFromOBJFile(const std::string& fileName, bool as_poly, const Vector3& transform)
{
  // Opening the file
  std::ifstream file;
  file.open(fileName);
  if (not file.is_open())
  {
    std::ostringstream oss;
    oss << "SurfaceMesh: Failed to open \"" << fileName << "\".";
    OpenSnRuntimeError(oss.str());
  }
  log.Log() << "Loading surface mesh with transform " << transform.PrintStr();

  const auto parse_face_index = [&fileName](std::string_view text, size_t count)
  {
    // std::from_chars does not accept the leading plus sign that std::stoi accepted.
    if (text.size() > 1 and text.front() == '+' and
        std::isdigit(static_cast<unsigned char>(text[1])))
      text.remove_prefix(1);
    int value = 0;
    const auto* begin = text.data();
    const auto* end = begin + text.size();
    const auto [ptr, error] = std::from_chars(begin, end, value);
    OpenSnInvalidArgumentIf(error != std::errc{} or ptr != end or value == 0,
                            "SurfaceMesh: Invalid OBJ face index \"" + std::string(text) +
                              "\" in \"" + fileName + "\".");
    const int64_t index = value > 0 ? value - 1 : static_cast<int64_t>(count) + value;
    OpenSnInvalidArgumentIf(index < 0 or index > std::numeric_limits<int>::max(),
                            "SurfaceMesh: OBJ face index \"" + std::string(text) + "\" in \"" +
                              fileName + "\" is out of range.");
    return static_cast<int>(index);
  };

  std::string file_line;
  const std::string delimiter = " \t\r";
  while (std::getline(file, file_line))
  {
    size_t beg_of_word = file_line.find_first_not_of(delimiter);
    if (beg_of_word == std::string::npos)
      continue;
    size_t end_of_word = file_line.find_first_of(delimiter, beg_of_word);
    const std::string first_word = file_line.substr(beg_of_word, end_of_word - beg_of_word);
    std::string sub_word;

    // Keyword "v" for Vertex
    if (first_word == "v")
    {
      Vector3 newVertex;
      for (int k = 1; k <= 3; ++k)
      {
        // Extract sub word
        beg_of_word = file_line.find_first_not_of(delimiter, end_of_word);
        end_of_word = file_line.find_first_of(delimiter, beg_of_word);
        sub_word = file_line.substr(beg_of_word, end_of_word - beg_of_word);

        // Convert word to number
        try
        {
          double numValue = std::stod(sub_word);

          if (k == 1)
            newVertex.x = numValue + transform.x;
          else if (k == 2)
            newVertex.y = numValue + transform.y;
          else if (k == 3)
            newVertex.z = numValue + transform.z;
        }

        // Catch conversion error
        catch (const std::invalid_argument& ia)
        {
          log.LogAllWarning() << "Could not convert a value in OBJ file " << fileName;
        }

        // Stop word extraction on line end
        if (end_of_word == std::string::npos)
        {
          break;
        }
      }
      this->vertices_.push_back(newVertex);
    }

    // Keyword "vt" for Vertex
    if (first_word == "vt")
    {
      Vector3 newVertex;
      for (int k = 1; k <= 2; ++k)
      {
        // Extract sub word
        beg_of_word = file_line.find_first_not_of(delimiter, end_of_word);
        end_of_word = file_line.find_first_of(delimiter, beg_of_word);
        sub_word = file_line.substr(beg_of_word, end_of_word - beg_of_word);

        // Convert word to number
        try
        {
          double numValue = std::stod(sub_word);
          if (k == 1)
          {
            newVertex.x = numValue;
          }
          else if (k == 2)
          {
            newVertex.y = numValue;
          }
          else if (k == 3)
          {
            newVertex.z = numValue;
          }
        }

        // Catch conversion error
        catch (const std::invalid_argument& ia)
        {
          //*newVertex->value[k-1] = 0.0;
          log.LogAllWarning() << "Could not convert a value in OBJ file " << fileName;
        }

        // Stop word extraction on line end
        if (end_of_word == std::string::npos)
        {
          break;
        }
      }
      this->tex_vertices_.push_back(newVertex);
    }

    // Keyword "vn" for normal
    if (first_word == "vn")
    {
      Vector3 newNormal;
      for (int k = 1; k <= 3; ++k)
      {
        // Extract sub word
        beg_of_word = file_line.find_first_not_of(delimiter, end_of_word);
        end_of_word = file_line.find_first_of(delimiter, beg_of_word);
        sub_word = file_line.substr(beg_of_word, end_of_word - beg_of_word);

        // Convert word to number
        try
        {
          double numValue = std::stod(sub_word);
          if (k == 1)
          {
            newNormal.x = numValue;
          }
          else if (k == 2)
          {
            newNormal.y = numValue;
          }
          else if (k == 3)
          {
            newNormal.z = numValue;
          }
        }

        // Catch conversion error
        catch (const std::invalid_argument& ia)
        {
          //*newNormal->value[k-1] = 0.0;
          log.LogAllWarning() << "Could not convert a value in OBJ file " << fileName;
        }

        // Stop word extraction on line end
        if (end_of_word == std::string::npos)
        {
          break;
        }
      }
      this->normals_.push_back(newNormal);
    }

    // A face corner can contain a vertex, an optional texture coordinate and an optional normal.
    if (first_word == "f")
    {
      std::istringstream fields(file_line);
      std::string token;
      fields >> token; // Skip "f".
      std::vector<std::array<int, 3>> corners;
      while (fields >> token and token.front() != '#')
      {
        std::string_view corner(token);
        const auto first_slash = corner.find('/');
        const auto second_slash =
          first_slash == std::string_view::npos ? first_slash : corner.find('/', first_slash + 1);
        std::array<int, 3> indices{
          parse_face_index(corner.substr(0, first_slash), vertices_.size()), -1, -1};
        if (first_slash != std::string_view::npos)
        {
          const auto texture = corner.substr(first_slash + 1, second_slash - first_slash - 1);
          if (not texture.empty())
            indices[1] = parse_face_index(texture, tex_vertices_.size());
        }
        if (second_slash != std::string_view::npos)
        {
          const auto normal = corner.substr(second_slash + 1);
          if (not normal.empty())
            indices[2] = parse_face_index(normal, normals_.size());
        }
        corners.push_back(indices);
      }

      OpenSnInvalidArgumentIf(corners.size() < 3,
                              "SurfaceMesh: An OBJ face in \"" + fileName + "\" has " +
                                std::to_string(corners.size()) + " vertices. Expected at least 3.");

      if (corners.size() == 3 and not as_poly)
      {
        Face face;
        for (size_t i = 0; i < corners.size(); ++i)
        {
          face.v_index[i] = corners[i][0];
          face.vt_index[i] = corners[i][1];
          face.n_index[i] = corners[i][2];
          face.e_index[i][0] = corners[i][0];
          face.e_index[i][1] = corners[(i + 1) % corners.size()][0];
        }
        faces_.push_back(face);
      }
      else
      {
        auto face = std::make_shared<PolyFace>();
        for (size_t i = 0; i < corners.size(); ++i)
        {
          face->v_indices.push_back(corners[i][0]);
          face->edges.push_back({corners[i][0], corners[(i + 1) % corners.size()][0], -1, -1});
        }
        poly_faces_.push_back(std::move(face));
      }
    }

    // Keyword "l" for line
    if (first_word == "l")
    {
      Edge newEdge;

      // Extract sub word
      beg_of_word = file_line.find_first_not_of(delimiter, end_of_word);
      end_of_word = file_line.find_first_of(delimiter, beg_of_word);
      sub_word = file_line.substr(beg_of_word, end_of_word - beg_of_word);

      // Convert to number
      try
      {
        int numValue = std::stoi(sub_word);
        newEdge.v_index[0] = numValue - 1;
      }
      catch (const std::invalid_argument& ia)
      {
        log.LogAllWarning() << "Could not convert a value in OBJ file " << fileName;
      }

      // Extract sub word
      beg_of_word = file_line.find_first_not_of(delimiter, end_of_word);
      end_of_word = file_line.find_first_of(delimiter, beg_of_word);
      sub_word = file_line.substr(beg_of_word, end_of_word - beg_of_word);

      // Convert to number
      try
      {
        int numValue = std::stoi(sub_word);
        newEdge.v_index[1] = numValue - 1;
      }
      catch (const std::invalid_argument& ia)
      {
        log.LogAllWarning() << "Could not convert a value in OBJ file " << fileName;
      }

      newEdge.vertices[0] = this->vertices_.at(newEdge.v_index[0]);
      newEdge.vertices[1] = this->vertices_.at(newEdge.v_index[1]);

      this->lines_.push_back(newEdge);
    }
  }
  file.close();

  // Vertex and normal indices are checked where they are used below. Texture indices are only
  // stored, so they are checked here. Forward references are allowed.
  for (const auto& face : faces_)
    for (const int index : face.vt_index)
      OpenSnInvalidArgumentIf(index >= 0 and static_cast<size_t>(index) >= tex_vertices_.size(),
                              "SurfaceMesh: OBJ face texture index " + std::to_string(index + 1) +
                                " in \"" + fileName + "\" is out of range. The file has " +
                                std::to_string(tex_vertices_.size()) + " texture vertices.");

  // Calculate face properties
  std::vector<Face>::iterator curFace;
  for (curFace = this->faces_.begin(); curFace != this->faces_.end(); ++curFace)
  {
    // Calculate geometrical normal
    Vector3 vA = this->vertices_.at(curFace->v_index[0]);
    Vector3 vB = this->vertices_.at(curFace->v_index[1]);
    Vector3 vC = this->vertices_.at(curFace->v_index[2]);

    Vector3 vAB = vB - vA;
    Vector3 vBC = vC - vB;

    curFace->geometric_normal = vAB.Cross(vBC);
    curFace->geometric_normal = curFace->geometric_normal / curFace->geometric_normal.Norm();

    Vector3 normal_sum;
    for (const int index : curFace->n_index)
      normal_sum += index < 0 ? curFace->geometric_normal : normals_.at(index);
    const double normal_length = normal_sum.Norm();
    curFace->assigned_normal =
      normal_length > 0.0 ? normal_sum / normal_length : curFace->geometric_normal;

    // Compute face center
    curFace->face_centroid = (vA + vB + vC) / 3.0;
  }
  for (auto curPFace = this->poly_faces_.begin(); curPFace != this->poly_faces_.end(); ++curPFace)
  {
    Vector3 centroid;
    auto num_verts = (*curPFace)->v_indices.size();
    for (std::size_t v = 0; v < num_verts; ++v)
      centroid = centroid + vertices_.at((*curPFace)->v_indices[v]);

    centroid = centroid / static_cast<double>(num_verts);

    (*curPFace)->face_centroid = centroid;

    const auto& origin = vertices_.at((*curPFace)->v_indices.front());
    Vector3 normal;
    for (size_t v = 1; v + 1 < num_verts; ++v)
    {
      const auto a = vertices_.at((*curPFace)->v_indices[v]) - origin;
      const auto b = vertices_.at((*curPFace)->v_indices[v + 1]) - origin;
      normal += a.Cross(b);
    }
    (*curPFace)->geometric_normal = normal.Normalized();
  }

  UpdateInternalConnectivity();

  // Check each vertex is accounted
  log.Log() << "Surface mesh loaded with " << this->faces_.size() << " triangle faces and "
            << this->poly_faces_.size() << " polygon faces";

  return 0;
}

int
SurfaceMesh::ImportFromTriangleFiles(const char* fileName, bool as_poly = false)
{
  std::string node_filename = std::string(fileName) + std::string(".1.node");
  std::string tria_filename = std::string(fileName) + std::string(".1.ele");

  // Opening the node file
  std::ifstream file;
  file.open(node_filename);
  if (not file.is_open())
  {
    std::ostringstream oss;
    oss << "SurfaceMesh: Failed to open \"" << node_filename << "\".";
    OpenSnRuntimeError(oss.str());
  }

  int num_verts = 0;
  char line[250];
  file >> num_verts;
  file.getline(line, 250);
  for (int v = 1; v <= num_verts; ++v)
  {
    int vert_index = 0;
    Vector3 vertex;
    file >> vert_index >> vertex.x >> vertex.y;
    file.getline(line, 250);

    vertices_.push_back(vertex);
  }

  file.close();

  // Opening the ele file
  file.open(tria_filename);
  if (not file.is_open())
  {
    std::ostringstream oss;
    oss << "SurfaceMesh: Failed to open \"" << tria_filename << "\".";
    OpenSnRuntimeError(oss.str());
  }

  int num_tris = 0;

  file >> num_tris;
  file.getline(line, 250);
  for (int v = 1; v <= num_tris; ++v)
  {
    int tri_index = 0;
    auto newFace = std::make_shared<PolyFace>();

    int v0 = 0, v1 = 0, v2 = 0;
    file >> tri_index >> v0 >> v1 >> v2;
    file.getline(line, 250);

    newFace->v_indices.resize(3);
    newFace->v_indices[0] = v0 - 1;
    newFace->v_indices[1] = v1 - 1;
    newFace->v_indices[2] = v2 - 1;

    for (int e = 0; e < 3; ++e)
    {
      std::vector<int> side_indices(4);

      if (e < 2)
      {
        side_indices[0] = newFace->v_indices[e];
        side_indices[1] = newFace->v_indices[e + 1];
        side_indices[2] = -1;
        side_indices[3] = -1;
      }
      else
      {
        side_indices[0] = newFace->v_indices[e];
        side_indices[1] = newFace->v_indices[0];
        side_indices[2] = -1;
        side_indices[3] = -1;
      }
      newFace->edges.push_back(side_indices);
    }

    poly_faces_.push_back(newFace);
  }

  file.close();

  // Calculate face properties
  std::vector<Face>::iterator curFace;
  for (curFace = this->faces_.begin(); curFace != this->faces_.end(); ++curFace)
  {
    // Calculate geometrical normal
    Vector3 vA = this->vertices_.at(curFace->v_index[0]);
    Vector3 vB = this->vertices_.at(curFace->v_index[1]);
    Vector3 vC = this->vertices_.at(curFace->v_index[2]);

    Vector3 vAB = vB - vA;
    Vector3 vBC = vC - vB;

    curFace->geometric_normal = vAB.Cross(vBC);
    curFace->geometric_normal = curFace->geometric_normal / curFace->geometric_normal.Norm();

    // Calculate Assigned normal
    Vector3 nA = this->normals_.at(curFace->n_index[0]);
    Vector3 nB = this->normals_.at(curFace->n_index[1]);
    Vector3 nC = this->normals_.at(curFace->n_index[2]);

    Vector3 nAvg = (nA + nB + nC) / 3.0;
    nAvg = nAvg / nAvg.Norm();

    curFace->assigned_normal = nAvg;

    // Compute face center
    curFace->face_centroid = (vA + vB + vC) / 3.0;
  }
  for (auto curPFace = this->poly_faces_.begin(); curPFace != this->poly_faces_.end(); ++curPFace)
  {
    Vector3 centroid;
    auto num_verts = (*curPFace)->v_indices.size();
    for (std::size_t v = 0; v < num_verts; ++v)
      centroid = centroid + vertices_[(*curPFace)->v_indices[v]];

    centroid = centroid / static_cast<double>(num_verts);

    (*curPFace)->face_centroid = centroid;

    Vector3 n = (vertices_[(*curPFace)->v_indices[1]] - vertices_[(*curPFace)->v_indices[0]])
                  .Cross(centroid - vertices_[(*curPFace)->v_indices[1]]);
    n = n / n.Norm();

    (*curPFace)->geometric_normal = n;
  }

  UpdateInternalConnectivity();

  // Check each vertex is accounted
  log.Log() << "Surface mesh loaded with " << this->faces_.size() << " triangle faces and "
            << this->poly_faces_.size() << " polygon faces";

  return 0;
}

int
SurfaceMesh::ImportFromMshFiles(const char* fileName, bool as_poly = false)
{
  const std::string node_section_name = "$Nodes";
  const std::string elements_section_name = "$Elements";

  std::istringstream iss;
  std::string line;

  std::ifstream file;
  file.open(std::string(fileName));

  if (not file.is_open())
  {
    std::ostringstream oss;
    oss << "SurfaceMesh: Failed to open \"" << fileName << "\".";
    OpenSnRuntimeError(oss.str());
  }

  // Find section with node information and then read information
  while (std::getline(file, line))
  {
    if (node_section_name == line)
      break;
  }

  std::getline(file, line);
  iss = std::istringstream(line);
  int num_nodes = 0;
  if (not(iss >> num_nodes))
  {
    std::ostringstream oss;
    oss << "SurfaceMesh: Failed to read the number of nodes from \"" << fileName << "\".";
    OpenSnRuntimeError(oss.str());
  }

  vertices_.resize(num_nodes);

  for (int n = 0; n < num_nodes; ++n)
  {
    std::getline(file, line);
    iss = std::istringstream(line);

    Vector3 vertex;
    int vert_index = 0;
    if (not(iss >> vert_index))
    {
      std::ostringstream oss;
      oss << "SurfaceMesh: Failed to read the index of node " << n + 1 << " from \"" << fileName
          << "\".";
      OpenSnRuntimeError(oss.str());
    }

    if (not(iss >> vertex.x >> vertex.y >> vertex.z))
    {
      std::ostringstream oss;
      oss << "SurfaceMesh: Failed to read the coordinates of node " << vert_index << " from \""
          << fileName << "\".";
      OpenSnRuntimeError(oss.str());
    }

    vertices_[vert_index - 1] = vertex;
  }

  // Find the element listing section and first read the boundary data
  file.seekg(0);
  while (std::getline(file, line))
  {
    if (elements_section_name == line)
      break;
  }

  std::getline(file, line);
  iss = std::istringstream(line);
  int num_elems = 0;
  if (not(iss >> num_elems))
  {
    std::ostringstream oss;
    oss << "SurfaceMesh: Failed to read the number of elements from \"" << fileName << "\".";
    OpenSnRuntimeError(oss.str());
  }

  for (int n = 0; n < num_elems; ++n)
  {
    int elem_type = 0, num_tags = 0, physical_reg = 0, tag = 0, element_index = 0;
    auto newFace = std::make_shared<PolyFace>();
    std::getline(file, line);
    iss = std::istringstream(line);

    if (not(iss >> element_index >> elem_type >> num_tags))
    {
      std::ostringstream oss;
      oss << "SurfaceMesh: Failed to read the index, type, and number of tags of element " << n + 1
          << " from \"" << fileName << "\".";
      OpenSnRuntimeError(oss.str());
    }

    if (not(iss >> physical_reg))
    {
      std::ostringstream oss;
      oss << "SurfaceMesh: Failed to read the physical tag of element " << element_index
          << " from \"" << fileName << "\".";
      OpenSnRuntimeError(oss.str());
    }

    for (int i = 1; i < num_tags; ++i)
    {
      if (not(iss >> tag))
      {
        std::ostringstream oss;
        oss << "SurfaceMesh: Failed to read the tags of element " << element_index << " from \""
            << fileName << "\".";
        OpenSnRuntimeError(oss.str());
      }
    }

    if (elem_type == 2)
    {
      const int num_nodes = 3;

      int nodes[num_nodes];
      for (int i = 0; i < num_nodes; ++i)
      {
        if (not(iss >> nodes[i]))
        {
          std::stringstream oss;
          oss << "SurfaceMesh: Failed to read the nodes of element " << element_index << " from \""
              << fileName << "\".";
          OpenSnRuntimeError(oss.str());
        }
      }

      newFace->v_indices.resize(num_nodes);
      for (int i = 0; i < num_nodes; ++i)
        newFace->v_indices[i] = nodes[i] - 1;
    }
    else if (elem_type == 3)
    {
      const int num_nodes = 4;

      int nodes[num_nodes];
      for (int& node : nodes)
      {
        if (not(iss >> node))
        {
          std::stringstream oss;
          oss << "SurfaceMesh: Failed to read the nodes of element " << element_index << " from \""
              << fileName << "\".";
          OpenSnRuntimeError(oss.str());
        }
      }

      newFace->v_indices.resize(num_nodes);
      for (int i = 0; i < num_nodes; ++i)
        newFace->v_indices[i] = nodes[i] - 1;
    }
    else
    {
      continue;
    }

    const size_t total_nodes = newFace->v_indices.size();

    for (size_t e = 0; e < total_nodes; ++e)
      newFace->edges.push_back(
        {newFace->v_indices[e], newFace->v_indices[(e + 1) % total_nodes], -1, -1});

    poly_faces_.push_back(newFace);
    physical_region_map_.push_back(physical_reg);
  }

  file.close();

  // Calculate face properties
  for (const auto& poly_face : poly_faces_)
  {
    Vector3 centroid;
    size_t num_verts = poly_face->v_indices.size();

    for (size_t v = 0; v < num_verts; ++v)
      centroid = centroid + vertices_[poly_face->v_indices[v]];

    centroid = centroid / static_cast<double>(num_verts);

    poly_face->face_centroid = centroid;

    Vector3 n = (vertices_[poly_face->v_indices[1]] - vertices_[poly_face->v_indices[0]])
                  .Cross(centroid - vertices_[poly_face->v_indices[1]]);

    n = n / n.Norm();

    poly_face->geometric_normal = n;
  }

  UpdateInternalConnectivity();

  return 0;
}

void
SurfaceMesh::ComputeLoadBalancing(std::vector<double>& x_cuts, std::vector<double>& y_cuts)
{
  log.Log() << "X-cuts to be logged: " << x_cuts.size();
  //  for (auto& val : x_cuts)
  //    log.Log() << val;
  //
  log.Log() << "Y-cuts to be logged: " << y_cuts.size();
  //  for (auto& val : y_cuts)
  //    log.Log() << val;

  // Sort faces into bins
  size_t I = x_cuts.size();
  size_t J = y_cuts.size();

  std::vector<std::vector<size_t>> IJ_bins(I + 1, std::vector<size_t>(J + 1, 0));

  for (auto& poly_face : poly_faces_)
  {
    size_t ref_i = 0;
    size_t ref_j = 0;
    for (size_t i = 0; i < I; ++i)
    {
      if (poly_face->face_centroid.x >= x_cuts[i])
        ref_i = i + 1;
    } // for i
    for (size_t j = 0; j < J; ++j)
    {
      if (poly_face->face_centroid.y >= y_cuts[j])
        ref_j = j + 1;
    } // for j

    IJ_bins[ref_i][ref_j] += 1;
  } // for face

  // Determine average and max
  size_t max_bin_size = 0;
  size_t tot_bin_size = 0;
  size_t i_max = 0, j_max = 0;

  for (size_t i = 0; i < (I + 1); ++i)
  {
    for (size_t j = 0; j < (J + 1); ++j)
    {
      if (IJ_bins[i][j] > max_bin_size)
      {
        max_bin_size = IJ_bins[i][j];
        i_max = i;
        j_max = j;
      }
      tot_bin_size += IJ_bins[i][j];
    }
  }

  double average = static_cast<double>(tot_bin_size) / static_cast<double>((I + 1) * (J + 1));

  log.Log() << "Average faces per set: " << average;
  log.Log() << "Maximum faces per set: " << max_bin_size << " at (i,j)= ( " << i_max << " , "
            << j_max << " )";

  if (i_max == I)
    log.Log() << "X greater than " << x_cuts[i_max - 1];
  else if (i_max == 0)
    log.Log() << "X less than " << x_cuts[0];
  else
    log.Log() << "X greater than " << x_cuts[i_max - 1] << " and less than " << x_cuts[i_max];

  if (j_max == J)
    log.Log() << "Y greater than " << y_cuts[j_max - 1];
  else if (j_max == 0)
    log.Log() << "Y less than " << y_cuts[0];
  else
    log.Log() << "Y greater than " << y_cuts[j_max - 1] << " and less than " << y_cuts[j_max];

  log.Log() << "Max-to-average ratio: " << static_cast<double>(max_bin_size) / average;
}

} // namespace opensn
