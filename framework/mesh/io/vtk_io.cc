// SPDX-FileCopyrightText: 2024 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#include "framework/mesh/io/mesh_io.h"
#include "framework/mesh/mesh/mesh.h"
#include "framework/runtime.h"
#include "framework/logging/log.h"
#include "framework/utils/utils.h"
#include "framework/utils/caliper_scopes.h"
#include "framework/mesh/mesh/grid_vtk_utils.h"
#include <vtkCell.h>
#include <vtkPolygon.h>
#include <vtkLine.h>
#include <vtkVertex.h>
#include <vtkUnstructuredGrid.h>
#include <vtkVariant.h>
#include <vtkCellData.h>
#include <vtkPointData.h>
#include <vtkSmartPointer.h>
#include <vtkXMLUnstructuredGridReader.h>
#include <vtkExodusIIReader.h>
#include <vtkInformation.h>
#include <vtkXMLPUnstructuredGridReader.h>
#include <vtkEnSightGoldBinaryReader.h>
#include <vtkMultiBlockDataSet.h>
#include <vtkCompositeDataIterator.h>
#include <vtkExodusIIWriter.h>
#include <vtkObjectFactory.h>
#include <vtkModelMetadata.h>
#include <algorithm>
#include <array>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <map>
#include <limits>
#include <memory>
#include <numeric>
#include <utility>

namespace opensn
{

namespace
{

std::shared_ptr<UnpartitionedMesh::LightWeightCell>
CreateCellFromVTKPolyhedron(vtkCell* vtk_cell)
{
  const std::string fname = "VTK mesh reader";

  CellType sub_type = CellType::POLYHEDRON;
  ;
  switch (vtk_cell->GetCellType())
  {
    case VTK_HEXAGONAL_PRISM:
    case VTK_PENTAGONAL_PRISM:
    case VTK_POLYHEDRON:
      sub_type = CellType::POLYHEDRON;
      break;
    case VTK_PYRAMID:
      sub_type = CellType::PYRAMID;
      break;
    case VTK_WEDGE:
      sub_type = CellType::WEDGE;
      break;
    case VTK_HEXAHEDRON:
    case VTK_VOXEL:
      sub_type = CellType::HEXAHEDRON;
      break;
    case VTK_TETRA:
      sub_type = CellType::TETRAHEDRON;
      break;
    default:
      throw std::logic_error(fname + ": Unsupported 3D cell type encountered.");
  }
  auto polyh_cell =
    std::make_shared<UnpartitionedMesh::LightWeightCell>(CellType::POLYHEDRON, sub_type);

  auto num_cpoints = vtk_cell->GetNumberOfPoints();
  auto num_cfaces = vtk_cell->GetNumberOfFaces();

  polyh_cell->vertex_ids.reserve(num_cpoints);
  auto* point_ids = vtk_cell->GetPointIds();
  for (int p = 0; p < num_cpoints; ++p)
  {
    uint64_t point_id = point_ids->GetId(p);
    polyh_cell->vertex_ids.push_back(point_id);
  }

  // A VTK voxel lists x-fastest rows on each z plane. Traverse each plane
  // around its perimeter before using the hexahedron face indices below.
  if (vtk_cell->GetCellType() == VTK_VOXEL)
  {
    std::swap(polyh_cell->vertex_ids[2], polyh_cell->vertex_ids[3]);
    std::swap(polyh_cell->vertex_ids[6], polyh_cell->vertex_ids[7]);
  }

  switch (sub_type)
  {
    case CellType::HEXAHEDRON:
    {
      std::vector<std::vector<uint64_t>> face_vids = {
        {1, 2, 6, 5}, {3, 0, 4, 7}, {2, 3, 7, 6}, {0, 1, 5, 4}, {4, 5, 6, 7}, {3, 2, 1, 0}};
      for (int f = 0; f < 6; ++f)
      {
        UnpartitionedMesh::LightWeightFace face;

        face.vertex_ids.reserve(4);
        for (int p = 0; p < 4; ++p)
          face.vertex_ids.push_back(polyh_cell->vertex_ids[face_vids[f][p]]);

        polyh_cell->faces.push_back(face);
      }
      break;
    }
    // For wedges, we need to remap cell faces
    case CellType::WEDGE:
    {
      std::vector<std::vector<uint64_t>> face_vids = {
        {0, 1, 4, 3}, {1, 2, 5, 4}, {2, 0, 3, 5}, {3, 4, 5}, {0, 2, 1}};
      for (int f = 0; f < 5; ++f)
      {
        UnpartitionedMesh::LightWeightFace face;

        face.vertex_ids.reserve(4);
        for (int p = 0; p < face_vids[f].size(); ++p)
          face.vertex_ids.push_back(polyh_cell->vertex_ids[face_vids[f][p]]);

        polyh_cell->faces.push_back(face);
      }
      break;
    }
    // We don't need cell vertex id remapping, but we need to impose our own face orientation
    case CellType::TETRAHEDRON:
    {
      std::vector<std::vector<uint64_t>> face_vids = {{0, 2, 1}, {0, 1, 3}, {0, 3, 2}, {3, 1, 2}};
      for (int f = 0; f < 4; ++f)
      {
        UnpartitionedMesh::LightWeightFace face;

        face.vertex_ids.reserve(3);
        for (int p = 0; p < 3; ++p)
          face.vertex_ids.push_back(polyh_cell->vertex_ids[face_vids[f][p]]);

        polyh_cell->faces.push_back(face);
      }
      break;
    }
    default:
    {
      polyh_cell->faces.reserve(num_cfaces);
      for (int f = 0; f < num_cfaces; ++f)
      {
        UnpartitionedMesh::LightWeightFace face;
        auto* vtk_face = vtk_cell->GetFace(f);
        auto num_face_points = vtk_face->GetNumberOfPoints();

        face.vertex_ids.reserve(num_face_points);
        auto* face_point_ids = vtk_face->GetPointIds();
        for (int p = 0; p < num_face_points; ++p)
        {
          uint64_t point_id = face_point_ids->GetId(p);
          face.vertex_ids.push_back(point_id);
        }

        polyh_cell->faces.push_back(face);
      }
      break;
    }
  }

  return polyh_cell;
}

std::shared_ptr<UnpartitionedMesh::LightWeightCell>
CreateCellFromVTKPolygon(vtkCell* vtk_cell)
{
  const std::string fname = "VTK mesh reader";

  CellType sub_type = CellType::POLYGON;
  switch (vtk_cell->GetCellType())
  {
    case VTK_POLYGON:
      sub_type = CellType::POLYGON;
      break;
    case VTK_QUAD:
    case VTK_PIXEL:
      sub_type = CellType::QUADRILATERAL;
      break;
    case VTK_TRIANGLE:
      sub_type = CellType::TRIANGLE;
      break;
    default:
      throw std::logic_error(fname + ": Unsupported 2D cell type encountered.");
  }

  auto poly_cell =
    std::make_shared<UnpartitionedMesh::LightWeightCell>(CellType::POLYGON, sub_type);

  auto num_cpoints = vtk_cell->GetNumberOfPoints();
  auto num_cfaces = num_cpoints;

  poly_cell->vertex_ids.reserve(num_cpoints);
  auto* point_ids = vtk_cell->GetPointIds();
  for (int p = 0; p < num_cpoints; ++p)
  {
    uint64_t point_id = point_ids->GetId(p);
    poly_cell->vertex_ids.push_back(point_id);
  }

  // A VTK pixel lists two x-fastest rows. The polygon edges follow the perimeter.
  if (vtk_cell->GetCellType() == VTK_PIXEL)
    std::swap(poly_cell->vertex_ids[2], poly_cell->vertex_ids[3]);

  poly_cell->faces.reserve(num_cfaces);
  for (int f = 0; f < num_cfaces; ++f)
  {
    UnpartitionedMesh::LightWeightFace face;

    auto v0_id = poly_cell->vertex_ids[f];
    auto v1_id = (f < (num_cfaces - 1)) ? poly_cell->vertex_ids[f + 1] : poly_cell->vertex_ids[0];

    face.vertex_ids.reserve(2);
    face.vertex_ids.push_back(v0_id);
    face.vertex_ids.push_back(v1_id);

    poly_cell->faces.push_back(face);
  }

  return poly_cell;
}

std::shared_ptr<UnpartitionedMesh::LightWeightCell>
CreateCellFromVTKLine(vtkCell* vtk_cell)
{
  const std::string fname = "VTK mesh reader";

  CellType sub_type = CellType::SLAB;
  switch (vtk_cell->GetCellType())
  {
    case VTK_LINE:
      sub_type = CellType::SLAB;
      break;
    default:
      throw std::logic_error(fname + ": Unsupported 1D cell type encountered.");
  }

  auto slab_cell = std::make_shared<UnpartitionedMesh::LightWeightCell>(CellType::SLAB, sub_type);

  auto* vtk_line = vtkLine::SafeDownCast(vtk_cell);
  auto num_cpoints = vtk_line->GetNumberOfPoints();
  auto num_cfaces = num_cpoints;

  slab_cell->vertex_ids.reserve(num_cpoints);
  auto* point_ids = vtk_line->GetPointIds();
  for (int p = 0; p < num_cpoints; ++p)
  {
    uint64_t point_id = point_ids->GetId(p);
    slab_cell->vertex_ids.push_back(point_id);
  }

  slab_cell->faces.reserve(num_cfaces);
  for (int f = 0; f < num_cfaces; ++f)
  {
    UnpartitionedMesh::LightWeightFace face;

    auto v_id = slab_cell->vertex_ids[f];

    face.vertex_ids.reserve(1);
    face.vertex_ids.push_back(v_id);

    slab_cell->faces.push_back(face);
  }

  return slab_cell;
}

std::shared_ptr<UnpartitionedMesh::LightWeightCell>
CreateCellFromVTKVertex(vtkCell* vtk_cell)
{
  auto point_cell =
    std::make_shared<UnpartitionedMesh::LightWeightCell>(CellType::GHOST, CellType::POINT);

  auto* vtk_vertex = vtkVertex::SafeDownCast(vtk_cell);
  auto num_cpoints = vtk_vertex->GetNumberOfPoints();

  point_cell->vertex_ids.reserve(num_cpoints);
  auto* point_ids = vtk_vertex->GetPointIds();
  for (int p = 0; p < num_cpoints; ++p)
  {
    uint64_t point_id = point_ids->GetId(p);
    point_cell->vertex_ids.push_back(point_id);
  }

  return point_cell;
}

void
CopyUGridCellsAndPoints(std::shared_ptr<UnpartitionedMesh> mesh,
                        vtkUnstructuredGrid& ugrid,
                        int dimension_to_copy,
                        const std::string& block_id_array_name,
                        bool merge_coincident_vertices = false,
                        std::vector<vtkTypeInt64>* ordered_point_ids = nullptr)
{
  const std::string fname = "VTK mesh reader";

  const vtkIdType total_cell_count = ugrid.GetNumberOfCells();
  const vtkIdType total_point_count = ugrid.GetNumberOfPoints();

  bool has_cell_gids = ugrid.GetCellData()->GetGlobalIds();
  bool has_pnts_gids = ugrid.GetPointData()->GetGlobalIds();
  bool has_global_ids = has_cell_gids and has_pnts_gids;

  auto* block_id_array = ugrid.GetCellData()->GetArray(block_id_array_name.c_str());
  if (not block_id_array)
    throw std::logic_error(fname + ": grid has no numeric '" + block_id_array_name + "' array.");
  if (block_id_array->GetNumberOfComponents() != 1 or
      block_id_array->GetNumberOfTuples() != total_cell_count)
    throw std::invalid_argument(fname + ": material array '" + block_id_array_name +
                                "' must have one value per cell.");

  const auto read_block_id = [block_id_array, &block_id_array_name](vtkIdType cell)
  {
    const double value = block_id_array->GetTuple1(cell);
    // Block IDs are unsigned, and a negative value would wrap to the ID of unassigned cells.
    if (not std::isfinite(value) or value != std::trunc(value) or value < 0.0 or
        value > std::numeric_limits<int>::max())
      throw std::invalid_argument("Material array '" + block_id_array_name +
                                  "' must contain a non-negative integer ID in range at cell " +
                                  std::to_string(cell) + ".");
    return static_cast<int>(value);
  };

  if (has_global_ids)
  {
    // VTK files may store global IDs as any integer type, for example Int32 or Int64.
    const auto sorted_source_indices =
      [&fname, merge_coincident_vertices, ordered_point_ids](
        vtkDataArray* global_ids, vtkIdType count, std::vector<vtkIdType>* point_map = nullptr)
    {
      if (not global_ids or not global_ids->IsIntegral() or
          global_ids->GetNumberOfComponents() != 1 or global_ids->GetNumberOfTuples() != count)
        throw std::invalid_argument(fname + ": VTK global IDs must be one integer per entry.");
      std::vector<vtkTypeInt64> ids(count);
      if (auto* id_array = vtkIdTypeArray::SafeDownCast(global_ids))
      {
        for (vtkIdType i = 0; i < count; ++i)
          ids[i] = id_array->GetValue(i);
      }
      else
      {
        for (vtkIdType i = 0; i < count; ++i)
        {
          bool valid = false;
          ids[i] = global_ids->GetVariantValue(i).ToTypeInt64(&valid);
          if (not valid)
            throw std::invalid_argument(fname + ": invalid VTK global ID at entry " +
                                        std::to_string(i) + ".");
        }
      }

      std::vector<vtkIdType> indices(count);
      std::iota(indices.begin(), indices.end(), vtkIdType{0});
      std::sort(indices.begin(),
                indices.end(),
                [&ids](vtkIdType lhs, vtkIdType rhs) { return ids[lhs] < ids[rhs]; });
      // The PVTU reader concatenates the point records of all pieces. A
      // shared point can occur several times with the same global ID, but
      // each cell must be unique. Distinct point IDs remain distinct.
      vtkIdType compact_id = -1;
      for (size_t i = 0; i < indices.size(); ++i)
      {
        const auto p = indices[i];
        if (i == 0 or ids[p] != ids[indices[i - 1]])
        {
          ++compact_id;
          if (point_map and ordered_point_ids)
            ordered_point_ids->push_back(ids[p]);
        }
        else if (not point_map or not merge_coincident_vertices)
          throw std::invalid_argument(fname + ": duplicate VTK global IDs.");
        if (point_map)
          (*point_map)[p] = compact_id;
      }
      return indices;
    };

    const auto cell_order =
      sorted_source_indices(ugrid.GetCellData()->GetGlobalIds(), total_cell_count);
    // Assign compact OpenSn IDs in increasing order of the source IDs. VTK
    // retains IDs from the parent mesh when exporting a submesh.
    std::vector<vtkIdType> node_map(total_point_count);
    const auto point_order =
      sorted_source_indices(ugrid.GetPointData()->GetGlobalIds(), total_point_count, &node_map);

    auto& vertices = mesh->GetVertices();
    vertices.reserve(total_point_count);
    for (const auto p : point_order)
    {
      const auto* point = ugrid.GetPoint(p);
      const auto index = static_cast<size_t>(node_map[p]);
      if (index < vertices.size())
      {
        const auto& shared = vertices[index];
        if (point[0] != shared.x or point[1] != shared.y or point[2] != shared.z)
          throw std::invalid_argument(
            fname + ": conflicting coordinates for shared global point ID at entry " +
            std::to_string(p) + ".");
        continue;
      }
      vertices.emplace_back(point[0], point[1], point[2]);
    }

    auto& cells = mesh->GetRawCells();
    cells.reserve(total_cell_count);
    for (const auto c : cell_order)
    {
      auto* vtk_cell = ugrid.GetCell(c);
      const auto vtk_celldim = vtk_cell->GetCellDimension();
      if (vtk_celldim != dimension_to_copy)
        throw std::invalid_argument(fname + ": cell " + std::to_string(c) +
                                    " has an inconsistent dimension.");

      std::shared_ptr<UnpartitionedMesh::LightWeightCell> raw_cell;
      if (vtk_celldim == 3)
        raw_cell = CreateCellFromVTKPolyhedron(vtk_cell);
      else if (vtk_celldim == 2)
        raw_cell = CreateCellFromVTKPolygon(vtk_cell);
      else if (vtk_celldim == 1)
        raw_cell = CreateCellFromVTKLine(vtk_cell);
      else if (vtk_celldim == 0)
        raw_cell = CreateCellFromVTKVertex(vtk_cell);
      else
        throw std::logic_error(fname + ": Unsupported cell dimension ." +
                               std::to_string(vtk_celldim));

      // Map the cell vertex-ids
      for (uint64_t& vid : raw_cell->vertex_ids)
        vid = node_map[vid];

      // Map face vertex-ids
      for (auto& face : raw_cell->faces)
        for (uint64_t& vid : face.vertex_ids)
          vid = node_map[vid];

      raw_cell->block_id = read_block_id(c);

      cells.push_back(std::move(raw_cell));
    }
  } // If global-ids available
  else
  {
    auto& raw_cells = mesh->GetRawCells();
    // Push cells
    for (vtkIdType c = 0; c < total_cell_count; ++c)
    {
      auto* vtk_cell = ugrid.GetCell(c);
      auto vtk_celldim = vtk_cell->GetCellDimension();

      if (vtk_celldim != dimension_to_copy)
        continue;

      if (vtk_celldim == 3)
        raw_cells.push_back(CreateCellFromVTKPolyhedron(vtk_cell));
      else if (vtk_celldim == 2)
        raw_cells.push_back(CreateCellFromVTKPolygon(vtk_cell));
      else if (vtk_celldim == 1)
        raw_cells.push_back(CreateCellFromVTKLine(vtk_cell));
      else if (vtk_celldim == 0)
        raw_cells.push_back(CreateCellFromVTKVertex(vtk_cell));
      else
        throw std::logic_error(fname + ": Unsupported cell dimension.");

      raw_cells.back()->block_id = read_block_id(c);
    }

    auto& vertices = mesh->GetVertices();
    vertices.reserve(total_point_count);
    // vtkAppendFilter passes through a single input, even with MergePointsOn().
    // A PVTU reader presents all pieces as one grid with separate point IDs.
    std::map<std::array<double, 3>, uint64_t> unique_vertices;
    std::vector<uint64_t> node_map(merge_coincident_vertices ? total_point_count : 0);
    for (vtkIdType p = 0; p < total_point_count; ++p)
    {
      const auto* point = ugrid.GetPoint(p);
      if (merge_coincident_vertices)
      {
        const std::array<double, 3> coords = {point[0], point[1], point[2]};
        if (not std::isfinite(coords[0]) or not std::isfinite(coords[1]) or
            not std::isfinite(coords[2]))
          throw std::invalid_argument(fname + ": mesh points must be finite.");
        const auto [it, inserted] = unique_vertices.emplace(coords, vertices.size());
        node_map[p] = it->second;
        if (not inserted)
          continue;
      }
      vertices.emplace_back(point[0], point[1], point[2]);
    }
    if (merge_coincident_vertices)
      for (const auto& cell : raw_cells)
      {
        for (auto& vid : cell->vertex_ids)
          vid = node_map[vid];
        for (auto& face : cell->faces)
          for (auto& vid : face.vertex_ids)
            vid = node_map[vid];
      }
  } // if no global-ids

  mesh->ComputeBoundingBox();

  log.Log() << fname + ": Done";
}

void
SetBoundaryIDsFromBlocks(std::shared_ptr<UnpartitionedMesh> mesh,
                         std::vector<vtkUGridPtrAndName>& bndry_grid_blocks,
                         const std::vector<vtkTypeInt64>& ordered_point_ids)
{
  const double EPSILON = 1.0e-12;
  auto& raw_cells = mesh->GetRawCells();
  // Build boundary faces
  std::vector<UnpartitionedMesh::LightWeightFace*> bndry_faces;
  for (auto& cell_ptr : raw_cells)
    for (auto& face : cell_ptr->faces)
      if (not face.has_neighbor)
        bndry_faces.push_back(&face);

  log.Log() << "Number of boundary faces: " << bndry_faces.size();

  // Build boundary vertex ids
  std::set<uint64_t> bndry_vids_set;
  for (const auto& face_ptr : bndry_faces)
    for (const auto vid : face_ptr->vertex_ids)
      bndry_vids_set.insert(vid);

  // Process each boundary block
  uint64_t bndry_id = 0;
  for (const auto& ugrid_name : bndry_grid_blocks)
  {
    auto ugrid = ugrid_name.first;

    mesh->AddBoundary(bndry_id, ugrid_name.second);

    // Build vertex map
    auto* global_ids = ugrid->GetPointData()->GetGlobalIds();
    const bool match_ids = not ordered_point_ids.empty() and global_ids and
                           global_ids->IsIntegral() and global_ids->GetNumberOfComponents() == 1 and
                           global_ids->GetNumberOfTuples() == ugrid->GetNumberOfPoints();
    bool mapping_failed = false;
    std::vector<size_t> vertex_map(ugrid->GetNumberOfPoints(), 0);
    for (vtkIdType p = 0; p < ugrid->GetNumberOfPoints(); ++p)
    {
      Vector3 point;
      ugrid->GetPoint(p, &point.x);

      bool map_found = false;
      if (match_ids)
      {
        // Exodus side sets carry the original node IDs. Distinct nodes may
        // share a coordinate where separate volumes meet at a corner.
        bool valid = false;
        const auto id = global_ids->GetVariantValue(p).ToTypeInt64(&valid);
        const auto it = std::lower_bound(ordered_point_ids.begin(), ordered_point_ids.end(), id);
        if (valid and it != ordered_point_ids.end() and *it == id)
        {
          const auto vid = static_cast<uint64_t>(it - ordered_point_ids.begin());
          if (bndry_vids_set.count(vid) and
              (point - mesh->GetVertices()[vid]).NormSquare() < EPSILON)
          {
            vertex_map[p] = vid;
            map_found = true;
          }
        }
      }
      else
      {
        for (const auto vid : bndry_vids_set)
          if ((point - mesh->GetVertices()[vid]).NormSquare() < EPSILON)
          {
            vertex_map[p] = vid;
            map_found = true;
            break;
          }
      }

      if (not map_found)
      {
        log.Log0Warning() << "VTK mesh reader: Failed to map vertex " + point.PrintStr() +
                               " for boundary " + ugrid_name.second +
                               ", so the boundary assignment was skipped";
        mapping_failed = true;
        break;
      }
    } // for point in boundary block

    if (mapping_failed)
      continue;

    // Build vertex subscriptions
    std::map<uint64_t, std::set<size_t>> vertex_face_subs;
    for (size_t f = 0; f < bndry_faces.size(); ++f)
      for (const auto vid : bndry_faces[f]->vertex_ids)
        vertex_face_subs[vid].insert(f);

    // Process each cell in bndry block
    size_t num_faces_boundarified = 0;
    const auto& bndry_block = ugrid_name.first;
    size_t num_bndry_block_cells = bndry_block->GetNumberOfCells();
    for (size_t bc = 0; bc < num_bndry_block_cells; ++bc)
    {
      auto* bndry_cell = bndry_block->GetCell(static_cast<vtkIdType>(bc));

      // Build list of face candidates and vertex set
      std::set<size_t> face_ids_short_list;
      std::set<uint64_t> bndry_cell_id_set;
      size_t num_points = bndry_cell->GetNumberOfPoints();
      for (size_t p = 0; p < num_points; ++p)
      {
        auto point_id = bndry_cell->GetPointId(static_cast<int>(p));
        bndry_cell_id_set.insert(vertex_map[point_id]);
        for (size_t face_id : vertex_face_subs[vertex_map[point_id]])
          face_ids_short_list.insert(face_id);
      } // for point p

      for (size_t face_id : face_ids_short_list)
      {
        auto& face = bndry_faces[face_id];
        const auto& face_vids = face->vertex_ids;
        std::set<uint64_t> face_id_set(face_vids.begin(), face_vids.end());

        if (face_id_set == bndry_cell_id_set)
        {
          face->neighbor = bndry_id;
          ++num_faces_boundarified;
        }
      } // for face_id
    } // for boundary cell bc

    log.Log() << "UnpartitionedMesh: assigned " << num_faces_boundarified << " to boundary id "
              << bndry_id << " with name " << ugrid_name.second;

    ++bndry_id;
  } // for boundary_block
}

// VTK 9.3 through 9.7 allocate these maps lazily for node and side sets but omit
// their cleanup in ~vtkExodusIIWriter. Clear the pointers before base destruction.
class ExodusWriter final : public vtkExodusIIWriter
{
public:
  static ExodusWriter* New();

protected:
  ~ExodusWriter() override
  {
    using IdMap = std::map<vtkIdType, vtkIdType>;
    const std::unique_ptr<IdMap> nodes(std::exchange(this->LocalNodeIdMap, nullptr));
    const std::unique_ptr<IdMap> elements(std::exchange(this->LocalElementIdMap, nullptr));
  }
};

vtkStandardNewMacro(ExodusWriter);

// SourceElementSide is zero-based. vtkExodusIIWriter converts VTK hex and
// wedge side indices to Exodus order, but passes the other indices through.
int
GetExportSide(vtkCell* element, const CellFace& face)
{
  const int dim = element->GetCellDimension();
  if (dim == 1)
    return static_cast<int>(
      element->GetPointIds()->IsId(static_cast<vtkIdType>(face.vertex_ids.front())));

  const int count = dim == 3 ? element->GetNumberOfFaces() : element->GetNumberOfEdges();
  for (int f = 0; f < count; ++f)
  {
    auto* candidate = dim == 3 ? element->GetFace(f) : element->GetEdge(f);
    auto* ids = candidate->GetPointIds();
    if (static_cast<size_t>(ids->GetNumberOfIds()) != face.vertex_ids.size() or
        not std::all_of(face.vertex_ids.begin(),
                        face.vertex_ids.end(),
                        [ids](uint64_t id) { return ids->IsId(static_cast<vtkIdType>(id)) >= 0; }))
      continue;

    // VTK lists the pyramid base first, Exodus last. For a triangle in a
    // three-coordinate file, Exodus lists the front and back before the edges.
    if (element->GetCellType() == VTK_PYRAMID)
      return f == 0 ? 4 : f - 1;
    if (element->GetCellType() == VTK_TRIANGLE)
      return f + 2;
    return f;
  }
  return -1;
}

// Hold references to the leaf grids across subsequent updates of the reader.
std::vector<vtkUGridPtrAndName>
GetExodusBlocks(vtkExodusIIReader& reader)
{
  auto* multiblock = reader.GetOutput();

  std::vector<vtkUGridPtrAndName> grid_blocks;
  auto iter_a = vtkSmartPointer<vtkCompositeDataIterator>::Take(multiblock->NewIterator());
  iter_a->GoToFirstItem();
  while (not iter_a->IsDoneWithTraversal())
  {
    auto* block_a = iter_a->GetCurrentDataObject();

    const std::string block_name =
      StringTrim(iter_a->GetCurrentMetaData()->Get(vtkCompositeDataSet::NAME()));

    if (block_a->GetDataObjectType() == VTK_UNSTRUCTURED_GRID)
    {
      grid_blocks.emplace_back(vtkUnstructuredGrid::SafeDownCast(block_a), block_name);

      log.Log() << "Reading block " << block_name
                << " Number of cells: " << grid_blocks.back().first->GetNumberOfCells()
                << " Number of points: " << grid_blocks.back().first->GetNumberOfPoints();
    }

    iter_a->GoToNextItem();
  }
  return grid_blocks;
}

} // namespace

std::shared_ptr<UnpartitionedMesh>
MeshIO::FromExodusII(const UnpartitionedMesh::Options& options)
{
  log.Log() << "Reading ExodusII file: " << options.file_name;

  std::shared_ptr<UnpartitionedMesh> mesh = std::make_shared<UnpartitionedMesh>();

  // Read the file
  auto reader = vtkSmartPointer<vtkExodusIIReader>::New();
  reader->SetFileName(options.file_name.c_str());

  if (not reader->CanReadFile(options.file_name.c_str()))
    throw std::logic_error("Unable to read file-type with this routine");

  reader->UpdateInformation();
  if (not options.block_id_fieldname.empty() and options.block_id_fieldname != "BlockID")
    reader->SetElementResultArrayStatus(options.block_id_fieldname.c_str(), 1);

  // VTK can copy a node set's size from the element ID array, reading past its end
  // when the set has more nodes than the mesh has elements. Read node sets separately.
  reader->SetAllArrayStatus(vtkExodusIIReader::NODE_SET_CONN, 0);
  reader->SetAllArrayStatus(vtkExodusIIReader::SIDE_SET, 1);
  reader->SetAllArrayStatus(vtkExodusIIReader::SIDE_SET_CONN, 1);

  // The exodusII file format ships blocks of elements
  // together with their points/vertices as self-contained (localized)
  // unstructured meshes. To relate these localized blocks to the original
  // mesh, where are the blocks formed a whole, we need to know the mapping
  // from block-local ids to the original ids. This information can
  // be derived from the GlobalNodeID arrays loaded onto point-data and
  // cell-data. Again, this information is not read by default so we have to
  // turn this on.
  reader->SetGenerateGlobalNodeIdArray(true);
  reader->SetGenerateGlobalElementIdArray(true);
  reader->Update();

  auto grid_blocks = GetExodusBlocks(*reader);
  // Get the main + bndry blocks
  const int max_dimension = FindHighestDimension(grid_blocks);
  log.Log0Verbose1() << "Maximum dimension : " << max_dimension << "\n";
  std::vector<vtkUGridPtrAndName> domain_grid_blocks =
    GetBlocksOfDesiredDimension(grid_blocks, max_dimension);
  std::vector<vtkUGridPtrAndName> bndry_grid_blocks =
    GetBlocksOfDesiredDimension(grid_blocks, max_dimension - 1);

  // Only a 1D mesh has zero-dimensional boundaries. Keep the global node IDs for
  // matching endpoints. Node sets follow side sets, as in the reader's output, so
  // the node set names an endpoint that both kinds of set cover.
  if (max_dimension == 1 and reader->GetNumberOfNodeSetArrays() > 0)
  {
    reader->SetGenerateGlobalElementIdArray(false);
    reader->SetAllArrayStatus(vtkExodusIIReader::ELEM_BLOCK_ELEM_CONN, 0);
    reader->SetAllArrayStatus(vtkExodusIIReader::SIDE_SET_CONN, 0);
    reader->SetAllArrayStatus(vtkExodusIIReader::NODE_SET_CONN, 1);
    reader->Update();
    auto node_blocks = GetExodusBlocks(*reader);
    auto endpoints = GetBlocksOfDesiredDimension(node_blocks, 0);
    bndry_grid_blocks.insert(bndry_grid_blocks.end(), endpoints.begin(), endpoints.end());
  }

  // Process blocks
  SetBlockIDArrays(domain_grid_blocks);
  auto ugrid = ConsolidateGridBlocks(domain_grid_blocks, options.block_id_fieldname);

  // Copy Data
  // Block-IDs will get set from block-id arrays
  std::vector<vtkTypeInt64> ordered_point_ids;
  CopyUGridCellsAndPoints(mesh,
                          *ugrid,
                          max_dimension,
                          options.block_id_fieldname,
                          false,
                          bndry_grid_blocks.empty() ? nullptr : &ordered_point_ids);

  // Always do this
  mesh->SetDimension(max_dimension);
  mesh->SetType(UNSTRUCTURED);

  mesh->ComputeCentroids();
  mesh->CheckQuality();
  mesh->BuildMeshConnectivity();

  // Set boundary ids
  SetBoundaryIDsFromBlocks(mesh, bndry_grid_blocks, ordered_point_ids);

  log.Log() << "Done reading ExodusII file: " << options.file_name;

  return mesh;
}

std::shared_ptr<UnpartitionedMesh>
MeshIO::FromVTU(const UnpartitionedMesh::Options& options)
{
  log.Log() << "Reading VTU file: " << options.file_name;

  std::shared_ptr<UnpartitionedMesh> mesh = std::make_shared<UnpartitionedMesh>();

  // Read the file
  auto reader = vtkSmartPointer<vtkXMLUnstructuredGridReader>::New();
  reader->SetFileName(options.file_name.c_str());

  if (not reader->CanReadFile(options.file_name.c_str()))
    throw std::logic_error("Unable to read file-type with this routine");
  reader->UpdateInformation();
  reader->Update();

  // Get all the grid blocks
  // For vtu files this is very simple. The
  // output of the reader is an UnstructuredGrid.
  auto ugrid_main = vtkUGridPtr(reader->GetOutput());
  std::vector<vtkUGridPtrAndName> grid_blocks = {{ugrid_main, ""}};

  // Get the main + bndry blocks
  const int max_dimension = FindHighestDimension(grid_blocks);
  log.Log0Verbose1() << "Maximum dimension : " << max_dimension << "\n";
  std::vector<vtkUGridPtrAndName> domain_grid_blocks =
    GetBlocksOfDesiredDimension(grid_blocks, max_dimension);
  std::vector<vtkUGridPtrAndName> bndry_grid_blocks =
    GetBlocksOfDesiredDimension(grid_blocks, max_dimension - 1);

  // Process blocks
  auto ugrid = ConsolidateGridBlocks(domain_grid_blocks, options.block_id_fieldname);

  // Copy Data
  CopyUGridCellsAndPoints(mesh, *ugrid, max_dimension, options.block_id_fieldname);

  // Always do this
  mesh->SetDimension(max_dimension);
  mesh->SetType(UNSTRUCTURED);

  mesh->ComputeCentroids();
  mesh->CheckQuality();
  mesh->BuildMeshConnectivity();

  log.Log() << "Done reading VTU file: " << options.file_name;

  return mesh;
}

std::shared_ptr<UnpartitionedMesh>
MeshIO::FromPVTU(const UnpartitionedMesh::Options& options)
{
  log.Log() << "Reading PVTU file: " << options.file_name;

  std::shared_ptr<UnpartitionedMesh> mesh = std::make_shared<UnpartitionedMesh>();

  // Read the file
  auto reader = vtkSmartPointer<vtkXMLPUnstructuredGridReader>::New();
  reader->SetFileName(options.file_name.c_str());

  if (not reader->CanReadFile(options.file_name.c_str()))
    throw std::logic_error("Unable to read file-type with this routine");
  reader->UpdateInformation();
  reader->Update();

  // Get all the grid blocks
  // For vtu files this is very simple. The
  // output of the reader is an UnstructuredGrid.
  auto ugrid_main = vtkUGridPtr(reader->GetOutput());
  std::vector<vtkUGridPtrAndName> grid_blocks = {{ugrid_main, ""}};

  // Get the main + bndry blocks
  const int max_dimension = FindHighestDimension(grid_blocks);
  log.Log0Verbose1() << "Maximum dimension : " << max_dimension << "\n";
  std::vector<vtkUGridPtrAndName> domain_grid_blocks =
    GetBlocksOfDesiredDimension(grid_blocks, max_dimension);
  std::vector<vtkUGridPtrAndName> bndry_grid_blocks =
    GetBlocksOfDesiredDimension(grid_blocks, max_dimension - 1);

  // Process blocks
  auto ugrid = ConsolidateGridBlocks(domain_grid_blocks, options.block_id_fieldname);

  // Copy Data
  CopyUGridCellsAndPoints(mesh, *ugrid, max_dimension, options.block_id_fieldname, true);

  // Always do this
  mesh->SetDimension(max_dimension);
  mesh->SetType(UNSTRUCTURED);

  mesh->ComputeCentroids();
  mesh->CheckQuality();
  mesh->BuildMeshConnectivity();

  log.Log() << "Done reading PVTU file: " << options.file_name;

  return mesh;
}

std::shared_ptr<UnpartitionedMesh>
MeshIO::FromEnsightGold(const UnpartitionedMesh::Options& options)
{
  log.Log() << "Reading Ensight-Gold file: " << options.file_name;

  std::shared_ptr<UnpartitionedMesh> mesh = std::make_shared<UnpartitionedMesh>();

  // Read the file
  auto reader = vtkSmartPointer<vtkEnSightGoldBinaryReader>::New();
  reader->SetCaseFileName(options.file_name.c_str());

  if (not reader->CanReadFile(options.file_name.c_str()))
    throw std::logic_error("Unable to read file-type with this routine");
  reader->UpdateInformation();
  reader->Update();

  // Get all the grid blocks
  auto* multiblock = reader->GetOutput();

  std::vector<vtkUGridPtrAndName> grid_blocks;
  auto iter_a = vtkSmartPointer<vtkCompositeDataIterator>::Take(multiblock->NewIterator());
  iter_a->GoToFirstItem();
  while (not iter_a->IsDoneWithTraversal())
  {
    auto* block_a = iter_a->GetCurrentDataObject();

    const std::string block_name =
      StringTrim(iter_a->GetCurrentMetaData()->Get(vtkCompositeDataSet::NAME()));

    if (block_a->GetDataObjectType() == VTK_UNSTRUCTURED_GRID)
    {
      grid_blocks.emplace_back(
        vtkUnstructuredGrid::SafeDownCast(block_a),
        StringTrim(iter_a->GetCurrentMetaData()->Get(vtkCompositeDataSet::NAME())));

      log.Log() << "Reading block " << block_name
                << " Number of cells: " << grid_blocks.back().first->GetNumberOfCells()
                << " Number of points: " << grid_blocks.back().first->GetNumberOfPoints();
    }

    iter_a->GoToNextItem();
  }

  if (grid_blocks.empty())
    throw std::runtime_error("EnSight Gold case '" + options.file_name +
                             "' contains no readable unstructured geometry.");

  // Get the main + bndry blocks
  const int max_dimension = FindHighestDimension(grid_blocks);
  log.Log0Verbose1() << "Maximum dimension : " << max_dimension << "\n";
  std::vector<vtkUGridPtrAndName> domain_grid_blocks =
    GetBlocksOfDesiredDimension(grid_blocks, max_dimension);
  std::vector<vtkUGridPtrAndName> bndry_grid_blocks =
    GetBlocksOfDesiredDimension(grid_blocks, max_dimension - 1);

  // Process blocks
  // The part index gives the "BlockID" array. Another block_id_fieldname names a per-element
  // variable of the case file.
  SetBlockIDArrays(domain_grid_blocks);
  auto ugrid = ConsolidateGridBlocks(domain_grid_blocks, options.block_id_fieldname);

  // Copy Data
  // Block-IDs will get set form block-id arrays
  std::vector<vtkTypeInt64> ordered_point_ids;
  CopyUGridCellsAndPoints(mesh,
                          *ugrid,
                          max_dimension,
                          options.block_id_fieldname,
                          false,
                          bndry_grid_blocks.empty() ? nullptr : &ordered_point_ids);

  // Always do this
  mesh->SetDimension(max_dimension);
  mesh->SetType(UNSTRUCTURED);

  mesh->ComputeCentroids();
  mesh->CheckQuality();
  mesh->BuildMeshConnectivity();

  // Set boundary ids
  SetBoundaryIDsFromBlocks(mesh, bndry_grid_blocks, ordered_point_ids);

  log.Log() << "Done reading Ensight-Gold file: " << options.file_name;

  return mesh;
}

void
MeshIO::ToOBJ(const std::shared_ptr<Mesh>& grid, const char* file_name, bool per_material)
{
  if (not per_material)
  {
    std::ofstream of(file_name);

    if (!of)
      throw std::logic_error("Could not open file '" + std::string(file_name) + "' for writing.");

    // Develop list of faces and nodes
    std::set<uint64_t> nodes_set;
    std::vector<CellFace> faces_to_export;
    for (const auto& cell : grid->GetLocalCells())
    {
      if (cell->GetType() == CellType::POLYHEDRON)
      {
        for (auto& face : cell->faces)
        {
          if (not face.has_neighbor)
          {
            faces_to_export.push_back(face);

            for (auto vid : face.vertex_ids)
              nodes_set.insert(vid);
          } // if boundary
        } // for face
      } // if polyhedron
    } // for local cell

    // Write header
    of << "# Exported mesh file from Extrusion script\n";
    std::string str_file_name(file_name);
    std::string file_base_name = str_file_name.substr(0, str_file_name.find('.'));
    of << "o " << file_base_name << "\n";

    // Develop node mapping and write them
    std::vector<int> node_mapping(grid->GetGlobalVertexCount(), -1);

    // Preserve distinct vertices and the directions of oblique face normals.
    of << std::setprecision(std::numeric_limits<double>::max_digits10);
    int node_counter = 0;
    for (auto node : nodes_set)
    {
      node_counter++;
      auto node_g_index = node;
      node_mapping[node_g_index] = node_counter;

      Vector3 cur_v = grid->GlobalVertex(node_g_index);

      of << "v " << cur_v.x << " " << cur_v.y << " " << cur_v.z << "\n";
    }

    // Write face normals
    for (const auto& face : faces_to_export)
      of << "vn " << face.normal.x << " " << face.normal.y << " " << face.normal.z << "\n";

    // Write faces
    int normal_counter = 0;
    for (const auto& face : faces_to_export)
    {
      normal_counter++;
      of << "f";

      for (auto v_g_index : face.vertex_ids)
        of << " " << node_mapping[v_g_index] << "//" << normal_counter;

      of << "\n";
    }

    log.Log() << "Exported Volume mesh to " << str_file_name;
  } // Whole mesh
  // PER MATERIAL
  else
  {
    throw std::logic_error("OBJ export no longer supports one file per material.");
  } // if per material
  opensn::mpi_comm.barrier();
}

void
MeshIO::ToExodusII(const std::shared_ptr<Mesh>& grid,
                   const std::string& file_name,
                   bool write_node_sets,
                   bool write_side_sets)
{
  const std::string fname = "Exodus II mesh export";
  log.Log() << "Exporting mesh to ExodusII file with base " << file_name;

  if (opensn::mpi_comm.size() != 1)
    throw std::logic_error(fname + ": Currently this routine is only allowed in serial.");

  // Check block consistency
  std::map<int, CellType> block_id_map;
  for (const auto& cell : grid->GetLocalCells())
  {
    const auto blk_id = static_cast<int>(cell->block_id);
    if (block_id_map.count(blk_id) == 0)
      block_id_map[blk_id] = cell->GetSubType();
    else
    {
      if (cell->GetSubType() != block_id_map.at(blk_id))
        throw std::logic_error(fname + ": Block id " + std::to_string(blk_id) +
                               " appearing for more than one cell type.");
    }
  }

  // Create unstructured meshes for each block-type pair
  vtkNew<vtkMultiBlockDataSet> grid_blocks;
  int max_dimension = 0;
  {
    vtkNew<vtkUnstructuredGrid> ugrid;
    vtkNew<vtkPoints> points;

    points->SetDataType(VTK_DOUBLE);

    vtkNew<vtkIdTypeArray> global_node_id_list;
    global_node_id_list->SetName("GlobalNodeId");

    vtkNew<vtkIdTypeArray> global_elem_id_list;
    global_elem_id_list->SetName("GlobalElementId");

    vtkNew<vtkIntArray> block_id_list;
    block_id_list->SetName("BlockID");

    // Load vertices
    const size_t num_verts = grid->GetGlobalVertexCount();
    for (size_t v = 0; v < num_verts; ++v)
    {
      const auto& vertex = grid->GlobalVertex(v);
      points->InsertNextPoint(vertex.x, vertex.y, vertex.z);

      // Exodus node- and cell indices are 1-based therefore we add a 1 here.
      global_node_id_list->InsertNextValue(static_cast<vtkIdType>(v) + 1);
    }

    // Load cells
    for (const auto& cell : grid->GetLocalCells())
    {
      if (cell->GetSubType() == CellType::POLYGON or cell->GetSubType() == CellType::POLYHEDRON)
        throw std::logic_error(fname + ": Cell-subtype \"" + CellTypeName(cell->GetSubType()) +
                               "\" encountered that is not supported by ExodusII.");
      // Every vertex is a point, in the order of the vertex IDs.
      UploadCellGeometryContinuous(*cell, cell->vertex_ids, ugrid);
      block_id_list->InsertNextValue(static_cast<int>(cell->block_id));
      max_dimension = std::max(max_dimension, Mesh::GetCellDimension(*cell));

      // Exodus node- and cell indices are 1-based therefore we add a 1 here.
      global_elem_id_list->InsertNextValue(static_cast<vtkIdType>(cell->global_id) +
                                           static_cast<vtkIdType>(1));
    } // for local cells

    // Set arrays
    ugrid->SetPoints(points);
    ugrid->GetPointData()->AddArray(global_node_id_list);
    ugrid->GetCellData()->AddArray(global_elem_id_list);
    ugrid->GetCellData()->AddArray(block_id_list);

    ugrid->GetPointData()->SetActiveGlobalIds("GlobalNodeId");
    ugrid->GetCellData()->SetActiveGlobalIds("GlobalElementId");

    // Set block
    grid_blocks->SetBlock(0, ugrid);

    log.Log() << "Writing grid block "
              << " Number of cells: " << ugrid->GetNumberOfCells()
              << " Number of points: " << ugrid->GetNumberOfPoints();
  } // end of grid_blocks assignment

  // Separate faces by boundary id
  struct FaceInfo
  {
    CellFace const* face_ptr;
    uint64_t source_cell_id;
    int source_face_id;
  };
  std::map<uint64_t, std::vector<FaceInfo>> boundary_id_faces_map;
  // UploadCellGeometryContinuous preserves vertex IDs and cell order. Use
  // the actual VTK connectivity since OpenSn generators and importers may
  // list the same cell's faces in different orders.
  auto* elements = vtkUnstructuredGrid::SafeDownCast(grid_blocks->GetBlock(0));
  vtkIdType element_id = 0;
  for (const auto& cell : grid->GetLocalCells())
  {
    vtkCell* element = nullptr;
    for (const auto& face : cell->faces)
    {
      if (face.has_neighbor)
        continue;

      int side = 0;
      if (write_side_sets)
      {
        if (not element)
          element = elements->GetCell(element_id);
        side = GetExportSide(element, face);
        if (side < 0)
          throw std::logic_error(fname + ": could not match a boundary face on cell " +
                                 std::to_string(cell->global_id) + " to its VTK side.");
      }
      boundary_id_faces_map[face.neighbor_id].push_back({&face, cell->global_id, side});
    }
    ++element_id;
  }

  // Make NodeSets and/or SideSets
  vtkNew<vtkMultiBlockDataSet> nodesets_blocks;
  vtkNew<vtkMultiBlockDataSet> sidesets_blocks;
  for (const auto& [bndry_id, face_list] : boundary_id_faces_map)
  {
    const std::string block_name = grid->GetBoundaryIDMap().at(bndry_id);
    log.Log0Verbose1() << "bid: " + std::to_string(bndry_id) + " name=\"" + block_name + "\"";

    // NodeSet
    {
      vtkNew<vtkUnstructuredGrid> ugrid;
      vtkNew<vtkPoints> points;

      points->SetDataType(VTK_DOUBLE);

      vtkNew<vtkIdTypeArray> node_global_ids;
      node_global_ids->SetName("GlobalNodeId");

      // Build vertex set
      std::set<uint64_t> vid_set;
      for (const auto& face_info : face_list)
        for (uint64_t vid : face_info.face_ptr->vertex_ids)
          vid_set.insert(vid);

      // Build vertex map
      std::vector<uint64_t> vertex_map(grid->GetGlobalVertexCount(), 0);
      {
        uint64_t mapped_id = 0;
        for (uint64_t vid : vid_set)
          vertex_map[vid] = mapped_id++;
      }

      // Load vertices
      for (uint64_t vid : vid_set)
      {
        const auto& vertex = grid->GlobalVertex(vid);
        points->InsertNextPoint(vertex.x, vertex.y, vertex.z);

        // Exodus node- and cell indices are 1-based therefore we add a 1 here.
        node_global_ids->InsertNextValue(static_cast<vtkIdType>(vid) + static_cast<vtkIdType>(1));
      }

      // Load cells
      for (uint64_t vid : vid_set)
      {
        std::vector<vtkIdType> cell_vids = {static_cast<vtkIdType>(vertex_map[vid])};
        ugrid->InsertNextCell(VTK_VERTEX, static_cast<vtkIdType>(1), cell_vids.data());
      }

      ugrid->SetPoints(points);
      ugrid->GetPointData()->AddArray(node_global_ids);

      ugrid->GetPointData()->SetActiveGlobalIds("GlobalNodeId");

      nodesets_blocks->SetBlock(bndry_id, ugrid);
      nodesets_blocks->GetMetaData(bndry_id)->Set(vtkCompositeDataSet::NAME(), block_name);

      log.Log() << "Writing node set block " << block_name
                << " Number of cells: " << ugrid->GetNumberOfCells()
                << " Number of points: " << ugrid->GetNumberOfPoints();
    }

    // SideSet
    {
      vtkNew<vtkUnstructuredGrid> ugrid;
      vtkNew<vtkPoints> points;

      points->SetDataType(VTK_DOUBLE);

      vtkNew<vtkIdTypeArray> src_cell_global_ids;
      vtkNew<vtkIntArray> src_cell_face_id;
      src_cell_global_ids->SetName("SourceElementId");
      src_cell_face_id->SetName("SourceElementSide");

      // Build vertex set
      std::set<uint64_t> vid_set;
      for (const auto& face_info : face_list)
        for (uint64_t vid : face_info.face_ptr->vertex_ids)
          vid_set.insert(vid);

      // Build vertex map
      std::vector<uint64_t> vertex_map(grid->GetGlobalVertexCount(), 0);
      {
        uint64_t mapped_id = 0;
        for (uint64_t vid : vid_set)
          vertex_map[vid] = mapped_id++;
      }

      // Load vertices
      for (uint64_t vid : vid_set)
      {
        const auto& vertex = grid->GlobalVertex(vid);
        points->InsertNextPoint(vertex.x, vertex.y, vertex.z);
      }

      // Load faces
      for (const auto& face_info : face_list)
      {
        UploadFaceGeometry(*face_info.face_ptr, vertex_map, ugrid);
        src_cell_global_ids->InsertNextValue(static_cast<vtkIdType>(face_info.source_cell_id));
        src_cell_face_id->InsertNextValue(face_info.source_face_id);
      }

      ugrid->SetPoints(points);
      ugrid->GetCellData()->AddArray(src_cell_global_ids);
      ugrid->GetCellData()->AddArray(src_cell_face_id);

      sidesets_blocks->SetBlock(bndry_id, ugrid);
      sidesets_blocks->GetMetaData(bndry_id)->Set(vtkCompositeDataSet::NAME(), block_name);

      log.Log() << "Writing side set block " << block_name
                << " Number of cells: " << ugrid->GetNumberOfCells()
                << " Number of points: " << ugrid->GetNumberOfPoints();
    } // End of side-set
  }

  // Write the file
  unsigned int next_block = 0;
  vtkNew<vtkMultiBlockDataSet> main_block;
  main_block->SetBlock(next_block++, grid_blocks);
  if (write_node_sets)
  {
    log.Log0Verbose1() << "Exporting node set";
    main_block->SetBlock(next_block, nodesets_blocks);
    main_block->GetMetaData(next_block++)->Set(vtkCompositeDataSet::NAME(), "Node Sets");
  }
  if (write_side_sets)
  {
    log.Log0Verbose1() << "Exporting side set";
    main_block->SetBlock(next_block, sidesets_blocks);
    main_block->GetMetaData(next_block++)->Set(vtkCompositeDataSet::NAME(), "Side Sets");
  }

  vtkNew<ExodusWriter> writer;
  writer->SetBlockIdArrayName("BlockID");

  writer->SetFileName(file_name.c_str());
  writer->SetStoreDoubles(1);

  writer->SetInputData(main_block);

  writer->WriteOutGlobalNodeIdArrayOff();
  writer->WriteOutGlobalElementIdArrayOff();
  writer->WriteOutBlockIdArrayOff();

  writer->Write();

  auto* em = writer->GetModelMetadata();

  log.Log() << "Num blocks   :  " << em->GetNumberOfBlocks();
  log.Log() << "Num node sets:  " << em->GetNumberOfNodeSets();
  log.Log() << "Num side sets:  " << em->GetNumberOfSideSets();
  log.Log() << "Dimension    :  " << em->GetDimension();
  log.Log() << "Done exporting mesh to ExodusII";

  opensn::mpi_comm.barrier();
}

void
MeshIO::ToPVTU(const std::shared_ptr<Mesh>& grid, const std::string& file_base_name)
{
  CaliperRegionScope cali_output_scope("Output", CaliperOutputScopeDepth());

  log.Log() << "Exporting mesh to VTK files with base " << file_base_name;

  auto ugrid = PrepareVtkUnstructuredGrid(grid, false);

  WritePVTUFiles(ugrid, file_base_name);

  log.Log() << "Done exporting mesh to VTK";

  opensn::mpi_comm.barrier();
}

} // namespace opensn
