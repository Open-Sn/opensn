// SPDX-FileCopyrightText: 2024 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#include "framework/mesh/mesh/mesh.h"
#include "framework/math/spatial_discretization/finite_element/piecewise_linear/piecewise_linear_continuous.h"
#include "framework/mesh/mesh/grid_face_histogram.h"
#include "framework/mesh/mesh/grid_vtk_utils.h"
#include "framework/mesh/logical_volume/logical_volume.h"
#include "framework/mesh/raytrace/material_hull.h"
#include "framework/mesh/mesh/cell.h"
#include "framework/data_types/ndarray.h"
#include "framework/logging/log.h"
#include "framework/utils/error.h"
#include "framework/runtime.h"
#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <numbers>
#include <set>
#include <stdexcept>
#include <string>

namespace opensn
{

Mesh::Mesh()
  : dim_(0),
    mesh_type_(UNSTRUCTURED),
    coord_sys_(CoordinateSystemType::UNDEFINED),
    extruded_(false),
    num_partitions_(opensn::mpi_comm.size()),
    global_vertex_count_(0)
{
}

GeometryType
Mesh::GetGeometryType() const
{
  switch (coord_sys_)
  {
    case CoordinateSystemType::CARTESIAN:
    {
      switch (dim_)
      {
        case 1:
          return GeometryType::ONED_SLAB;
        case 2:
          return GeometryType::TWOD_CARTESIAN;
        case 3:
          return GeometryType::THREED_CARTESIAN;
        default:
          break;
      }
      break;
    }
    case CoordinateSystemType::CYLINDRICAL:
    {
      switch (dim_)
      {
        case 1:
          return GeometryType::ONED_CYLINDRICAL;
        case 2:
          return GeometryType::TWOD_CYLINDRICAL;
        default:
          break;
      }
      break;
    }
    case CoordinateSystemType::SPHERICAL:
    {
      switch (dim_)
      {
        case 1:
          return GeometryType::ONED_SPHERICAL;
        default:
          break;
      }
      break;
    }
    default:
      break;
  }

  return GeometryType::INVALID;
}

std::array<size_t, 3>
Mesh::GetIJKInfo() const
{
  if (GetType() != ORTHOGONAL)
    throw std::logic_error("IJK information is only available for orthogonal meshes.");

  return {ortho_attributes_.Nx, ortho_attributes_.Ny, ortho_attributes_.Nz};
}

size_t
Mesh::GetGlobalNumberOfCells() const
{
  size_t num_cells = local_cells_.size();
  mpi_comm.all_reduce(num_cells, mpi::op::sum<size_t>());
  return num_cells;
}

std::vector<uint64_t>
Mesh::GetUniqueBoundaryIDs() const
{
  mpi_comm.barrier();
  log.LogAllVerbose1() << "Identifying unique boundary-ids";

  // Develop local bndry-id set
  std::set<uint64_t> local_bndry_ids_set;
  for (const auto& cell : local_cells_)
    for (const auto& face : cell->faces)
      if (not face.has_neighbor)
        local_bndry_ids_set.insert(face.neighbor_id);

  // Vectorify it
  const std::vector<uint64_t> local_bndry_ids(local_bndry_ids_set.begin(),
                                              local_bndry_ids_set.end());
  std::vector<uint64_t> global_bndry_ids;
  mpi_comm.all_gather(local_bndry_ids, global_bndry_ids);

  std::set<uint64_t> global_bndry_ids_set(global_bndry_ids.begin(), global_bndry_ids.end());

  std::vector<uint64_t> unique_bdnry_ids(global_bndry_ids_set.begin(), global_bndry_ids_set.end());
  return unique_bdnry_ids;
}

void
Mesh::ComputeGeometricInfo()
{
  // Each rank checks the cells it owns or ghosts, without communication. A rank that finds a bad
  // cell throws, and an uncaught error stops every rank.
  const auto compute_cell_geometry = [this](Cell& cell)
  {
    cell.ComputeGeometricInfo(this);
    OpenSnLogicalErrorIf(
      not std::isfinite(cell.volume) or cell.volume <= 0.0,
      "Cell " + std::to_string(cell.global_id) +
        " has a nonfinite or nonpositive volume. Check mesh geometry and scale.");
  };
  for (auto& cell : local_cells_)
    compute_cell_geometry(*cell);
  for (const auto& ghost_id : GetGhostGlobalIDs())
    compute_cell_geometry(GetGlobalCell(ghost_id));
}

void
Mesh::ClearCellReferences()
{
  local_cells_.clear();
  ghost_cells_.clear();
  global_cell_id_to_local_id_map_.clear();
  global_cell_id_to_nonlocal_id_map_.clear();
  global_vertex_id_map_.clear();
}

uint64_t
Mesh::MakeBoundaryID(const std::string& boundary_name) const
{
  if (boundary_id_map_.empty())
    return 0;

  for (const auto& [id, name] : boundary_id_map_)
    if (boundary_name == name)
      return id;

  uint64_t max_id = 0;
  for (const auto& [id, name] : boundary_id_map_)
    max_id = std::max(id, max_id);

  return max_id + 1;
}

void
Mesh::SetBoundaryName(std::uint64_t id, const std::string& name)
{
  boundary_id_map_[id] = name;
  boundary_name_map_[name] = id;
}

void
Mesh::SetOrthogonalBoundaries()
{
  log.Log() << "Setting orthogonal boundaries";

  // Add boundaries
  std::vector<std::string> boundary_names;
  switch (GetDimension())
  {
    case 1:
      boundary_names = {"zmin", "zmax"};
      break;

    case 2:
      boundary_names = {"xmin", "xmax", "ymin", "ymax"};
      break;

    case 3:
      boundary_names = {"xmin", "xmax", "ymin", "ymax", "zmin", "zmax"};
      break;

    default:
      throw std::runtime_error("Unsupported spatial dimension");
  }

  for (auto& name : boundary_names)
  {
    uint64_t bndry_id = MakeBoundaryID(name);
    SetBoundaryName(bndry_id, name);
  }

  // The global bounding box of the vertices. A rank without cells adds nothing.
  constexpr double inf = std::numeric_limits<double>::infinity();
  std::array<double, 3> local_low = {inf, inf, inf};
  std::array<double, 3> local_high = {-inf, -inf, -inf};
  for (const auto& cell : local_cells_)
    for (const uint64_t vid : cell->vertex_ids)
    {
      const auto& v = GlobalVertex(vid);
      for (std::size_t a = 0; a < 3; ++a)
      {
        local_low[a] = std::min(local_low[a], v[a]);
        local_high[a] = std::max(local_high[a], v[a]);
      }
    }
  std::array<double, 3> low{};
  std::array<double, 3> high{};
  mpi_comm.all_reduce(local_low.data(), 3, low.data(), mpi::op::min<double>());
  mpi_comm.all_reduce(local_high.data(), 3, high.data(), mpi::op::max<double>());
  double diagonal = 0.0;
  for (std::size_t a = 0; a < 3; ++a)
    if (high[a] > low[a])
      diagonal += (high[a] - low[a]) * (high[a] - low[a]);
  const double tolerance = 1.0e-8 * std::sqrt(diagonal);

  // Each boundary face is named by its normal, and must lie on the face of the bounding box that
  // the name stands for. A face without a neighbor inside the box, which a non-conforming mesh
  // or a domain that is not a box has, would otherwise become that boundary inside the domain.
  static const std::array<std::string, 6> names = {"xmin", "xmax", "ymin", "ymax", "zmin", "zmax"};
  std::size_t local_off_axis = 0;
  std::size_t local_inside = 0;
  Vector3 first_bad_face;
  const auto name_boundary_faces = [&](Cell& cell, const bool local)
  {
    for (auto& face : cell.faces)
    {
      if (face.has_neighbor)
        continue;
      const Vector3& n = face.normal;
      constexpr std::size_t none = names.size();
      std::size_t side = none;
      for (std::size_t a = 0; a < 3 and side == none; ++a)
        if (n[a] < -0.99999)
          side = 2 * a;
        else if (n[a] > 0.99999)
          side = 2 * a + 1;
      bool on_box = false;
      if (side != none)
      {
        const std::size_t a = side / 2;
        const double plane = side % 2 == 0 ? low[a] : high[a];
        on_box = std::fabs(face.centroid[a] - plane) <= tolerance;
      }
      if (side != none and on_box)
      {
        face.neighbor_id = GetBoundaryNameMap().at(names[side]);
        continue;
      }
      if (not local)
        continue;
      if (local_off_axis + local_inside == 0)
        first_bad_face = face.centroid;
      if (side == none)
        ++local_off_axis;
      else
        ++local_inside;
    }
  };
  for (auto& cell : local_cells_)
    name_boundary_faces(*cell, true);
  // Ghost copies take the boundary IDs that their owners give them. Only owners count bad faces.
  for (auto& cell : ghost_cells_)
    name_boundary_faces(*cell, false);
  std::size_t off_axis = 0;
  std::size_t inside = 0;
  mpi_comm.all_reduce(local_off_axis, off_axis, mpi::op::sum<std::size_t>());
  mpi_comm.all_reduce(local_inside, inside, mpi::op::sum<std::size_t>());
  if (off_axis + inside > 0)
  {
    if (local_off_axis + local_inside > 0)
      log.LogAllWarning() << "SetOrthogonalBoundaries: rank " << mpi_comm.rank() << " has "
                          << local_off_axis + local_inside
                          << " boundary faces that are not on the bounding box. The first is at "
                          << first_bad_face.PrintStr() << ".";
    throw std::runtime_error(
      "SetOrthogonalBoundaries requires every boundary face to lie on the face of the mesh's "
      "bounding box that its normal points to, but " +
      std::to_string(off_axis) + " boundary faces have a normal along no axis and " +
      std::to_string(inside) +
      " lie inside the bounding box. The mesh is not a box, or it is not conforming, for example "
      "with cells whose vertices lie inside an edge or face of a neighbor. Each rank with such "
      "faces "
      "logs the first one.");
  }

  mpi_comm.barrier();
  log.Log() << "Done setting orthogonal boundaries";
}

void
Mesh::AddGlobalCell(std::shared_ptr<Cell> new_cell)
{
  if (new_cell->partition_id == opensn::mpi_comm.rank())
  {
    new_cell->local_id = local_cells_.size();
    local_cells_.push_back(std::move(new_cell));
    global_cell_id_to_local_id_map_[local_cells_.back()->global_id] = local_cells_.size() - 1;
  }
  else
  {
    ghost_cells_.push_back(std::move(new_cell));
    global_cell_id_to_nonlocal_id_map_[ghost_cells_.back()->global_id] = ghost_cells_.size() - 1;
  }
}

Cell&
Mesh::GetGlobalCell(uint64_t cell_global_index)
{
  auto local_it = global_cell_id_to_local_id_map_.find(cell_global_index);
  if (local_it != global_cell_id_to_local_id_map_.end())
    return *local_cells_[local_it->second];

  auto ghost_it = global_cell_id_to_nonlocal_id_map_.find(cell_global_index);
  if (ghost_it != global_cell_id_to_nonlocal_id_map_.end())
    return *ghost_cells_[ghost_it->second];

  throw std::out_of_range("Cell with global ID " + std::to_string(cell_global_index) +
                          " not found.");
}

const Cell&
Mesh::GetGlobalCell(uint64_t cell_global_index) const
{
  auto local_it = global_cell_id_to_local_id_map_.find(cell_global_index);
  if (local_it != global_cell_id_to_local_id_map_.end())
    return *local_cells_[local_it->second];

  auto ghost_it = global_cell_id_to_nonlocal_id_map_.find(cell_global_index);
  if (ghost_it != global_cell_id_to_nonlocal_id_map_.end())
    return *ghost_cells_[ghost_it->second];

  throw std::out_of_range("Cell with global ID " + std::to_string(cell_global_index) +
                          " not found.");
}

std::vector<uint64_t>
Mesh::GetGhostGlobalIDs() const
{
  std::vector<uint64_t> ids;
  ids.reserve(GhostCellCount());

  for (const auto& cell : ghost_cells_)
    ids.push_back(cell->global_id);

  return ids;
}

uint64_t
Mesh::GetGhostLocalID(uint64_t cell_global_index) const
{
  auto foreign_location = global_cell_id_to_nonlocal_id_map_.find(cell_global_index);

  if (foreign_location != global_cell_id_to_nonlocal_id_map_.end())
    return foreign_location->second;

  throw std::out_of_range("Cell with global ID " + std::to_string(cell_global_index) +
                          " not found.");
}

std::size_t
Mesh::GetLocalCellCount() const
{
  return local_cells_.size();
}

Cell&
Mesh::GetLocalCell(uint64_t id)
{
  assert(not local_cells_.empty());
  assert(id < local_cells_.size());
  return *local_cells_[id];
}

const Cell&
Mesh::GetLocalCell(uint64_t id) const
{
  assert(not local_cells_.empty());
  assert(id < local_cells_.size());
  return *local_cells_[id];
}

std::vector<std::shared_ptr<Cell>>&
Mesh::GetLocalCells()
{
  return local_cells_;
}

const std::vector<std::shared_ptr<Cell>>&
Mesh::GetLocalCells() const
{
  return local_cells_;
}

std::shared_ptr<GridFaceHistogram>
Mesh::MakeGridFaceHistogram(double master_tolerance, double slave_tolerance) const
{
  std::vector<std::pair<size_t, size_t>> face_categories_list;
  // Fill histogram
  std::vector<size_t> face_size_histogram;
  for (const auto& cell : local_cells_)
    for (const auto& face : cell->faces)
      face_size_histogram.push_back(face.vertex_ids.size());

  std::stable_sort(face_size_histogram.begin(), face_size_histogram.end());

  // Determine total face dofs
  size_t total_face_dofs_count = 0;
  for (auto face_size : face_size_histogram)
    total_face_dofs_count += face_size;

  // Compute average and ratio
  size_t smallest_face = face_size_histogram.front();
  size_t largest_face = face_size_histogram.back();
  size_t total_num_faces = face_size_histogram.size();
  double average_dofs_per_face =
    static_cast<double>(total_face_dofs_count) / static_cast<double>(total_num_faces);

  std::stringstream outstr;
  outstr << "\nSmallest face = " << smallest_face;
  outstr << "\nLargest face = " << largest_face;
  outstr << "\nTotal face dofs = " << total_face_dofs_count;
  outstr << "\nTotal faces = " << face_size_histogram.size();
  outstr << "\nAverage dofs/face = " << average_dofs_per_face;
  outstr << "\nMax to avg ratio = " << static_cast<double>(largest_face) / average_dofs_per_face;
  log.LogAllVerbose2() << outstr.str();

  // Determine number of bins
  size_t last_bin_num_faces = total_num_faces;
  if ((static_cast<double>(largest_face) / average_dofs_per_face) > master_tolerance)
  {
    log.LogAllVerbose2() << "The ratio of max face dofs to average face dofs "
                         << "is larger than " << master_tolerance
                         << ", therefore a binned histogram "
                         << "will be constructed";

    // Build categories
    size_t running_total_face_dofs = 0;
    size_t running_face_count = 0;
    size_t running_face_size = face_size_histogram[0];

    auto running_average = static_cast<double>(face_size_histogram[0]);

    for (size_t f = 0; f < total_num_faces; ++f)
    {
      if ((static_cast<double>(face_size_histogram[f]) / running_average) > slave_tolerance)
      {
        face_categories_list.emplace_back(running_face_size, running_face_count);
        running_total_face_dofs = 0;
        running_face_count = 0;
      }

      running_face_size = face_size_histogram[f];
      running_total_face_dofs += face_size_histogram[f];
      running_face_count++;
      running_average =
        static_cast<double>(running_total_face_dofs) / static_cast<double>(running_face_count);
      last_bin_num_faces = running_face_count;
    }
  }
  face_categories_list.emplace_back(largest_face, last_bin_num_faces);

  // Verbose print bins
  outstr.str(std::string());
  outstr << "A total of " << face_categories_list.size() << " bins were created:\n";

  int64_t bin_counter = -1;
  for (auto bins : face_categories_list)
  {
    outstr << "Bin " << ++bin_counter << ": " << bins.second << " faces with max face dofs "
           << bins.first << "\n";
  }

  log.LogAllVerbose2() << outstr.str();

  return std::make_shared<GridFaceHistogram>(face_categories_list);
}

void
Mesh::FindAssociatedVertices(const CellFace& cur_face, std::vector<short>& dof_mapping) const
{
  const int adj_face_idx = cur_face.GetNeighborAdjacentFaceIndex(this);
  // Check face validity
  OpenSnLogicalErrorIf(not cur_face.has_neighbor,
                       "Face vertex association: the face has no neighbor cell.");

  const auto& adj_cell = GetGlobalCell(cur_face.neighbor_id);

  dof_mapping.reserve(cur_face.vertex_ids.size());

  const auto& adj_face = adj_cell.faces[adj_face_idx];

  for (auto cfvid : cur_face.vertex_ids)
  {
    bool found = false;
    short afv = 0;
    for (auto afvid : adj_face.vertex_ids)
    {
      if (cfvid == afvid)
      {
        dof_mapping.push_back(afv);
        found = true;
        break;
      }
      afv++;
    }

    if (not found)
      throw std::runtime_error(
        "Face vertex association: no matching node was found. Neighbor ID: " +
        std::to_string(cur_face.neighbor_id) + " Centroid: " + cur_face.centroid.PrintStr());
  }
}

void
Mesh::FindAssociatedCellVertices(const CellFace& cur_face, std::vector<short>& dof_mapping) const
{
  // Check face validity
  OpenSnLogicalErrorIf(not cur_face.has_neighbor,
                       "Face vertex association: the face has no neighbor cell.");

  const auto& adj_cell = GetGlobalCell(cur_face.neighbor_id);

  dof_mapping.reserve(cur_face.vertex_ids.size());

  for (auto cfvid : cur_face.vertex_ids)
  {
    bool found = false;
    short acv = 0;
    for (auto acvid : adj_cell.vertex_ids)
    {
      if (cfvid == acvid)
      {
        dof_mapping.push_back(acv);
        found = true;
        break;
      }
      ++acv;
    }

    if (not found)
      throw std::runtime_error(
        "Face vertex association: no matching node was found. Neighbor ID: " +
        std::to_string(cur_face.neighbor_id) + ", Centroid: " + cur_face.centroid.PrintStr());
  }
}

size_t
Mesh::MapCellGlobalID2LocalID(const uint64_t global_id) const
{
  return global_cell_id_to_local_id_map_.at(global_id);
}

size_t
Mesh::CountCellsInLogicalVolume(const LogicalVolume& log_vol) const
{
  size_t count = 0;
  for (const auto& cell : local_cells_)
    if (log_vol.Inside(cell->centroid))
      ++count;
  mpi_comm.all_reduce(count, mpi::op::sum<size_t>());
  return count;
}

namespace
{

/**
 * Checks whether the projection of a point on the plane of a polygon is in the polygon. The polygon
 * is simple, convex or not. The projection is in it when it is within the tolerance of an edge, or
 * when a half-line from it crosses the edges an odd number of times. Neither test uses the average
 * of the vertices, which can be outside a concave polygon.
 */
bool
ProjectionInPolygon(const Mesh& grid,
                    const std::vector<uint64_t>& vertex_ids,
                    const Vector3& normal,
                    const Vector3& point,
                    const double tol)
{
  // Two unit vectors that span the plane of the polygon, built from the coordinate axis that is
  // the furthest from the normal
  const double nx = std::abs(normal.x);
  const double ny = std::abs(normal.y);
  const double nz = std::abs(normal.z);
  Vector3 axis(0.0, 0.0, 1.0);
  if (nx <= ny and nx <= nz)
    axis = Vector3(1.0, 0.0, 0.0);
  else if (ny <= nz)
    axis = Vector3(0.0, 1.0, 0.0);
  const Vector3 tangent_1 = normal.Cross(axis).Normalized();
  const Vector3 tangent_2 = normal.Cross(tangent_1).Normalized();

  // In-plane coordinates (x, y) of the vertices, with the point at the origin. The edges go from
  // vertex a to vertex b, starting with the edge that closes the polygon.
  const Vector3 to_last = grid.GlobalVertex(vertex_ids.back()) - point;
  // Reuse the closing vertex. Two evaluations of the same dot product can round to
  // opposite sides of the ray when the compiler contracts different products.
  const double last_x = to_last.Dot(tangent_1);
  const double last_y = to_last.Dot(tangent_2);
  double ax = last_x;
  double ay = last_y;
  bool odd_crossings = false;
  for (std::size_t i = 0; i < vertex_ids.size(); ++i)
  {
    double bx = last_x;
    double by = last_y;
    if (i + 1 < vertex_ids.size())
    {
      const Vector3 to_vertex = grid.GlobalVertex(vertex_ids[i]) - point;
      bx = to_vertex.Dot(tangent_1);
      by = to_vertex.Dot(tangent_2);
    }
    const double ex = bx - ax;
    const double ey = by - ay;

    // Distance from the point to the edge
    const double edge_length_2 = ex * ex + ey * ey;
    const double s =
      (edge_length_2 > 0.0) ? std::clamp(-(ax * ex + ay * ey) / edge_length_2, 0.0, 1.0) : 0.0;
    const double cx = ax + s * ex;
    const double cy = ay + s * ey;
    if (cx * cx + cy * cy <= tol * tol)
      return true;

    // Crossing of the half-line y = 0, x > 0. An edge end on the line y = 0 counts as below it,
    // so the two edges that share a vertex on the half-line count it consistently: twice when
    // the boundary only touches the half-line there, once when it crosses it.
    if ((ay > 0.0) != (by > 0.0) and ax - ay * ex / ey > 0.0)
      odd_crossings = not odd_crossings;

    ax = bx;
    ay = by;
  }
  return odd_crossings;
}

/**
 * Tolerance for the signed distance of a point from a plane through cell vertices. The round-off of
 * that distance grows with the magnitude of the coordinates, so a point on a face shared by two
 * cells could otherwise fall outside both of them.
 */
double
PlaneTolerance(const Vector3& point, const Vector3& on_plane)
{
  const double scale = std::max({1.0,
                                 std::abs(point.x),
                                 std::abs(point.y),
                                 std::abs(point.z),
                                 std::abs(on_plane.x),
                                 std::abs(on_plane.y),
                                 std::abs(on_plane.z)});
  return std::max(1.0e-12, 64.0 * std::numeric_limits<double>::epsilon() * scale);
}

/**
 * Checks whether a polygon is convex. The polygon is simple, so it is convex if its outward normals
 * never turn clockwise from one face to the next. This needs no vertex coordinates, which are slow
 * to look up. If the faces are not stored counterclockwise, the polygon is reported as not convex.
 */
bool
IsConvexPolygon(const Cell& cell)
{
  for (std::size_t f = 0; f < cell.faces.size(); ++f)
  {
    const auto& face = cell.faces[f];
    const auto& next = cell.faces[f + 1 < cell.faces.size() ? f + 1 : 0];
    if (face.vertex_ids[1] != next.vertex_ids[0] or
        face.normal.x * next.normal.y - face.normal.y * next.normal.x < 0.0)
      return false;
  }
  return true;
}

/// Checks whether the centroid of a polyhedron inverts or flattens one of its side tetrahedra.
bool
HasInvertedSide(const Mesh& grid, const Cell& cell)
{
  for (const auto& face : cell.faces)
    for (size_t side = 0; side < face.vertex_ids.size(); ++side)
    {
      const auto& v0 = grid.GlobalVertex(face.vertex_ids[side]);
      const auto& v1 = grid.GlobalVertex(face.vertex_ids[(side + 1) % face.vertex_ids.size()]);
      const auto outward = (v1 - v0).Cross(face.centroid - v0);
      const auto from_center = v0 - cell.centroid;
      if (from_center.Dot(outward) <= 1.0e-12 * from_center.Norm() * outward.Norm())
        return true;
    }
  return false;
}

/**
 * Checks whether a point is on or inside the surface of a polyhedron of any shape. The surface is
 * the set of triangles between the edges of each face and the face centroid. It subtends a solid
 * angle of 4 pi at a point inside it and zero at a point outside it. The centroid of a concave face
 * can fold the triangles over each other outside the face. The solid angles of the folded parts
 * cancel.
 */
bool
PointInsideSurface(const Mesh& grid, const Cell& cell, const Vector3& point)
{
  double solid_angle = 0.0;
  for (const auto& face : cell.faces)
  {
    const double tolerance = PlaneTolerance(point, face.centroid);
    const auto c = face.centroid - point;
    bool on_triangle = false;
    bool folded = false;
    for (size_t side = 0; side < face.vertex_ids.size(); ++side)
    {
      const auto& v0 = grid.GlobalVertex(face.vertex_ids[side]);
      const auto& v1 = grid.GlobalVertex(face.vertex_ids[(side + 1) % face.vertex_ids.size()]);
      const auto a = v0 - point;
      const auto b = v1 - point;
      const auto normal = (b - a).Cross(c - a);
      folded = folded or normal.Dot(face.normal) < 0.0;
      if ((ClosestPointOnTriangle(point, v0, v1, face.centroid) - point).Norm() <= tolerance)
        on_triangle = true;
      // The sign of the solid angle is lost to round-off when the point is on the plane of the
      // triangle. If the point is not on the face, the triangles on that plane add up to zero.
      if (std::abs(a.Dot(normal)) <= tolerance * normal.Norm())
        continue;
      const double la = a.Norm();
      const double lb = b.Norm();
      const double lc = c.Norm();
      solid_angle += 2.0 * std::atan2(a.Dot(b.Cross(c)),
                                      la * lb * lc + a.Dot(b) * lc + b.Dot(c) * la + c.Dot(a) * lb);
    }
    if (on_triangle and
        (not folded or ProjectionInPolygon(grid, face.vertex_ids, face.normal, point, tolerance)))
      return true;
  }
  return std::abs(solid_angle) > 2.0 * std::numbers::pi;
}

} // namespace

bool
Mesh::CheckPointInsideCell(const Cell& cell, const Vector3& point) const
{
  const auto& grid_ref = *this;

  // Check each cell edge. A point inside the cell will return a negative value. A point on either
  // edge will return a zero value, and a point outside the cell will return a positive value.
  if (cell.GetType() == CellType::SLAB)
  {
    const auto& v0 = grid_ref.GlobalVertex(cell.vertex_ids[0]);
    const auto& v1 = grid_ref.GlobalVertex(cell.vertex_ids[1]);
    return (v0.z - point.z) * (v1.z - point.z) <= 0.0;
  }

  // Check each face of the polygon. A point inside the face will give a negative value, a point
  // on the face will give a zero value, and a point outside the face will give a positive value.
  // If the point is inside all faces, it is inside the polygon. If it is outside a face, it is
  // outside a convex polygon. A point inside a polygon that is not convex can be outside some of
  // the faces, so the polygon itself is then checked.
  if (cell.GetType() == CellType::POLYGON)
  {
    double tolerance = 0.0;
    bool inside_all_faces = true;
    for (const auto& face : cell.faces)
    {
      const double face_tolerance = PlaneTolerance(point, face.centroid);
      tolerance = std::max(tolerance, face_tolerance);
      if (inside_all_faces and (point - face.centroid).Dot(face.normal) > face_tolerance)
      {
        if (IsConvexPolygon(cell))
          return false;
        inside_all_faces = false;
      }
    }
    return inside_all_faces or
           ProjectionInPolygon(grid_ref, cell.vertex_ids, Vector3(0.0, 0.0, 1.0), point, tolerance);
  }

  // Check each tetrahedron within the polyhedron. A point that is in none of the tetrahedra is
  // outside the polyhedron. A point in one of them is inside, unless the cell centroid is on the
  // wrong side of a face. The tetrahedra then also cover points outside the polyhedron, so the
  // surface of the polyhedron is checked.
  if (cell.GetType() == CellType::POLYHEDRON)
  {
    // Helper for returning whether the given point is considered "inside" a plane,
    // where inside will mean on the interior of a tetrahedron (determined by the ordering
    // of the vertices)
    const auto InsidePlane = [&point](const std::array<Vector3, 3>& v)
    {
      const auto v01 = v[1] - v[0];
      const auto v02 = v[2] - v[0];
      const auto n = v01.Cross(v02).Normalized();
      const auto c = (v[0] + v[1] + v[2]) / 3.0;
      const auto pc = point - c;

      // Point is at c
      if (pc.Norm() < 1.e-12)
        return true;

      // Positive is inside, zero is within the plane, negative is outside
      return pc.Dot(n) >= -PlaneTolerance(point, c);
    };

    for (const auto& face : cell.faces)
    {
      const size_t num_sides = face.vertex_ids.size();
      for (size_t side = 0; side < num_sides; ++side)
      {
        // Vertices to each of the four tetrahedral faces on this side
        const auto tet_face_vertices = GetTetrahedralFaceVertices(cell, face, side);

        // Considered within the tet if within all four tri face planes
        bool within_tet = true;
        for (const auto& face_vertices : tet_face_vertices)
          if (not InsidePlane(face_vertices))
          {
            within_tet = false;
            break;
          }

        if (within_tet)
          return not HasInvertedSide(grid_ref, cell) or PointInsideSurface(grid_ref, cell, point);
      }
    }
    return false;
  }
  throw std::logic_error("The point-in-cell check does not support this cell type.");
}

bool
Mesh::CheckPointInsideCellFace(const Cell& cell,
                               const std::size_t face_i,
                               const Vector3& point) const
{
  // Tolerance for testing; we should really use a relative tolerance
  // here based on some characteristic size of the face
  const double tol = 1.e-6;

  const auto& face = cell.faces[face_i];

  // 1D, face is a point; simple equality check (could we just check z here?)
  if (face.vertex_ids.size() == 1)
    return GlobalVertex(face.vertex_ids[0]).AbsoluteEquals(point, tol);

  // In 2D measure the distance to the segment. The excess of the two distances
  // to its ends over its length is quadratic in the distance from the edge.
  if (face.vertex_ids.size() == 2)
  {
    const auto& a = GlobalVertex(face.vertex_ids[0]);
    const auto edge = GlobalVertex(face.vertex_ids[1]) - a;
    const auto offset = point - a;
    const double length_2 = edge.NormSquare();
    const double s = length_2 > 0.0 ? std::clamp(offset.Dot(edge) / length_2, 0.0, 1.0) : 0.0;
    return (offset - s * edge).NormSquare() <= tol * tol;
  }

  // 3D, point is not within the plane of the face
  if (std::abs((point - face.centroid).Dot(face.normal)) > tol)
    return false;

  return ProjectionInPolygon(*this, face.vertex_ids, face.normal, point, tol);
}

NDArray<uint64_t, 3>
Mesh::MakeIJKToGlobalIDMapping() const
{
  if (GetType() != ORTHOGONAL)
    throw std::logic_error("An IJK-to-global-ID mapping is only available for orthogonal meshes.");

  const auto ijk_info = this->GetIJKInfo();
  const auto Nx = static_cast<int64_t>(ijk_info[0]);
  const auto Ny = static_cast<int64_t>(ijk_info[1]);
  const auto Nz = static_cast<int64_t>(ijk_info[2]);

  NDArray<uint64_t, 3> m_ijk_to_i({Nx, Ny, Nz});
  for (int i = 0; i < Nx; ++i)
    for (int j = 0; j < Ny; ++j)
      for (int k = 0; k < Nz; ++k)
        m_ijk_to_i(i, j, k) = static_cast<uint64_t>(m_ijk_to_i.MapNDtoLin(i, j, k));

  return m_ijk_to_i;
}

std::vector<Vector3>
Mesh::MakeCellOrthoSizes() const
{
  std::vector<Vector3> cell_ortho_sizes(local_cells_.size());
  for (const auto& cell : local_cells_)
  {
    Vector3 vmin = GlobalVertex(cell->vertex_ids.front());
    Vector3 vmax = vmin;

    for (const auto vid : cell->vertex_ids)
    {
      const auto& vertex = GlobalVertex(vid);
      vmin.x = std::min(vertex.x, vmin.x);
      vmin.y = std::min(vertex.y, vmin.y);
      vmin.z = std::min(vertex.z, vmin.z);

      vmax.x = std::max(vertex.x, vmax.x);
      vmax.y = std::max(vertex.y, vmax.y);
      vmax.z = std::max(vertex.z, vmax.z);
    }

    cell_ortho_sizes[cell->local_id] = vmax - vmin;
  } // for cell

  return cell_ortho_sizes;
}

std::pair<Vector3, Vector3>
Mesh::GetLocalBoundingBox() const
{
  Vector3 xyz_min;
  Vector3 xyz_max;

  auto Vec3Min = [](const Vector3& xyz_A, const Vector3& xyz_B)
  {
    return Vector3(
      std::min(xyz_A.x, xyz_B.x), std::min(xyz_A.y, xyz_B.y), std::min(xyz_A.z, xyz_B.z));
  };
  auto Vec3Max = [](const Vector3& xyz_A, const Vector3& xyz_B)
  {
    return Vector3(
      std::max(xyz_A.x, xyz_B.x), std::max(xyz_A.y, xyz_B.y), std::max(xyz_A.z, xyz_B.z));
  };

  bool initialized = false;
  for (const auto& cell : local_cells_)
  {
    for (const uint64_t vid : cell->vertex_ids)
    {
      const auto& vertex = GlobalVertex(vid);
      if (not initialized)
      {
        xyz_min = vertex;
        xyz_max = vertex;
        initialized = true;
      }
      xyz_min = Vec3Min(xyz_min, vertex);
      xyz_max = Vec3Max(xyz_max, vertex);
    }
  }
  return {xyz_min, xyz_max};
}

void
Mesh::SetUniformBlockID(const unsigned int blk_id)
{
  for (auto& cell : local_cells_)
    cell->block_id = blk_id;

  const auto& ghost_ids = GetGhostGlobalIDs();
  for (uint64_t ghost_id : ghost_ids)
    GetGlobalCell(ghost_id).block_id = blk_id;

  mpi_comm.barrier();
  log.Log() << "Done setting block id " << blk_id << " to all cells";
}

void
Mesh::SetBlockIDFromLogicalVolume(const LogicalVolume& log_vol, unsigned int blk_id, bool sense)
{
  int num_cells_modified = 0;
  for (auto& cell : local_cells_)
  {
    if (log_vol.Inside(cell->centroid) == sense)
    {
      cell->block_id = blk_id;
      ++num_cells_modified;
    }
  }

  const auto& ghost_ids = GetGhostGlobalIDs();
  for (uint64_t ghost_id : ghost_ids)
  {
    auto& cell = GetGlobalCell(ghost_id);
    if (log_vol.Inside(cell.centroid) == sense)
      cell.block_id = blk_id;
  }

  int global_num_cells_modified = 0;
  mpi_comm.all_reduce(num_cells_modified, global_num_cells_modified, mpi::op::sum<int>());

  log.Log0Verbose1() << "Done setting block ID from logical volume. "
                     << "Number of cells modified = " << global_num_cells_modified << ".";
}

void
Mesh::SetUniformBoundaryID(const std::string& boundary_name)
{
  auto bndry_id = MakeBoundaryID(boundary_name);
  // Ghost copies take the boundary IDs that their owners give them.
  for (const auto* cells : {&local_cells_, &ghost_cells_})
    for (const auto& cell : *cells)
      for (auto& face : cell->faces)
        if (not face.has_neighbor)
          face.neighbor_id = bndry_id;
  SetBoundaryName(bndry_id, boundary_name);
}

void
Mesh::SetBoundaryIDFromLogicalVolume(const LogicalVolume& log_vol,
                                     const std::string& boundary_name,
                                     const bool sense)
{
  // Check if name already has id
  uint64_t bndry_id = MakeBoundaryID(boundary_name);

  // Loop over cells
  int num_faces_modified = 0;
  for (auto& cell : local_cells_)
  {
    for (auto& face : cell->faces)
    {
      if (face.has_neighbor)
        continue;
      if (log_vol.Inside(face.centroid) == sense)
      {
        face.neighbor_id = bndry_id;
        ++num_faces_modified;
      }
    }
  }
  // Ghost copies take the boundary IDs that their owners give them.
  for (auto& cell : ghost_cells_)
    for (auto& face : cell->faces)
      if (not face.has_neighbor and log_vol.Inside(face.centroid) == sense)
        face.neighbor_id = bndry_id;

  int global_num_faces_modified = 0;
  mpi_comm.all_reduce(num_faces_modified, global_num_faces_modified, mpi::op::sum<int>());

  if (global_num_faces_modified > 0 and boundary_id_map_.count(bndry_id) == 0)
  {
    SetBoundaryName(bndry_id, boundary_name);
  }
}

Vector3
Mesh::ComputeCentroidFromListOfNodes(const std::vector<uint64_t>& list) const
{
  if (list.empty())
    throw std::logic_error("A centroid requires at least one node.");

  Vector3 centroid;
  for (auto node_id : list)
    centroid = centroid + GlobalVertex(node_id);

  return centroid / static_cast<double>(list.size());
}

std::array<std::array<Vector3, 3>, 4>
Mesh::GetTetrahedralFaceVertices(const Cell& cell, const CellFace& face, const size_t side) const
{
  assert(cell.GetType() == CellType::POLYHEDRON);
  const auto num_sides = face.vertex_ids.size();
  assert(side < num_sides);
  const size_t sp1 = (side < (num_sides - 1)) ? side + 1 : 0;
  const auto& v0 = GlobalVertex(face.vertex_ids[side]);
  const auto& v1 = face.centroid;
  const auto& v2 = GlobalVertex(face.vertex_ids[sp1]);
  const auto& v3 = cell.centroid;
  return {{{{v0, v1, v2}}, {{v0, v2, v3}}, {{v1, v3, v2}}, {{v0, v3, v1}}}};
}

int
Mesh::GetCellDimension(const Cell& cell)
{
  switch (cell.GetType())
  {
    case CellType::POINT:
    case CellType::GHOST:
      return 0;
    case CellType::SLAB:
      return 1;
    case CellType::POLYGON:
      return 2;
    case CellType::POLYHEDRON:
      return 3;
    default:
      throw std::logic_error("The cell type has no dimension.");
  }
}

size_t
Mesh::MapCellFace(const Cell& cur_cell, const Cell& adj_cell, const unsigned int f)
{
  const auto& ccface = cur_cell.faces[f]; // current cell face
  std::set<uint64_t> ccface_vids;
  for (auto vid : ccface.vertex_ids)
    ccface_vids.insert(vid);

  for (size_t af = 0; af < adj_cell.faces.size(); ++af)
  {
    const auto& acface = adj_cell.faces[af]; // adjacent cell face

    std::set<uint64_t> acface_vids;
    for (auto vid : acface.vertex_ids)
      acface_vids.insert(vid);

    if (acface_vids == ccface_vids)
      return af;
  } // for adj faces

  throw std::logic_error("The face could not be mapped to a face of the neighbor cell.");
}

std::map<unsigned int, double>
Mesh::ComputeVolumePerBlockID() const
{
  // Create a map to hold local volume with local block as key
  std::map<unsigned int, double> block_volumes;
  for (const auto& cell : this->local_cells_)
    block_volumes[cell->block_id] += cell->volume;

  // Collect all local block IDs
  std::set<unsigned int> unique_block_ids;
  for (const auto& [matid, vol] : block_volumes)
    unique_block_ids.insert(matid);

  // convert set to vector
  const std::vector<unsigned int> local_block_ids(unique_block_ids.begin(), unique_block_ids.end());
  const auto local_size = static_cast<int>(local_block_ids.size());

  // Initialize vector to hold sizes from all processes
  std::vector<int> all_sizes(mpi_comm.size());
  // Gather all local block ID sizes from all processes
  mpi_comm.all_gather(local_size, all_sizes);

  // Compute the displacement and total size
  std::vector<int> displs(mpi_comm.size(), 0);
  int total_size = 0;
  for (int i = 0; i < mpi_comm.size(); ++i)
  {
    displs[i] = total_size;
    total_size += all_sizes[i];
  }

  // Initialize vector to hold all block IDs from all processes
  std::vector<unsigned int> global_block_ids(total_size);
  // Gather all block IDs at root
  mpi_comm.all_gather(local_block_ids, global_block_ids, all_sizes, displs);

  // Create a union of all unique block IDs
  std::set<unsigned int> global_unique_block_ids(global_block_ids.begin(), global_block_ids.end());

  // Assign unique block IDs for global reduction
  global_block_ids.assign(global_unique_block_ids.begin(), global_unique_block_ids.end());
  std::vector<double> local_volumes(global_block_ids.size(), 0.0);
  std::vector<double> global_volumes(global_block_ids.size(), 0.0);

  // Fill local volumes vector based on the local block volumes
  // and perform the reduction one block at a time
  std::map<unsigned int, double> global_block_volumes;
  for (size_t i = 0; i < global_block_ids.size(); ++i)
  {
    if (block_volumes.find(global_block_ids[i]) != block_volumes.end())
      local_volumes[i] = block_volumes[global_block_ids[i]];

    mpi_comm.all_reduce(local_volumes[i], global_volumes[i], mpi::op::sum<double>());
    global_block_volumes[global_block_ids[i]] = global_volumes[i];
  }

  return global_block_volumes;
}

} // namespace opensn
