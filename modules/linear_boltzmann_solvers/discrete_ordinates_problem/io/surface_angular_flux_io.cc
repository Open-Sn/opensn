// SPDX-FileCopyrightText: 2024 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/io/discrete_ordinates_problem_io.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/discrete_ordinates_problem.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep/boundary/sweep_boundary.h"
#include "framework/logging/log.h"
#include "framework/runtime.h"
#include "framework/mesh/mesh/mesh.h"
#include "framework/mesh/logical_volume/logical_volume.h"
#include "framework/utils/collective_error.h"
#include "framework/utils/hdf_utils.h"
#include "framework/math/spatial_weight_function.h"
#include "framework/math/quadratures/angular/angular_quadrature.h"
#include <algorithm>
#include <array>
#include <cstdint>
#include <cmath>
#include <iterator>
#include <limits>
#include <memory>
#include <optional>
#include <random>
#include <set>
#include <string>
#include <tuple>
#include <utility>
#include <vector>

namespace opensn
{

DiscreteOrdinatesProblemIO::FaceCentroidKey
DiscreteOrdinatesProblemIO::MakeFaceCentroidKey(std::vector<Vector3> nodes,
                                                const std::array<double, 3>& centroid_origin,
                                                const double centroid_spacing,
                                                const std::string& context)
{
  OpenSnLogicalErrorIf(nodes.empty(),
                       "Cannot key a surface face without nodes in " + context + ".");
  OpenSnLogicalErrorIf(not(centroid_spacing > 0.0) or not std::isfinite(centroid_spacing),
                       "Invalid centroid spacing in " + context + ".");

  // Sum in a canonical node order so that the same face yields a bit-identical centroid, and
  // hence the same key, from either side of an interior surface and in every file.
  std::sort(nodes.begin(),
            nodes.end(),
            [](const Vector3& a, const Vector3& b)
            { return std::tie(a.x, a.y, a.z) < std::tie(b.x, b.y, b.z); });
  Vector3 centroid;
  for (const auto& node : nodes)
    centroid += node;
  centroid *= 1.0 / static_cast<double>(nodes.size());

  const auto KeyComponent = [&](const double coordinate, const size_t dimension)
  {
    const double scaled = (coordinate - centroid_origin[dimension]) / centroid_spacing;
    OpenSnLogicalErrorIf(not std::isfinite(scaled) or std::abs(scaled) > 4.0e18,
                         "A surface face centroid is outside the supported key range in " +
                           context + ".");
    return static_cast<int64_t>(std::llround(scaled));
  };
  return {KeyComponent(centroid.x, 0), KeyComponent(centroid.y, 1), KeyComponent(centroid.z, 2)};
}

namespace
{

/**
 * Key each face of `surface_map` by its centroid, from its node coordinates and its centroid origin
 * and spacing, into its cell_map. The writer and the reader key faces alike, so their keys match.
 * Throws std::logic_error, naming `context`, if a centroid is outside the key range or two faces
 * have the same key. Local.
 */
void
KeySurfaceFaces(DiscreteOrdinatesProblemIO::SurfaceMap& surface_map, const std::string& context)
{
  uint64_t node = 0;
  for (uint64_t ci = 0; ci < surface_map.num_face_nodes.size(); ++ci)
  {
    const auto num_face_nodes = surface_map.num_face_nodes[ci];
    std::vector<Vector3> face_nodes;
    face_nodes.reserve(num_face_nodes);
    for (uint64_t ni = 0; ni < num_face_nodes; ++ni, ++node)
      face_nodes.emplace_back(
        surface_map.nodes_x[node], surface_map.nodes_y[node], surface_map.nodes_z[node]);
    const auto key = DiscreteOrdinatesProblemIO::MakeFaceCentroidKey(
      std::move(face_nodes), surface_map.centroid_origin, surface_map.centroid_spacing, context);
    OpenSnLogicalErrorIf(not surface_map.cell_map.emplace(key, ci).second,
                         "Surface faces " + std::to_string(surface_map.cell_map.at(key)) + " and " +
                           std::to_string(ci) + " of " + context +
                           " have the same face-centroid key. Face centroids must differ by more "
                           "than the centroid spacing " +
                           std::to_string(surface_map.centroid_spacing) + ".");
  }
}

/// The directions of `quadrature`, as consecutive x, y, z triples, and its weights.
std::pair<std::vector<double>, std::vector<double>>
QuadratureArrays(const AngularQuadrature& quadrature)
{
  std::vector<double> omegas, weights;
  for (size_t d = 0; d < quadrature.GetNumAngles(); ++d)
  {
    const auto& omega_d = quadrature.GetOmega(d);
    omegas.insert(omegas.end(), {omega_d.x, omega_d.y, omega_d.z});
    weights.push_back(quadrature.GetWeight(d));
  }
  return {std::move(omegas), std::move(weights)};
}

/**
 * Check that the stored solution of `do_problem` can be exported as surface angular fluxes. The
 * conditions are the same on every rank.
 */
void
CheckSurfaceExportState(const DiscreteOrdinatesProblem& do_problem)
{
  OpenSnInvalidArgumentIf(not do_problem.SaveAngularFluxEnabled(),
                          "Surface angular fluxes require `options.save_angular_flux=true`.");
  OpenSnInvalidArgumentIf(do_problem.HasUncollidedFlux(),
                          "Surface angular fluxes are not available with an uncollided flux: the "
                          "angular flux holds only the collided part.");
  // Adjoint data are paired with forward data by direction, so the adjoint flux must be in the
  // physical orientation that an adjoint solve leaves. Restart data are loaded in the internal
  // sweep orientation.
  OpenSnInvalidArgumentIf(do_problem.IsAdjoint() and not do_problem.IsAdjointSolutionReoriented(),
                          "Surface angular fluxes require the adjoint solution in physical "
                          "orientation. Execute an adjoint solver first; restart data are "
                          "loaded in the internal sweep orientation.");
  // Boundary tags hold the incoming angular flux the solve used, which the solve recorded.
  OpenSnInvalidArgumentIf(not do_problem.HasBoundaryInflow(),
                          "Surface angular fluxes require the angular flux of a completed "
                          "solve. Execute a solver first; an angular flux that was "
                          "zeroed, read from a file, or loaded from restart data has no record of "
                          "its boundary values.");
}

/// The message of a stored angular flux that mixes two time levels.
constexpr const char* mixed_angular_flux_message =
  "Surface angular fluxes: a time step failed after its sweeps began to overwrite the angular "
  "flux, so the stored solution mixes two time levels. Complete a solve before exporting surface "
  "angular fluxes.";

/**
 * Check, on every rank, that the stored angular flux does not mix two time levels on any rank, as
 * a time step that fails after its sweeps began to overwrite it leaves it. Such a step keeps the
 * boundary record of the previous solve, so CheckSurfaceExportState does not detect it. Collective.
 */
void
CheckAngularFluxNotMixed(const DiscreteOrdinatesProblem& do_problem)
{
  OpenSnInvalidArgumentIf(do_problem.IsAngularFluxMixedOnAnyRank(), mixed_angular_flux_message);
}

/// Index of a planar-surface axis: 0 for "x", 1 for "y", and 2 for "z". Requires a valid axis.
size_t
AxisIndex(const std::string& axis)
{
  return axis == "x" ? 0 : (axis == "y" ? 1 : 2);
}

/// Whether every node of face `face_index` lies on the plane where coordinate `axis` is `slice`.
bool
FaceOnPlane(const CellMapping& cell_mapping,
            const size_t face_index,
            const size_t axis,
            const double slice,
            const double surface_tolerance)
{
  const auto& node_locations = cell_mapping.GetNodeLocations();
  const auto num_face_nodes = cell_mapping.GetNumFaceNodes(face_index);
  for (size_t fi = 0; fi < num_face_nodes; ++fi)
  {
    const auto& node = node_locations[cell_mapping.MapFaceNode(face_index, fi)];
    if (std::abs(node[axis] - slice) > surface_tolerance)
      return false;
  }
  return true;
}

using PlanarSurfaces = std::map<std::string, std::pair<std::string, double>>;

/// The requested planar surface that face `face_index` lies on, or nullptr. Requires valid axes.
const PlanarSurfaces::value_type*
FindPlanarSurface(const CellMapping& cell_mapping,
                  const size_t face_index,
                  const PlanarSurfaces& planar_surfs,
                  const double surface_tolerance)
{
  for (const auto& surface : planar_surfs)
  {
    const auto& [axis, slice] = surface.second;
    if (FaceOnPlane(cell_mapping, face_index, AxisIndex(axis), slice, surface_tolerance))
      return &surface;
  }
  return nullptr;
}

/**
 * Throw std::invalid_argument on every rank unless every rank passes the same `names` in the same
 * order. The selections of logical-volume and group surfaces reduce one value per name, so ranks
 * that request different names would mix the counts of different surfaces, or, with different
 * numbers of names, enter different collectives. Collective.
 */
void
RequireSameNamesOnEveryRank(const std::vector<std::string>& names, const std::string& kind)
{
  // The count of names and the length of each name precede the names, so that different lists,
  // including names that contain NUL characters, never serialize alike.
  std::string local = std::to_string(names.size());
  local.push_back(';');
  for (const auto& name : names)
  {
    local.append(std::to_string(name.size())).push_back(':');
    local.append(name);
  }
  bool too_long = local.size() > static_cast<size_t>(std::numeric_limits<int>::max());
  mpi_comm.all_reduce(too_long, mpi::op::logical_or<bool>());
  OpenSnInvalidArgumentIf(too_long,
                          "The " + kind + " surface names are too long to compare across ranks.");
  int length = static_cast<int>(local.size());
  mpi_comm.broadcast(length, 0);
  std::string root = local;
  root.resize(length);
  mpi_comm.broadcast(root.data(), length, 0);
  bool differs = root != local;
  mpi_comm.all_reduce(differs, mpi::op::logical_or<bool>());
  OpenSnInvalidArgumentIf(differs, "Every rank must request the same " + kind + " surface names.");
}

/// The names of the requested logical-volume surfaces, in request order. Local.
std::vector<std::string>
LogVolNames(const SurfaceRequest& request)
{
  std::vector<std::string> names;
  names.reserve(request.logvol_surfs.size());
  for (const auto& [name, volume] : request.logvol_surfs)
    names.push_back(name);
  return names;
}

/// Global mesh bounds and the planar-surface tolerance derived from them.
struct MeshExtent
{
  std::array<double, 3> global_min{};
  std::array<double, 3> global_max{};
  /// Largest side of the global bounding box.
  double length_scale = 0.0;
  /// Distance within which a face node lies on a planar surface.
  double surface_tolerance = 0.0;
};

/**
 * Global mesh bounds. These set the planar-surface tolerance relative to the problem size and
 * are used to reject surfaces outside the mesh. Ranks without cells contribute nothing.
 * Collective.
 */
MeshExtent
ComputeMeshExtent(const Mesh& grid)
{
  std::array<double, 3> local_min{};
  std::array<double, 3> local_max{};
  local_min.fill(std::numeric_limits<double>::max());
  local_max.fill(std::numeric_limits<double>::lowest());
  for (const auto& cell : grid.GetLocalCells())
    for (const auto vid : cell->vertex_ids)
    {
      const auto& vertex = grid.GlobalVertex(vid);
      for (size_t d = 0; d < 3; ++d)
      {
        local_min[d] = std::min(local_min[d], vertex[d]);
        local_max[d] = std::max(local_max[d], vertex[d]);
      }
    }
  MeshExtent extent;
  mpi_comm.all_reduce(local_min.data(), 3, extent.global_min.data(), mpi::op::min<double>());
  mpi_comm.all_reduce(local_max.data(), 3, extent.global_max.data(), mpi::op::max<double>());
  for (size_t d = 0; d < 3; ++d)
    extent.length_scale =
      std::max(extent.length_scale, extent.global_max[d] - extent.global_min[d]);

  extent.surface_tolerance = 1.0e-10 * std::max(extent.length_scale, 1.0e-300);
  return extent;
}

/// Surface tags and faces selected so far, filled in turn by the Select* functions below.
struct SelectedTags
{
  /// Requested boundary names.
  std::set<std::string> boundary_names;
  /// How often each name is requested, over the boundaries and the surfaces of every kind.
  std::map<std::string, int> name_counts;
  /// Every tag, sorted: the order in which the tags are written.
  std::set<std::string> surface_tags;
  /// Tags of the two-sided (interior) surfaces: planar, logical-volume, and group surfaces.
  std::set<std::string> interior_tags;
  /// Tag of each requested boundary, keyed by boundary ID.
  std::map<uint64_t, std::string> boundary_tags;
  /// Tag of each logical-volume-surface and group-surface face, keyed by local cell ID and face.
  std::map<std::pair<uint64_t, size_t>, std::string> selected_faces;
};

/**
 * Register the tags `<name>_u` and `<name>_d` of the two-sided surface `name` of the given kind
 * ("Planar", "Logical-volume", or "Group"). Surfaces of every kind follow the same naming rules, so
 * that each name and tag refers to one surface: the name must be nonempty, and neither the name nor
 * its tags may equal a requested boundary or surface name or another surface's tag. Throws
 * std::invalid_argument. Local.
 */
void
RegisterTwoSidedSurface(const std::string& kind, const std::string& name, SelectedTags& tags)
{
  // A bare _u or _d is not a readable surface tag.
  OpenSnInvalidArgumentIf(name.empty(), kind + " surface names must not be empty.");
  const auto Collision = [&](const std::string& what, const std::string& value)
  {
    return kind + " surface " + what + " " + value + " collides with a requested " +
           (tags.boundary_names.count(value) > 0 ? "boundary name." : "surface name or tag.");
  };
  OpenSnInvalidArgumentIf(tags.name_counts.at(name) > 1 or tags.surface_tags.count(name) > 0,
                          Collision("name", name));
  for (const auto& tag : {name + "_u", name + "_d"})
  {
    OpenSnInvalidArgumentIf(tags.name_counts.count(tag) > 0 or
                              not tags.surface_tags.insert(tag).second,
                            Collision("tag", tag));
    tags.interior_tags.insert(tag);
  }
}

/**
 * Assign face `face_index` of `cell` to `tag` of the logical-volume or group surface `name`. Each
 * face is written under one tag, so throws std::invalid_argument if another logical-volume or group
 * surface holds the face already or the face lies on a requested planar surface. Local.
 */
void
ClaimInteriorFace(const Cell& cell,
                  const size_t face_index,
                  const CellMapping& cell_mapping,
                  const std::string& kind,
                  const std::string& name,
                  const std::string& tag,
                  const SurfaceRequest& request,
                  const double surface_tolerance,
                  SelectedTags& tags)
{
  const bool claimed = tags.selected_faces.try_emplace({cell.local_id, face_index}, tag).second;
  OpenSnInvalidArgumentIf(
    not claimed or FindPlanarSurface(
                     cell_mapping, face_index, request.planar_surfs, surface_tolerance) != nullptr,
    kind + " surface " + name +
      " shares a face with another logical-volume, group, or planar surface.");
}

/// Check the requested boundary names and register their tags. Collective.
void
SelectBoundarySurfaces(const DiscreteOrdinatesProblem& do_problem,
                       const SurfaceRequest& request,
                       SelectedTags& tags)
{
  // Collective, so every rank calls it, whatever boundaries it requests.
  const auto unique_bids = do_problem.GetGrid()->GetUniqueBoundaryIDs();

  // Boundary surfaces are tagged with the requested name.
  RunWithCollectiveErrors<std::invalid_argument>(
    [&]()
    {
      for (const auto& name : request.boundary_surfs)
      {
        const auto bndry_id = do_problem.FindBoundaryID(name);
        OpenSnInvalidArgumentIf(not bndry_id.has_value(),
                                "Boundary " + name + " not found in the boundary-name map.");
        OpenSnInvalidArgumentIf(std::find(unique_bids.begin(), unique_bids.end(), *bndry_id) ==
                                  unique_bids.end(),
                                "Boundary " + name + " not found on grid.");
        tags.boundary_tags[*bndry_id] = name;
        tags.surface_tags.insert(name);
      }
    });
}

/**
 * Check the requested planar surfaces and register their <name>_u and <name>_d tags. Requires
 * the boundary tags. Collective.
 */
void
SelectPlanarSurfaces(const DiscreteOrdinatesProblem& do_problem,
                     const SurfaceRequest& request,
                     const MeshExtent& extent,
                     SelectedTags& tags)
{
  const auto& planar_surfs = request.planar_surfs;
  const auto& grid = do_problem.GetGrid();
  const auto& discretization = do_problem.GetSpatialDiscretization();
  const double surface_tolerance = extent.surface_tolerance;

  // Planar surfaces must lie inside the mesh, on cell faces, and be distinct. A surface that cuts
  // through a cell would have a hole there, so it would no longer separate the two sides and its
  // response would be wrong. A surface that coincides with an exterior boundary would leave its
  // datasets empty, because its faces are assigned the boundary tag. Surface selections may differ
  // by rank, so each rank checks its own.
  RunWithCollectiveErrors<std::invalid_argument>(
    [&]()
    {
      for (auto it = planar_surfs.begin(); it != planar_surfs.end(); ++it)
      {
        const auto& [name, plane] = *it;
        const auto& [axis_name, slice] = plane;
        RegisterTwoSidedSurface("Planar", name, tags);
        OpenSnInvalidArgumentIf(axis_name != "x" and axis_name != "y" and axis_name != "z",
                                "Planar surface " + name +
                                  " has an invalid axis. Expected 'x', 'y', or 'z'.");
        const auto axis = AxisIndex(axis_name);
        // A NaN would pass the comparisons below and match every face.
        OpenSnInvalidArgumentIf(not std::isfinite(slice),
                                "Planar surface " + name + " has a non-finite coordinate.");
        OpenSnInvalidArgumentIf(slice < extent.global_min[axis] - surface_tolerance or
                                  slice > extent.global_max[axis] + surface_tolerance,
                                "Planar surface " + name + " lies outside the mesh.");
        for (auto other = std::next(it); other != planar_surfs.end(); ++other)
          OpenSnInvalidArgumentIf(other->second.first == axis_name and
                                    std::abs(other->second.second - slice) <= surface_tolerance,
                                  "Planar surfaces " + name + " and " + other->first +
                                    " are defined on the same plane.");

        for (const auto& cell : grid->GetLocalCells())
        {
          double cell_min = std::numeric_limits<double>::max();
          double cell_max = std::numeric_limits<double>::lowest();
          for (const auto vid : cell->vertex_ids)
          {
            const auto coordinate = grid->GlobalVertex(vid)[axis];
            cell_min = std::min(cell_min, coordinate);
            cell_max = std::max(cell_max, coordinate);
          }
          OpenSnInvalidArgumentIf(
            cell_min < slice - surface_tolerance and cell_max > slice + surface_tolerance,
            "Planar surface " + name +
              " cuts through mesh cells. Planar surfaces must lie on cell faces.");

          const auto& cell_mapping = discretization.GetCellMapping(*cell);
          for (size_t f = 0; f < cell->faces.size(); ++f)
            OpenSnInvalidArgumentIf(
              not cell->faces[f].has_neighbor and
                FaceOnPlane(cell_mapping, f, axis, slice, surface_tolerance),
              "Planar surface " + name +
                " coincides with an exterior boundary. Request the boundary by name instead.");
        }
      }
    });

  // Every requested planar surface must match at least one face somewhere in the mesh. A plane
  // in a gap between disconnected mesh components, or one that only touches vertices, passes the
  // checks above but would produce empty datasets. Selections may differ by rank, so faces are
  // counted for the union of all ranks' planes. Each rank receives O(P * planes) values, the same
  // order as GetUniqueBoundaryIDs.
  std::vector<int> local_plane_axes;
  std::vector<double> local_plane_slices;
  for (const auto& [name, definition] : planar_surfs)
  {
    local_plane_axes.push_back(static_cast<int>(AxisIndex(definition.first)));
    local_plane_slices.push_back(definition.second);
  }
  std::vector<int> all_plane_axes;
  std::vector<double> all_plane_slices;
  mpi_comm.all_gather(local_plane_axes, all_plane_axes);
  mpi_comm.all_gather(local_plane_slices, all_plane_slices);

  // Identical on all ranks: sort, then merge planes that coincide within the tolerance.
  std::vector<std::pair<int, double>> planes;
  planes.reserve(all_plane_axes.size());
  for (size_t i = 0; i < all_plane_axes.size(); ++i)
    planes.emplace_back(all_plane_axes[i], all_plane_slices[i]);
  std::sort(planes.begin(), planes.end());
  const auto SamePlane =
    [surface_tolerance](const std::pair<int, double>& a, const std::pair<int, double>& b)
  { return a.first == b.first and std::abs(a.second - b.second) <= surface_tolerance; };
  planes.erase(std::unique(planes.begin(), planes.end(), SamePlane), planes.end());

  std::vector<uint64_t> local_plane_faces(planes.size(), 0);
  for (const auto& cell : grid->GetLocalCells())
  {
    const auto& cell_mapping = discretization.GetCellMapping(*cell);
    for (size_t f = 0; f < cell->faces.size(); ++f)
      for (size_t p = 0; p < planes.size(); ++p)
        if (FaceOnPlane(cell_mapping, f, planes[p].first, planes[p].second, surface_tolerance))
          ++local_plane_faces[p];
  }
  std::vector<uint64_t> plane_faces(planes.size(), 0);
  mpi_comm.all_reduce(local_plane_faces.data(),
                      static_cast<int>(planes.size()),
                      plane_faces.data(),
                      mpi::op::sum<uint64_t>());

  RunWithCollectiveErrors<std::invalid_argument>(
    [&]()
    {
      for (const auto& [name, definition] : planar_surfs)
      {
        const std::pair<int, double> plane(static_cast<int>(AxisIndex(definition.first)),
                                           definition.second);
        for (size_t p = 0; p < planes.size(); ++p)
          OpenSnInvalidArgumentIf(SamePlane(planes[p], plane) and plane_faces[p] == 0,
                                  "Planar surface " + name + " matches no mesh faces.");
      }
    });
}

/**
 * Check the requested logical-volume surfaces and select their faces: a face whose two cells
 * differ in whether their centroids lie inside the volume. Every rank must request the same
 * logical-volume surfaces, because the face counts are reduced in request order. Collective.
 */
void
SelectLogVolSurfaces(const DiscreteOrdinatesProblem& do_problem,
                     const SurfaceRequest& request,
                     const MeshExtent& extent,
                     SelectedTags& tags)
{
  const auto& logvol_surfs = request.logvol_surfs;
  RequireSameNamesOnEveryRank(LogVolNames(request), "logical-volume");
  if (logvol_surfs.empty())
    return;

  const auto& grid = do_problem.GetGrid();
  const auto& discretization = do_problem.GetSpatialDiscretization();

  RunWithCollectiveErrors<std::invalid_argument>(
    [&]()
    {
      for (const auto& [name, volume] : logvol_surfs)
      {
        RegisterTwoSidedSurface("Logical-volume", name, tags);
        OpenSnInvalidArgumentIf(volume == nullptr,
                                "Logical-volume surface " + name + " has no logical volume.");
      }
    });

  // Select the faces of each logical-volume surface: a face whose two cells differ in whether their
  // centroids lie inside the volume. The inside cell's copy of the face is tagged <name>_u, so its
  // outward normal points out of the volume; the outside cell's copy is tagged <name>_d. Neighbor
  // cells are local or ghost cells, which every rank stores for its local cells' faces. A boundary
  // face of an inside cell has no outside cell, so it is not part of the surface: the surface is
  // left open there, and the omitted faces are counted for a warning. The faces claimed from inside
  // and from outside cells are counted separately: each face of the surface is claimed once from
  // each side, so the counts differ only if ranks classify the cells at their partition boundaries
  // differently, which logical volumes that differ by rank would do.
  std::vector<uint64_t> local_inside_faces(logvol_surfs.size(), 0);
  std::vector<uint64_t> local_outside_faces(logvol_surfs.size(), 0);
  std::vector<uint64_t> local_boundary_faces(logvol_surfs.size(), 0);
  RunWithCollectiveErrors<std::invalid_argument>(
    [&]()
    {
      size_t s = 0;
      for (const auto& [name, volume] : logvol_surfs)
      {
        // Each cell is tested once per volume; a surface-mesh volume test can be costly.
        std::map<uint64_t, bool> inside;
        const auto CellInside = [&](const Cell& cell)
        {
          const auto [it, inserted] = inside.try_emplace(cell.global_id, false);
          if (inserted)
            it->second = volume->Inside(cell.centroid);
          return it->second;
        };

        for (const auto& cell : grid->GetLocalCells())
        {
          const bool cell_inside = CellInside(*cell);
          const auto& cell_mapping = discretization.GetCellMapping(*cell);
          for (size_t f = 0; f < cell->faces.size(); ++f)
          {
            const auto& face = cell->faces[f];
            if (not face.has_neighbor)
            {
              if (cell_inside)
                ++local_boundary_faces[s];
              continue;
            }
            if (cell_inside == CellInside(grid->GetGlobalCell(face.neighbor_id)))
              continue;

            ++(cell_inside ? local_inside_faces : local_outside_faces)[s];
            ClaimInteriorFace(*cell,
                              f,
                              cell_mapping,
                              "Logical-volume",
                              name,
                              name + (cell_inside ? "_u" : "_d"),
                              request,
                              extent.surface_tolerance,
                              tags);
          }
        }
        ++s;
      }
    });

  // Every rank needs the global counts to reject a surface; rank 0 also logs the warning.
  const auto GlobalCounts = [&logvol_surfs](std::vector<uint64_t>& local)
  {
    std::vector<uint64_t> global(logvol_surfs.size(), 0);
    mpi_comm.all_reduce(
      local.data(), static_cast<int>(logvol_surfs.size()), global.data(), mpi::op::sum<uint64_t>());
    return global;
  };
  const auto inside_faces = GlobalCounts(local_inside_faces);
  const auto outside_faces = GlobalCounts(local_outside_faces);
  const auto boundary_faces = GlobalCounts(local_boundary_faces);
  size_t s = 0;
  for (const auto& [name, volume] : logvol_surfs)
  {
    OpenSnInvalidArgumentIf(inside_faces[s] + outside_faces[s] == 0,
                            "Logical-volume surface " + name + " matches no mesh faces.");
    OpenSnInvalidArgumentIf(
      inside_faces[s] != outside_faces[s],
      "Logical-volume surface " + name + " selects " + std::to_string(inside_faces[s]) +
        " faces from cells inside its volume but " + std::to_string(outside_faces[s]) +
        " from cells outside it, so the ranks classify the cells at their "
        "partition boundaries differently. Pass the same logical volume on "
        "every rank.");
    if (boundary_faces[s] > 0)
      log.Log0Warning() << "Logical-volume surface " << name
                        << " reaches an exterior boundary: " << boundary_faces[s]
                        << " face(s) of cells inside its volume lie on the domain boundary and "
                           "are not written; "
                        << name << "_u and " << name << "_d hold only the " << inside_faces[s]
                        << " interior face(s). A surface response along " << name
                        << " omits the boundary part, which contributes nothing where the "
                           "boundary is vacuum, or reflecting, in both the forward and adjoint "
                           "problems, but not where particles enter through it."
                        << std::endl;
    ++s;
  }
}

/**
 * Check the requested group surfaces and select their faces: faces inside the mesh whose tag
 * belongs to the group. Every rank must request the same groups, because the face counts are
 * reduced in request order. Collective.
 */
void
SelectGroupSurfaces(const DiscreteOrdinatesProblem& do_problem,
                    const SurfaceRequest& request,
                    const MeshExtent& extent,
                    SelectedTags& tags)
{
  const auto& group_surfs = request.group_surfs;
  RequireSameNamesOnEveryRank(group_surfs, "group");
  if (group_surfs.empty())
    return;

  const auto& grid = do_problem.GetGrid();
  const auto& discretization = do_problem.GetSpatialDiscretization();

  // Group surfaces are physical groups of the mesh file, registered in the boundary-name map.
  const auto& boundary_name_map = grid->GetBoundaryNameMap();
  std::map<uint64_t, std::string> group_names;
  RunWithCollectiveErrors<std::invalid_argument>(
    [&]()
    {
      for (const auto& name : group_surfs)
      {
        const auto group = boundary_name_map.find(name);
        OpenSnInvalidArgumentIf(group == boundary_name_map.end(),
                                "Group surface " + name +
                                  " is not a physical group of dimension one less than the mesh.");
        RegisterTwoSidedSurface("Group", name, tags);
        group_names[group->second] = name;
      }
    });

  // Select the faces of each group surface: faces inside the mesh whose tag belongs to the
  // group. The copy of a face whose outward normal points along the reference normal of the
  // mesh-file element is tagged <name>_u, and the other copy <name>_d.
  const auto& face_tags = grid->GetInteriorFaceTags();
  const bool two_d = grid->GetDimension() == 2;
  std::map<std::string, uint64_t> local_group_faces;
  for (const auto& name : group_surfs)
    local_group_faces[name] = 0;

  RunWithCollectiveErrors<std::invalid_argument>(
    [&]()
    {
      for (const auto& cell : grid->GetLocalCells())
      {
        const auto& cell_mapping = discretization.GetCellMapping(*cell);
        for (size_t f = 0; f < cell->faces.size(); ++f)
        {
          const auto& face = cell->faces[f];
          if (not face.has_neighbor)
            continue;
          auto key = face.vertex_ids;
          std::sort(key.begin(), key.end());
          const auto face_tag = face_tags.find(key);
          if (face_tag == face_tags.end())
            continue;
          const auto group = group_names.find(face_tag->second.group_id);
          if (group == group_names.end())
            continue;

          const auto& element = face_tag->second.vertex_ids;
          const auto& v0 = grid->GlobalVertex(element[0]);
          const auto& v1 = grid->GlobalVertex(element[1]);
          const Vector3 tangent = v1 - v0;
          const Vector3 reference_normal = two_d
                                             ? Vector3(tangent.y, -tangent.x, 0.0)
                                             : tangent.Cross(grid->GlobalVertex(element[2]) - v0);
          const auto& name = group->second;
          ++local_group_faces[name];
          ClaimInteriorFace(*cell,
                            f,
                            cell_mapping,
                            "Group",
                            name,
                            name + (face.normal.Dot(reference_normal) > 0.0 ? "_u" : "_d"),
                            request,
                            extent.surface_tolerance,
                            tags);
        }
      }
    });

  // Every rank requests the same groups in the same order.
  std::vector<uint64_t> local_counts, counts(group_surfs.size(), 0);
  for (const auto& name : group_surfs)
    local_counts.push_back(local_group_faces[name]);
  mpi_comm.all_reduce(local_counts.data(),
                      static_cast<int>(local_counts.size()),
                      counts.data(),
                      mpi::op::sum<uint64_t>());
  for (size_t g = 0; g < group_surfs.size(); ++g)
    OpenSnInvalidArgumentIf(counts[g] == 0,
                            "Group surface " + group_surfs[g] +
                              " has no faces inside the mesh. Export faces on the exterior "
                              "boundary with boundary_surfaces. Group surfaces are available "
                              "only on meshes that a mesh generator's Execute sets up from a "
                              "file.");
}

} // namespace

std::shared_ptr<const SurfaceSelection>
DiscreteOrdinatesProblemIO::SelectSurfaces(const DiscreteOrdinatesProblem& do_problem,
                                           const SurfaceRequest& request)
{
  const auto& boundary_surfs = request.boundary_surfs;
  const auto& planar_surfs = request.planar_surfs;
  const auto& logvol_surfs = request.logvol_surfs;
  const auto& group_surfs = request.group_surfs;

  // Get problem information
  const auto& grid = do_problem.GetGrid();
  const auto& discretization = do_problem.GetSpatialDiscretization();

  int surfaces_requested =
    boundary_surfs.empty() and planar_surfs.empty() and logvol_surfs.empty() and group_surfs.empty()
      ? 0
      : 1;
  mpi_comm.all_reduce(surfaces_requested, mpi::op::max<int>());
  OpenSnLogicalErrorIf(not surfaces_requested,
                       "No surface provided. Provide boundary names, planar surfaces, "
                       "logical-volume surfaces, or group surfaces.");

  const auto extent = ComputeMeshExtent(*grid);
  const auto& global_min = extent.global_min;
  const double surface_tolerance = extent.surface_tolerance;

  // Every name of the request, so that the naming rules see the names of later surfaces too.
  SelectedTags tags;
  for (const auto& name : boundary_surfs)
  {
    tags.boundary_names.insert(name);
    ++tags.name_counts[name];
  }
  for (const auto& [name, plane] : planar_surfs)
    ++tags.name_counts[name];
  for (const auto& [name, volume] : logvol_surfs)
    ++tags.name_counts[name];
  for (const auto& name : group_surfs)
    ++tags.name_counts[name];

  SelectBoundarySurfaces(do_problem, request, tags);
  SelectPlanarSurfaces(do_problem, request, extent, tags);
  SelectLogVolSurfaces(do_problem, request, extent, tags);
  SelectGroupSurfaces(do_problem, request, extent, tags);
  const auto& surface_tags = tags.surface_tags;
  const auto& interior_tags = tags.interior_tags;
  const auto& bndry_tags = tags.boundary_tags;
  const auto& selected_face_tags = tags.selected_faces;

  // Tags are sorted, the order in which they are written.
  const auto num_tags = surface_tags.size();
  auto selection = std::make_shared<SurfaceSelection>();
  selection->request = request;
  selection->tags.assign(surface_tags.begin(), surface_tags.end());
  std::map<std::string, size_t> tag_index;
  for (size_t t = 0; t < num_tags; ++t)
  {
    tag_index[selection->tags[t]] = t;
    selection->interior.push_back(interior_tags.count(selection->tags[t]) > 0);
  }
  // Origin and spacing used to key surface faces by centroid. Subtracting the origin keeps the
  // keys independent of mesh translation.
  selection->centroid_origin = global_min;
  selection->centroid_spacing = 1.0e-9 * (extent.length_scale > 0.0 ? extent.length_scale : 1.0);

  // Face geometry and finite-element data of each tag, shared by all groupsets.
  std::vector<SurfaceMap> tag_maps(num_tags);
  const auto& unit_cell_matrices = do_problem.GetUnitCellMatrices();
  const double measure_scale = IntegralMeasureScale(grid->GetCoordinateSystem());

  for (const auto& cell : grid->GetLocalCells())
  {
    const auto& cell_mapping = discretization.GetCellMapping(*cell);
    const auto& node_locations = cell_mapping.GetNodeLocations();
    const auto& fe_values = unit_cell_matrices.at(cell->local_id);

    for (size_t f = 0; f < cell->faces.size(); ++f)
    {
      const auto& face = cell->faces[f];
      bool is_surface = false;
      std::optional<uint64_t> boundary_id;
      std::string surface_name;

      // Planar surface mapping: _u where the outward normal points along the positive axis.
      if (const auto* planar = FindPlanarSurface(cell_mapping, f, planar_surfs, surface_tolerance))
      {
        surface_name =
          planar->first + (face.normal[AxisIndex(planar->second.first)] > 0.0 ? "_u" : "_d");
        is_surface = true;
      }

      // Logical-volume surface and group surface mapping. Faces were selected above and are
      // not shared with other surfaces.
      if (not is_surface and face.has_neighbor)
      {
        const auto selected = selected_face_tags.find({cell->local_id, f});
        if (selected != selected_face_tags.end())
        {
          surface_name = selected->second;
          is_surface = true;
        }
      }

      // Boundary surface mapping
      if (not boundary_surfs.empty() and not face.has_neighbor)
      {
        const auto tag = bndry_tags.find(face.neighbor_id);
        if (tag != bndry_tags.end())
        {
          surface_name = tag->second;
          boundary_id = face.neighbor_id;
          is_surface = true;
        }
      }

      if (not is_surface)
        continue;

      const auto num_face_nodes = cell_mapping.GetNumFaceNodes(f);
      SurfaceSelection::Face surface_face;
      surface_face.cell_local_id = static_cast<std::uint32_t>(cell->local_id);
      surface_face.face_index = static_cast<unsigned int>(f);
      surface_face.boundary_id = boundary_id;
      surface_face.tag = tag_index.at(surface_name);
      surface_face.normal = face.normal;
      surface_face.node_indices.reserve(num_face_nodes);

      auto& tag_map = tag_maps[surface_face.tag];
      tag_map.cell_ids.push_back(cell->global_id);
      tag_map.num_face_nodes.push_back(num_face_nodes);
      tag_map.normals.insert(tag_map.normals.end(), {face.normal.x, face.normal.y, face.normal.z});

      // Physical face integrals: curvilinear unit integrals omit the angular extent (2*pi in RZ).
      const auto& int_f_shape_i = fe_values.intS_shapeI[f];
      const auto& mass_matrix = fe_values.intS_shapeI_shapeJ[f];
      for (size_t fi = 0; fi < num_face_nodes; ++fi)
      {
        const auto i = cell_mapping.MapFaceNode(f, fi);
        const auto& node = node_locations[i];
        surface_face.node_indices.push_back(i);
        tag_map.fe_shape.push_back(measure_scale * int_f_shape_i(i));
        tag_map.nodes_x.push_back(node.x);
        tag_map.nodes_y.push_back(node.y);
        tag_map.nodes_z.push_back(node.z);

        for (size_t fj = 0; fj < num_face_nodes; ++fj)
        {
          const auto j = cell_mapping.MapFaceNode(f, fj);
          tag_map.mass_matrix.push_back(measure_scale * mass_matrix(i, j));
        }
      }
      selection->faces.push_back(std::move(surface_face));
    }
  }

  // Key each face by its centroid from the node coordinates, as ReadSurfaceAngularFluxes does from
  // the stored coordinates, so the keys are the same as those of the written data.
  RunWithCollectiveErrors<std::logic_error>(
    [&]()
    {
      for (size_t t = 0; t < num_tags; ++t)
      {
        auto& tag_map = tag_maps[t];
        tag_map.centroid_origin = selection->centroid_origin;
        tag_map.centroid_spacing = selection->centroid_spacing;
        KeySurfaceFaces(tag_map, selection->tags[t]);
      }
    });
  for (auto& tag_map : tag_maps)
    selection->maps.push_back(std::make_shared<const SurfaceMap>(std::move(tag_map)));

  return selection;
}

namespace
{

/**
 * Return this rank's surface angular fluxes of groupset `gs` of the problem's stored solution on
 * the faces of `selection`, one entry per tag, in the order of `selection.tags`. Requires the
 * checks of ExtractSurfaceAngularFluxes. Local.
 */
std::vector<DiscreteOrdinatesProblemIO::SurfaceAngularFlux>
ExtractGroupsetSurfaceAngularFluxes(const DiscreteOrdinatesProblem& do_problem,
                                    const SurfaceSelection& selection,
                                    const size_t gs)
{
  const auto num_tags = selection.tags.size();
  OpenSnLogicalErrorIf(selection.interior.size() != num_tags or selection.maps.size() != num_tags,
                       "The surface selection has inconsistent tag data.");
  const auto& psi = do_problem.GetPsiNewLocal();
  const bool adjoint = do_problem.IsAdjoint();
  const auto num_partitions = static_cast<uint64_t>(opensn::mpi_comm.size());

  const auto& groupset = do_problem.GetGroupsets()[gs];
  const auto groupset_id = groupset.id;
  const auto& quadrature = groupset.quadrature;
  const auto num_gs_dirs = quadrature->GetNumAngles();
  const auto num_gs_groups = groupset.GetNumGroups();

  const auto [omegas, weights] = QuadratureArrays(*quadrature);

  std::vector<DiscreteOrdinatesProblemIO::SurfaceData> data(num_tags);
  for (size_t t = 0; t < num_tags; ++t)
  {
    const auto num_values = selection.maps[t]->nodes_x.size() * num_gs_dirs * num_gs_groups;
    data[t].psi.reserve(num_values);
    if (not selection.interior[t])
      data[t].upwind_psi.reserve(num_values);
  }

  // On a boundary face, a direction that enters the domain takes its upwind value from the
  // boundary condition: mu_d < 0 for a forward problem, and mu_d > 0 for an adjoint problem in
  // physical orientation, whose transport direction is -Omega_d. The values are those the solve
  // recorded, indexed by sweep direction, which for an adjoint problem is the direction opposite
  // to the physical one. A reflection commutes with reversing the direction, so the recorded
  // reflected angular flux of sweep direction opposite[d] is that of physical direction d.
  const auto opposite = adjoint ? quadrature->MapOppositeDirections() : std::vector<size_t>{};

  for (const auto& surface_face : selection.faces)
  {
    auto& surface_data = data[surface_face.tag];
    const bool on_boundary = surface_face.boundary_id.has_value();

    for (size_t fi = 0; fi < surface_face.node_indices.size(); ++fi)
    {
      const auto i = surface_face.node_indices[fi];
      for (size_t d = 0; d < num_gs_dirs; ++d)
      {
        const auto mu_d = quadrature->GetOmega(d).Dot(surface_face.normal);
        const bool enters = adjoint ? mu_d > 0.0 : mu_d < 0.0;
        for (unsigned int g = 0; g < num_gs_groups; ++g)
        {
          const double psi_value = psi.Get(surface_face.cell_local_id,
                                           static_cast<std::uint32_t>(d),
                                           groupset_id,
                                           g,
                                           static_cast<std::uint32_t>(i));
          surface_data.psi.push_back(psi_value);
          if (not on_boundary)
            continue;
          if (not enters)
            surface_data.upwind_psi.push_back(psi_value);
          else
            surface_data.upwind_psi.push_back(
              do_problem.GetBoundaryInflow(groupset_id,
                                           surface_face.cell_local_id,
                                           surface_face.face_index,
                                           static_cast<unsigned int>(fi),
                                           static_cast<unsigned int>(adjoint ? opposite[d] : d),
                                           g));
        }
      }
    }
  }

  std::vector<DiscreteOrdinatesProblemIO::SurfaceAngularFlux> surf_fluxes(num_tags);
  for (size_t t = 0; t < num_tags; ++t)
  {
    auto& surf_flux = surf_fluxes[t];
    surf_flux.groupset_id = groupset_id;
    surf_flux.adjoint = adjoint;
    surf_flux.num_partitions = num_partitions;
    surf_flux.file_set_id = 0;
    surf_flux.num_directions = num_gs_dirs;
    surf_flux.num_groups = num_gs_groups;
    surf_flux.first_group = groupset.first_group;
    surf_flux.surface_name = selection.tags[t];
    surf_flux.interior = selection.interior[t];
    surf_flux.mapping = selection.maps[t];
    surf_flux.data = std::move(data[t]);
    surf_flux.data.omega = omegas;
    surf_flux.data.weights = weights;
  }

  return surf_fluxes;
}

} // namespace

std::vector<DiscreteOrdinatesProblemIO::SurfaceAngularFlux>
DiscreteOrdinatesProblemIO::ExtractSurfaceAngularFluxes(const DiscreteOrdinatesProblem& do_problem,
                                                        const SurfaceSelection& selection)
{
  CheckSurfaceExportState(do_problem);
  // Not collective: GetSurfaceAngularFluxes and WriteSurfaceAngularFluxes check every rank first.
  OpenSnInvalidArgumentIf(do_problem.IsAngularFluxMixed(), mixed_angular_flux_message);

  const auto num_groupsets = do_problem.GetGroupsets().size();
  std::vector<SurfaceAngularFlux> surf_fluxes;
  surf_fluxes.reserve(num_groupsets * selection.tags.size());
  for (size_t gs = 0; gs < num_groupsets; ++gs)
  {
    auto groupset_fluxes = ExtractGroupsetSurfaceAngularFluxes(do_problem, selection, gs);
    std::move(groupset_fluxes.begin(), groupset_fluxes.end(), std::back_inserter(surf_fluxes));
  }
  return surf_fluxes;
}

namespace
{

/**
 * Return the problem's cached selection of `request`, or select the surfaces and cache them.
 * Collective: if any rank has no cached selection, every rank selects its surfaces again, so that
 * all ranks take part in the collectives of the selection. Throws std::invalid_argument on every
 * rank if the ranks request different logical-volume or group surfaces.
 */
std::shared_ptr<const SurfaceSelection>
FindOrSelectSurfaces(DiscreteOrdinatesProblem& do_problem, const SurfaceRequest& request)
{
  // A cached selection on every rank does not show that the ranks requested the same surfaces:
  // each rank may hit a different selection. The names that every rank must share are therefore
  // compared on every call, as the selection compares them.
  RequireSameNamesOnEveryRank(LogVolNames(request), "logical-volume");
  RequireSameNamesOnEveryRank(request.group_surfs, "group");

  std::shared_ptr<const SurfaceSelection> selection;
  for (const auto& cached : do_problem.GetCachedSurfaceSelections())
    if (cached->request == request)
      selection = cached;

  int missing = selection == nullptr ? 1 : 0;
  mpi_comm.all_reduce(missing, mpi::op::max<int>());
  if (missing == 0)
    return selection;

  selection = DiscreteOrdinatesProblemIO::SelectSurfaces(do_problem, request);
  do_problem.CacheSurfaceSelection(selection);
  return selection;
}

/**
 * Check that the recorded boundary values of the requested boundaries are at the time of the
 * stored angular flux. Requires the boundary names to be checked, as SelectSurfaces does.
 * Collective: surface selections may differ by rank, so the ranks agree before any of them throws.
 */
void
CheckBoundaryInflowTime(const DiscreteOrdinatesProblem& do_problem, const SurfaceRequest& request)
{
  // After a time step with theta < 1, the stored angular flux is at t^{n+1}, but the recorded
  // values entering through a boundary with a source are at t^{n+theta}, and those of a reflecting
  // boundary are the reflection of psi^{n+1} rather than the values the sweeps used. Only vacuum
  // boundaries, which enter zero at every time, give a record of one time level. The type is the
  // one the solve recorded the values with, whatever the boundary options are now.
  RunWithCollectiveErrors<std::invalid_argument>(
    [&]()
    {
      if (do_problem.IsBoundaryInflowAtSolutionTime())
        return;
      for (const auto& bndry : request.boundary_surfs)
      {
        const auto bndry_id = do_problem.FindBoundaryID(bndry);
        OpenSnInvalidArgumentIf(
          bndry_id.has_value() and
            do_problem.GetBoundaryInflowType(*bndry_id) != LBSBoundaryType::VACUUM,
          "Boundary " + bndry +
            " was not a vacuum boundary in the time step with theta < 1 that produced the angular "
            "flux, so its entering values would be at another time than the angular flux. Export "
            "it after a step with theta = 1, or export only vacuum boundaries and interior "
            "surfaces.");
      }
    });
}

} // namespace

std::vector<DiscreteOrdinatesProblemIO::SurfaceAngularFlux>
DiscreteOrdinatesProblemIO::GetSurfaceAngularFluxes(DiscreteOrdinatesProblem& do_problem,
                                                    const SurfaceRequest& request)
{
  // Check the solution before the collective selection.
  CheckAngularFluxNotMixed(do_problem);
  CheckSurfaceExportState(do_problem);
  const auto selection = FindOrSelectSurfaces(do_problem, request);
  CheckBoundaryInflowTime(do_problem, request);
  return ExtractSurfaceAngularFluxes(do_problem, *selection);
}

void
DiscreteOrdinatesProblemIO::WriteSurfaceAngularFluxes(
  DiscreteOrdinatesProblem& do_problem,
  const std::string& file_base,
  const std::vector<std::string>& boundary_surfs,
  const std::map<std::string, std::pair<std::string, double>>& planar_surfs,
  const std::map<std::string, std::shared_ptr<LogicalVolume>>& logvol_surfs,
  const std::vector<std::string>& group_surfs)
{
  // Check the solution before the collective selection and before the file is truncated.
  CheckAngularFluxNotMixed(do_problem);
  CheckSurfaceExportState(do_problem);
  const SurfaceRequest request{boundary_surfs, planar_surfs, logvol_surfs, group_surfs};
  const auto selection = FindOrSelectSurfaces(do_problem, request);
  CheckBoundaryInflowTime(do_problem, request);

  const auto& groupsets = do_problem.GetGroupsets();
  const auto num_groupsets = static_cast<uint64_t>(groupsets.size());
  const auto num_tags = selection->tags.size();

  // A random identifier shared by every file of this set. Collective.
  uint64_t file_set_id = 0;
  if (opensn::mpi_comm.rank() == 0)
  {
    std::random_device device;
    file_set_id = (static_cast<uint64_t>(device()) << 32) ^ static_cast<uint64_t>(device());
  }
  opensn::mpi_comm.broadcast(file_set_id, 0);

  // Open the HDF5 file
  const std::string file_name = file_base + std::to_string(opensn::mpi_comm.rank()) + ".h5";
  const H5FileHandle file(H5Fcreate(file_name.c_str(), H5F_ACC_TRUNC, H5P_DEFAULT, H5P_DEFAULT));
  OpenSnLogicalErrorIf(file.Id() < 0,
                       "WriteSurfaceAngularFluxes: Failed to open " + file_name + ".");

  const auto CreateGroupError = [&file_name](const std::string& group)
  {
    std::string message = "Failed to create ";
    message.append(group).append(" in ").append(file_name).append(".");
    return message;
  };

  log.Log() << "Writing surface angular flux data to " << file_base;

  OpenSnLogicalErrorIf(
    not H5CreateAttribute(file.Id(), "format_version", SURFACE_FILE_FORMAT_VERSION),
    "Failed to write the file format version to " + file_name + ".");
  OpenSnLogicalErrorIf(not H5CreateAttribute(file.Id(), "num_groupsets", num_groupsets),
                       "Failed to write the number of groupsets to " + file_name + ".");
  // Identifies the files written by this call, so that readers reject a file left over from
  // another set written to the same prefix.
  OpenSnLogicalErrorIf(not H5CreateAttribute(file.Id(), "file_set_id", file_set_id),
                       "Failed to write the file-set identifier to " + file_name + ".");
  OpenSnLogicalErrorIf(not H5CreateAttribute<bool>(file.Id(), "adjoint", do_problem.IsAdjoint()),
                       "Failed to write the adjoint flag to " + file_name + ".");
  // The checks above admit only physically oriented adjoint data.
  const auto orientation =
    do_problem.IsAdjoint() ? AdjointFluxOrientation::PHYSICAL : AdjointFluxOrientation::UNSPECIFIED;
  OpenSnLogicalErrorIf(
    not H5CreateAttribute(file.Id(), "adjoint_orientation", static_cast<unsigned int>(orientation)),
    "Failed to write the adjoint orientation to " + file_name + ".");
  // Readers that redistribute the surface data use this to discover all files of the set.
  OpenSnLogicalErrorIf(not H5CreateAttribute(file.Id(),
                                             "num_partitions",
                                             static_cast<uint64_t>(opensn::mpi_comm.size())),
                       "Failed to write the number of partitions to " + file_name + ".");
  // Origin and spacing used by readers to key surface faces by centroid.
  for (size_t d = 0; d < 3; ++d)
    OpenSnLogicalErrorIf(not H5CreateAttribute(file.Id(),
                                               "centroid_origin_" + std::to_string(d),
                                               selection->centroid_origin[d]),
                         "Failed to write the centroid origin to " + file_name + ".");
  OpenSnLogicalErrorIf(
    not H5CreateAttribute(file.Id(), "centroid_spacing", selection->centroid_spacing),
    "Failed to write the centroid spacing to " + file_name + ".");
  OpenSnLogicalErrorIf(not H5CreateGroup(file.Id(), "mesh"),
                       "Failed to create the mesh group in " + file_name + ".");

  for (size_t t = 0; t < num_tags; ++t)
  {
    const auto& surface_id = selection->tags[t];
    const auto& tag_map = *selection->maps[t];
    const std::string surface_mesh = "mesh/" + surface_id;
    OpenSnLogicalErrorIf(not H5CreateGroup(file.Id(), surface_mesh),
                         CreateGroupError(surface_mesh));
    // Whether the tag is one side of an interior surface or a boundary, which may have any name.
    OpenSnLogicalErrorIf(
      not H5CreateAttribute<bool>(file.Id(), surface_mesh + "/interior", selection->interior[t]),
      "Failed to write the surface kind for " + surface_id + ".");
    const auto WriteMesh = [&](const std::string& dataset, const auto& values)
    {
      const auto path = std::string(surface_mesh).append("/").append(dataset);
      OpenSnLogicalErrorIf(
        not H5WriteDataset1D(file.Id(), path, values),
        std::string("Failed to write ").append(path).append(" to ").append(file_name).append("."));
    };
    WriteMesh("cell_ids", tag_map.cell_ids);
    WriteMesh("num_face_nodes", tag_map.num_face_nodes);
    WriteMesh("nodes_x", tag_map.nodes_x);
    WriteMesh("nodes_y", tag_map.nodes_y);
    WriteMesh("nodes_z", tag_map.nodes_z);
    WriteMesh("normals", tag_map.normals);
    WriteMesh("fe_shape", tag_map.fe_shape);
    WriteMesh("M_ij", tag_map.mass_matrix);
  }

  for (size_t gs = 0; gs < groupsets.size(); ++gs)
  {
    const auto& groupset = groupsets[gs];
    const auto& quadrature = groupset.quadrature;
    const auto num_gs_dirs = quadrature->GetNumAngles();
    const auto num_gs_groups = groupset.GetNumGroups();

    // The quadrature is stored once per groupset.
    const std::string group_name = "groupset_" + std::to_string(groupset.id);
    OpenSnLogicalErrorIf(not H5CreateGroup(file.Id(), group_name), CreateGroupError(group_name));
    OpenSnLogicalErrorIf(
      not H5CreateAttribute(file.Id(), group_name + "/num_directions", num_gs_dirs),
      "Failed to write the direction count for " + group_name + ".");
    OpenSnLogicalErrorIf(
      not H5CreateAttribute(file.Id(), group_name + "/num_groups", num_gs_groups),
      "Failed to write the group count for " + group_name + ".");
    OpenSnLogicalErrorIf(not H5CreateAttribute(file.Id(),
                                               group_name + "/first_group",
                                               static_cast<uint64_t>(groupset.first_group)),
                         "Failed to write the first group for " + group_name + ".");
    const auto [omegas, weights] = QuadratureArrays(*quadrature);
    OpenSnLogicalErrorIf(not H5WriteDataset1D(file.Id(), group_name + "/omega", omegas),
                         "Failed to write the directions of " + group_name + ".");
    OpenSnLogicalErrorIf(not H5WriteDataset1D(file.Id(), group_name + "/weights", weights),
                         "Failed to write the quadrature weights of " + group_name + ".");

    // One groupset at a time, so that only its surface angular flux is held.
    const auto surf_fluxes = ExtractGroupsetSurfaceAngularFluxes(do_problem, *selection, gs);
    for (size_t t = 0; t < num_tags; ++t)
    {
      std::string surf_group = group_name;
      surf_group.append("/").append(selection->tags[t]);
      OpenSnLogicalErrorIf(not H5CreateGroup(file.Id(), surf_group), CreateGroupError(surf_group));

      const auto& data = surf_fluxes[t].data;
      OpenSnLogicalErrorIf(not H5WriteDataset1D(file.Id(), surf_group + "/surf_flux", data.psi),
                           "Failed to write surface angular flux for " + surf_group + ".");
      if (not selection->interior[t])
        OpenSnLogicalErrorIf(
          not H5WriteDataset1D(file.Id(), surf_group + "/upwind_flux", data.upwind_psi),
          "Failed to write the upwind surface angular flux for " + surf_group + ".");
    }
  }
}

namespace
{

uint64_t
CheckedMultiply(const uint64_t a, const uint64_t b, const std::string& context)
{
  OpenSnLogicalErrorIf(b != 0 and a > std::numeric_limits<uint64_t>::max() / b,
                       "Size overflow for " + context + ".");
  return a * b;
}

} // namespace

std::vector<DiscreteOrdinatesProblemIO::SurfaceAngularFlux>
DiscreteOrdinatesProblemIO::ReadSurfaceAngularFluxes(const std::string& file_base,
                                                     const uint64_t partition,
                                                     const std::vector<std::string>& surfaces)
{
  OpenSnInvalidArgumentIf(surfaces.empty(), "At least one surface tag is required.");

  const std::string file_name = file_base + std::to_string(partition) + ".h5";
  const H5FileHandle file(H5Fopen(file_name.c_str(), H5F_ACC_RDONLY, H5P_DEFAULT));
  OpenSnLogicalErrorIf(file.Id() < 0, "Failed to open " + file_name + ".");

  // Files written before the format was versioned have no version attribute.
  uint64_t format_version = 0;
  OpenSnLogicalErrorIf(not H5ReadAttribute(file.Id(), "format_version", format_version),
                       file_name + " has no file format version. It was written by an earlier, "
                                   "unsupported version of OpenSn; write it again.");
  OpenSnLogicalErrorIf(format_version != SURFACE_FILE_FORMAT_VERSION,
                       file_name + " has file format version " + std::to_string(format_version) +
                         ", but this version of OpenSn reads version " +
                         std::to_string(SURFACE_FILE_FORMAT_VERSION) + ".");

  // Every attribute below is written by the current WriteSurfaceAngularFluxes. Files without them
  // were written by an unsupported version of OpenSn.
  uint64_t num_groupsets = 0;
  OpenSnLogicalErrorIf(not H5ReadAttribute(file.Id(), "num_groupsets", num_groupsets) or
                         num_groupsets == 0,
                       "Failed to read a positive number of groupsets from " + file_name + ".");
  uint64_t num_partitions = 0;
  OpenSnLogicalErrorIf(not H5ReadAttribute(file.Id(), "num_partitions", num_partitions) or
                         num_partitions == 0,
                       "Failed to read a positive number of partitions from " + file_name +
                         ". The file was written by an unsupported version of OpenSn.");
  OpenSnLogicalErrorIf(partition >= num_partitions,
                       file_name + " records a set of " + std::to_string(num_partitions) +
                         " files, so it cannot be partition " + std::to_string(partition) +
                         " of that set.");
  uint64_t file_set_id = 0;
  OpenSnLogicalErrorIf(not H5ReadAttribute(file.Id(), "file_set_id", file_set_id),
                       "Failed to read the file-set identifier from " + file_name +
                         ". The file was written by an unsupported version of OpenSn.");
  bool file_adjoint = false;
  OpenSnLogicalErrorIf(not H5ReadAttribute(file.Id(), "adjoint", file_adjoint),
                       "Failed to read the adjoint flag from " + file_name +
                         ". The file was written by an unsupported version of OpenSn.");
  // Responses pair forward and adjoint data by direction, which requires physically oriented
  // adjoint data. Files written before the orientation was recorded hold only such data.
  if (H5Aexists(file.Id(), "adjoint_orientation") > 0)
  {
    unsigned int file_orientation = 0;
    OpenSnLogicalErrorIf(not H5ReadAttribute(file.Id(), "adjoint_orientation", file_orientation),
                         "Failed to read the adjoint orientation from " + file_name + ".");
    const auto expected =
      file_adjoint ? AdjointFluxOrientation::PHYSICAL : AdjointFluxOrientation::UNSPECIFIED;
    OpenSnLogicalErrorIf(file_orientation != static_cast<unsigned int>(expected),
                         "The adjoint orientation in " + file_name +
                           " is not the physical orientation that surface responses require.");
  }
  std::array<double, 3> centroid_origin{};
  for (size_t d = 0; d < 3; ++d)
    OpenSnLogicalErrorIf(
      not H5ReadAttribute(file.Id(), "centroid_origin_" + std::to_string(d), centroid_origin[d]),
      "Failed to read the centroid origin from " + file_name + ".");
  double centroid_spacing = 0.0;
  OpenSnLogicalErrorIf(not H5ReadAttribute(file.Id(), "centroid_spacing", centroid_spacing),
                       "Failed to read the centroid spacing from " + file_name + ".");
  OpenSnLogicalErrorIf(not(centroid_spacing > 0.0) or not std::isfinite(centroid_spacing),
                       "Invalid centroid spacing in " + file_name + ".");

  // Read one groupset at a time so a corrupt count fails at the first missing attribute rather
  // than in an allocation.
  std::vector<uint64_t> num_gs_dirs;
  std::vector<uint64_t> num_gs_groups;
  std::vector<uint64_t> gs_first_groups;
  for (uint64_t gs = 0; gs < num_groupsets; ++gs)
  {
    const std::string group_name = "groupset_" + std::to_string(gs);
    const auto group_context = std::string(group_name).append(" in ").append(file_name);
    uint64_t num_dirs = 0;
    uint64_t num_groups = 0;
    OpenSnLogicalErrorIf(not H5ReadAttribute(file.Id(), group_name + "/num_directions", num_dirs) or
                           num_dirs == 0,
                         "Failed to read a positive direction count for " + group_context + ".");
    OpenSnLogicalErrorIf(not H5ReadAttribute(file.Id(), group_name + "/num_groups", num_groups) or
                           num_groups == 0,
                         "Failed to read a positive group count for " + group_context + ".");
    uint64_t first_group = 0;
    OpenSnLogicalErrorIf(not H5ReadAttribute(file.Id(), group_name + "/first_group", first_group),
                         "Failed to read the first group for " + group_context + ".");
    num_gs_dirs.push_back(num_dirs);
    num_gs_groups.push_back(num_groups);
    gs_first_groups.push_back(first_group);
  }

  // Whether each stored tag is one side of an interior surface or a boundary.
  // ex; interior_of("inter_x_u") = true, interior_of("xmax") = false
  std::map<std::string, bool> interior_of;
  const auto IsStoredTag = [&](const std::string& tag)
  {
    if (interior_of.count(tag) > 0)
      return true;
    if (not H5Has(file.Id(), "mesh/" + tag))
      return false;
    bool interior = false;
    OpenSnLogicalErrorIf(
      not H5ReadAttribute<bool>(file.Id(), "mesh/" + tag + "/interior", interior),
      "Failed to read the surface kind of " + tag + " in " + file_name + ".");
    // Interior tags are generated as <name>_u and <name>_d.
    OpenSnLogicalErrorIf(
      interior and (tag.size() <= 2 or not(tag.ends_with("_u") or tag.ends_with("_d"))),
      "Interior surface tag " + tag + " in " + file_name + " does not end in _u or _d.");
    interior_of[tag] = interior;
    return true;
  };

  // Resolve each requested name to stored tags: the tag itself, or else both sides `<name>_u` and
  // `<name>_d` of an interior surface.
  std::vector<std::string> tags;
  for (const auto& name : surfaces)
  {
    if (IsStoredTag(name))
    {
      tags.push_back(name);
      continue;
    }
    const auto tag_u = name + "_u";
    const auto tag_d = name + "_d";
    OpenSnLogicalErrorIf(not IsStoredTag(tag_u) or not IsStoredTag(tag_d) or
                           not interior_of.at(tag_u) or not interior_of.at(tag_d),
                         std::string("Surface ")
                           .append(name)
                           .append(" was not found in ")
                           .append(file_name)
                           .append(", neither as a tag nor as the interior surface tags ")
                           .append(tag_u)
                           .append(" and ")
                           .append(tag_d)
                           .append("."));
    tags.push_back(tag_u);
    tags.push_back(tag_d);
  }
  OpenSnInvalidArgumentIf(std::set<std::string>(tags.begin(), tags.end()).size() != tags.size(),
                          "The requested surfaces of " + file_name + " resolve to duplicate tags.");

  // Check every dataset size before reading any data.
  const auto CheckSize = [&](const std::string& name, const uint64_t expected)
  {
    uint64_t size = 0;
    OpenSnLogicalErrorIf(not H5GetDataset1DSize(file.Id(), name, size) or size != expected,
                         std::string("Dataset ")
                           .append(name)
                           .append(" in ")
                           .append(file_name)
                           .append(" has an inconsistent size."));
  };
  // The writer stores finite values. A non-finite cosine would silently drop its direction from a
  // surface response, and a non-finite flux or weight would poison it.
  const auto CheckFinite = [&](const std::vector<double>& values, const std::string& context)
  {
    OpenSnLogicalErrorIf(not std::all_of(values.begin(),
                                         values.end(),
                                         [](const double value) { return std::isfinite(value); }),
                         "Non-finite surface data in " + context + ".");
  };

  // The quadrature of each groupset, shared by all tags.
  std::vector<std::vector<double>> gs_omegas(num_groupsets), gs_weights(num_groupsets);
  for (uint64_t gs = 0; gs < num_groupsets; ++gs)
  {
    const std::string group_name = "groupset_" + std::to_string(gs);
    const auto group_context = std::string(group_name).append(" in ").append(file_name);
    CheckSize(group_name + "/omega", CheckedMultiply(num_gs_dirs[gs], 3, group_context));
    CheckSize(group_name + "/weights", num_gs_dirs[gs]);
    OpenSnLogicalErrorIf(
      not H5ReadDataset1D<double>(file.Id(), group_name + "/omega", gs_omegas[gs]) or
        not H5ReadDataset1D<double>(file.Id(), group_name + "/weights", gs_weights[gs]),
      "Failed to read the quadrature of " + group_context + ".");
    CheckFinite(gs_omegas[gs], group_context);
    CheckFinite(gs_weights[gs], group_context);
  }

  std::vector<SurfaceAngularFlux> surf_fluxes(num_groupsets * tags.size());
  for (size_t s = 0; s < tags.size(); ++s)
  {
    const auto& surface = tags[s];
    const auto context = std::string(surface).append(" in ").append(file_name);
    const std::string mesh_tag = "mesh/" + surface;

    // The surface mesh is shared by all groupsets.
    auto surf_map = std::make_shared<SurfaceMap>();
    OpenSnLogicalErrorIf(
      not H5ReadDataset1D<uint64_t>(file.Id(), mesh_tag + "/cell_ids", surf_map->cell_ids) or
        not H5ReadDataset1D<uint64_t>(
          file.Id(), mesh_tag + "/num_face_nodes", surf_map->num_face_nodes) or
        surf_map->cell_ids.size() != surf_map->num_face_nodes.size(),
      "Failed to read consistent face metadata for " + context + ".");
    const auto num_faces = static_cast<uint64_t>(surf_map->cell_ids.size());

    // Node and mass-matrix totals, checked for overflow. An oversized face-node count makes the
    // node total disagree with the coordinate datasets checked below.
    uint64_t num_nodes = 0;
    uint64_t mass_size = 0;
    for (const auto n : surf_map->num_face_nodes)
    {
      OpenSnLogicalErrorIf(n == 0, "Encountered a surface face without nodes for " + context + ".");
      const auto n_sq = CheckedMultiply(n, n, context);
      OpenSnLogicalErrorIf(num_nodes > std::numeric_limits<uint64_t>::max() - n or
                             mass_size > std::numeric_limits<uint64_t>::max() - n_sq,
                           "Size overflow for " + context + ".");
      num_nodes += n;
      mass_size += n_sq;
    }

    for (const auto* dataset : {"/nodes_x", "/nodes_y", "/nodes_z", "/fe_shape"})
      CheckSize(mesh_tag + dataset, num_nodes);
    CheckSize(mesh_tag + "/normals", CheckedMultiply(num_faces, 3, context));
    CheckSize(mesh_tag + "/M_ij", mass_size);
    for (uint64_t gs = 0; gs < num_groupsets; ++gs)
    {
      const std::string surf_group = "groupset_" + std::to_string(gs) + "/" + surface;
      const auto num_values = CheckedMultiply(
        CheckedMultiply(num_nodes, num_gs_dirs[gs], context), num_gs_groups[gs], context);
      CheckSize(surf_group + "/surf_flux", num_values);
      if (not interior_of.at(surface))
        CheckSize(surf_group + "/upwind_flux", num_values);
    }

    OpenSnLogicalErrorIf(
      not H5ReadDataset1D<double>(file.Id(), mesh_tag + "/nodes_x", surf_map->nodes_x) or
        not H5ReadDataset1D<double>(file.Id(), mesh_tag + "/nodes_y", surf_map->nodes_y) or
        not H5ReadDataset1D<double>(file.Id(), mesh_tag + "/nodes_z", surf_map->nodes_z) or
        not H5ReadDataset1D<double>(file.Id(), mesh_tag + "/normals", surf_map->normals) or
        not H5ReadDataset1D<double>(file.Id(), mesh_tag + "/fe_shape", surf_map->fe_shape) or
        not H5ReadDataset1D<double>(file.Id(), mesh_tag + "/M_ij", surf_map->mass_matrix),
      "Failed to read the face geometry of " + context + ".");
    for (const auto* values : {&surf_map->normals, &surf_map->fe_shape, &surf_map->mass_matrix})
      CheckFinite(*values, context);

    // Key each face by its centroid.
    surf_map->centroid_origin = centroid_origin;
    surf_map->centroid_spacing = centroid_spacing;
    KeySurfaceFaces(*surf_map, context);
    const std::shared_ptr<const SurfaceMap> shared_map = std::move(surf_map);

    for (uint64_t gs = 0; gs < num_groupsets; ++gs)
    {
      const std::string surf_group = "groupset_" + std::to_string(gs) + "/" + surface;
      const auto group_context = std::string(surf_group).append(" in ").append(file_name);

      SurfaceData surf_data;
      surf_data.omega = gs_omegas[gs];
      surf_data.weights = gs_weights[gs];
      OpenSnLogicalErrorIf(
        not H5ReadDataset1D<double>(file.Id(), surf_group + "/surf_flux", surf_data.psi) or
          (not interior_of.at(surface) and not H5ReadDataset1D<double>(file.Id(),
                                                                       surf_group + "/upwind_flux",
                                                                       surf_data.upwind_psi)),
        "Failed to read the surface angular-flux data of " + group_context + ".");
      CheckFinite(surf_data.psi, group_context);
      CheckFinite(surf_data.upwind_psi, group_context);

      auto& surf_flux = surf_fluxes[gs * tags.size() + s];
      surf_flux.groupset_id = static_cast<int>(gs);
      surf_flux.adjoint = file_adjoint;
      surf_flux.num_partitions = num_partitions;
      surf_flux.num_directions = num_gs_dirs[gs];
      surf_flux.num_groups = num_gs_groups[gs];
      surf_flux.first_group = gs_first_groups[gs];
      surf_flux.file_set_id = file_set_id;
      surf_flux.surface_name = surface;
      surf_flux.interior = interior_of.at(surface);
      surf_flux.mapping = shared_map;
      surf_flux.data = std::move(surf_data);
    }
  }

  return surf_fluxes;
}

} // namespace opensn
