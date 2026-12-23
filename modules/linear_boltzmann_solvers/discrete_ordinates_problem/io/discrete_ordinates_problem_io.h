// SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#pragma once

#include "modules/linear_boltzmann_solvers/lbs_problem/io/lbs_problem_io.h"
#include "framework/data_types/vector3.h"
#include "hdf5.h"
#include <array>
#include <memory>
#include <cstdint>
#include <functional>
#include <map>
#include <optional>
#include <span>
#include <string>
#include <tuple>
#include <utility>
#include <vector>

namespace opensn
{

class DiscreteOrdinatesProblem;
class LogicalVolume;

struct UncollidedFluxData
{
  unsigned int num_groups = 0;
  unsigned int max_moment_order = 0;
  std::uint64_t global_cell_count = 0;
  double source_rate = 0.0;
  double outflow_rate = 0.0;
  /// True when the file holds the uncollided flux of adjoint (detector) point sources.
  bool adjoint = false;
};

/**
 * Receives the uncollided flux of every group, indexed by group, at node `node` of the local cell
 * `cell_local_id`, for flux moment `moment`. The reader calls it synchronously, moment by moment.
 * `groups` views the reader's buffer for the current moment and is valid only during the call, so
 * the visitor must copy the values it keeps.
 */
using UncollidedFluxVisitor = std::function<void(unsigned int moment,
                                                 std::uint64_t cell_local_id,
                                                 unsigned int node,
                                                 std::span<const double> groups)>;

/**
 * The surfaces of a surface angular-flux export, as passed to
 * DiscreteOrdinatesProblemIO::WriteSurfaceAngularFluxes (see there for the rules of each kind).
 * Two requests are equal when their names, axes, and coordinates are equal and their
 * logical-volume surfaces use the same logical-volume objects.
 */
struct SurfaceRequest
{
  /// Boundary names.
  std::vector<std::string> boundary_surfs;
  /// Planar surfaces, keyed by name, as an axis ("x", "y", or "z") and a coordinate.
  std::map<std::string, std::pair<std::string, double>> planar_surfs;
  /// Logical-volume surfaces, keyed by name, each the boundary of the cells inside a logical
  /// volume. Requests compare the volumes by object, so a cached selection of a volume is reused
  /// for as long as the same object is passed: a volume must not change while a selection of it is
  /// cached, and a new geometry needs a new object.
  std::map<std::string, std::shared_ptr<LogicalVolume>> logvol_surfs;
  /// Names of physical groups of the mesh file whose interior faces are exported.
  std::vector<std::string> group_surfs;

  bool operator==(const SurfaceRequest& other) const = default;
};

struct SurfaceSelection;

class DiscreteOrdinatesProblemIO
{
public:
  /**
   * Reads and checks the uncollided flux file of `do_problem`. With `visit`, also reads the flux
   * moments one moment at a time and passes the values at each local node to `visit`, so that the
   * moments are never held whole. Without it, only the sizes of the moment datasets are checked.
   * Each rank reads the file on its own, so the call is not collective.
   */
  static UncollidedFluxData ReadUncollidedFlux(const DiscreteOrdinatesProblem& do_problem,
                                               const std::string& file_name,
                                               const UncollidedFluxVisitor& visit = {});

  /**
   * Reads the discrete-ordinates part of a restart. Sets `angular_flux_replaced` to whether the
   * stored angular flux of every groupset was set from the file on every rank. Otherwise the
   * stored angular flux of every groupset is set to zero, so that it does not keep the state of an
   * earlier solve, and a transient reconstructs it from the loaded flux moments. A repartitioned
   * read also sets the lagged angular flux to zero.
   * The problem supplies the layout agreed on across all writer files. Without it, check the local
   * file.
   *
   * The angular flux and the lagged angular flux are set only after every rank has read and
   * checked all of them. A failure on any rank throws std::invalid_argument on every rank, and a
   * failure before they are set leaves them unchanged. Returns true. Collective.
   */
  static bool ReadRestartData(DiscreteOrdinatesProblem& do_problem,
                              hid_t file_id,
                              bool allow_transient_initialization_from_steady,
                              bool repartitioned,
                              bool& angular_flux_replaced,
                              std::optional<bool> layout = std::nullopt);

  static bool WriteRestartData(const DiscreteOrdinatesProblem& do_problem, hid_t file_id);

  /**
   * Write an angular flux vector to one file per rank, `<file_base><rank>.h5`.
   *
   * Each file holds the rank's local cells: their global ids, node counts, and node locations in
   * the "mesh" group, and per groupset `groupset_<id>/values`, ordered by cell, node, direction,
   * and group. The root attributes record the number of groupsets, the solution role and adjoint
   * orientation, `num_partitions` (uint64), the number of files in the set, and `file_set_id`
   * (uint64), a random identifier shared by the files of this write.
   *
   * Collective: every rank must pass the same `file_base`, `role`, and `orientation`, and either
   * every rank or no rank passes `opt_src`. Every rank checks its source before any rank replaces
   * its file, so a rejected source leaves an existing set untouched; then every rank writes its
   * file. A source of the wrong size on any rank, as when the problem does not hold its angular
   * flux, raises std::invalid_argument on every rank before any file is written. A failed write on
   * any rank raises std::runtime_error on every rank, since the set is complete only if every file
   * is. An uncollided problem without `opt_src`, or inconsistent `role` and `orientation`, raise
   * std::invalid_argument before any file is written.
   *
   * \param do_problem Discrete ordinates problem
   * \param file_base File name base
   * \param opt_src Optional angular flux source vector
   * \param role Solution role. For problem-owned data, unspecified is inferred from the problem.
   * \param orientation Adjoint orientation. For problem-owned data, unspecified is inferred.
   *
   * Each groupset records its quadrature directions and weights so that a reader can check them.
   */
  static void WriteAngularFluxes(
    DiscreteOrdinatesProblem& do_problem,
    const std::string& file_base,
    std::optional<const std::reference_wrapper<std::vector<std::vector<double>>>> opt_src =
      std::nullopt,
    FluxSolutionRole role = FluxSolutionRole::UNSPECIFIED,
    AdjointFluxOrientation orientation = AdjointFluxOrientation::UNSPECIFIED);

  /**
   * Read an angular flux vector from a set of files written by WriteAngularFluxes.
   *
   * \param do_problem Discrete ordinates problem
   * \param file_base File name base
   * \param opt_dest Optional angular flux destination vector
   * \param expected_role Required solution role, or unspecified to accept any role.
   * \param expected_orientation Required orientation of a file that records the adjoint role, or
   * unspecified to accept any. Files of other roles, and files without provenance, pass.
   *
   * The files may have been written by any number of ranks with any partitioning of the same mesh;
   * ReadCellwiseFileSet sends each cell's values to the rank that owns it, so every rank of this
   * run receives exactly its own cells. Files without `num_partitions`, written by earlier
   * versions, form a set of as many files as this run has ranks. The quadrature must match the
   * problem's: files that record `num_partitions` must record it and are checked, and older files
   * without it are read with a warning. Collective: a file that cannot be read or does not match
   * the problem, files of the set that record different write identifiers or solution provenance
   * (roles, adjoint orientations, or whether they record them), or a local cell missing from the
   * set, raises std::runtime_error on every rank, and the destination is left unchanged.
   */
  static void ReadAngularFluxes(
    DiscreteOrdinatesProblem& do_problem,
    const std::string& file_base,
    std::optional<std::reference_wrapper<std::vector<std::vector<double>>>> opt_dest = std::nullopt,
    FluxSolutionRole expected_role = FluxSolutionRole::UNSPECIFIED,
    AdjointFluxOrientation expected_orientation = AdjointFluxOrientation::UNSPECIFIED);

  /**
   * Surface Angular flux
   */
  using FaceCentroidKey = std::tuple<int64_t, int64_t, int64_t>;

  /**
   * Key a surface face by its centroid. The centroid is summed over the nodes in a canonical
   * (sorted) order, so the same face yields a bit-identical key from either side of an interior
   * surface and in every file written for the same mesh. Each component is
   * `llround((centroid - centroid_origin) / centroid_spacing)`.
   *
   * \param nodes Face node locations, in any order. Must not be empty.
   * \param centroid_origin Origin subtracted from the centroid.
   * \param centroid_spacing Key spacing. Must be positive and finite.
   * \param context Description of the face source, used in error messages.
   */
  static FaceCentroidKey MakeFaceCentroidKey(std::vector<Vector3> nodes,
                                             const std::array<double, 3>& centroid_origin,
                                             double centroid_spacing,
                                             const std::string& context);

  /**
   * Geometry and finite-element data of the faces of one surface tag, shared by all groupsets.
   *
   * Faces are stored in file order. `num_face_nodes` gives the node count n_f of each face, and the
   * node arrays (`nodes_x`, `nodes_y`, `nodes_z`, `fe_shape`) list the nodes of every face in turn.
   * `normals` holds the outward normal of each face's cell, three components per face, and
   * `mass_matrix` the n_f x n_f face mass matrix of each face in turn, row-major by face node.
   * `fe_shape` holds the face integral of each node's shape function. Face integrals include the
   * angular extent of curvilinear coordinates. All arrays are empty when the tag has no faces in
   * the file.
   */
  struct SurfaceMap
  {
    std::vector<uint64_t> cell_ids;
    std::vector<uint64_t> num_face_nodes;
    /// Origin subtracted from face centroids
    std::array<double, 3> centroid_origin = {0.0, 0.0, 0.0};
    /// Spacing used to key faces by centroid: 1e-9 times the global mesh extent.
    double centroid_spacing = 1.0e-9;
    /**
     * Surface face index keyed by the face centroid, with centroid_origin subtracted from each
     * coordinate before division by centroid_spacing and rounding to the nearest integer. The
     * same face yields the same key from either side of an interior surface and in every file
     * written for the same mesh.
     */
    std::map<FaceCentroidKey, uint64_t> cell_map;
    std::vector<double> nodes_x;
    std::vector<double> nodes_y;
    std::vector<double> nodes_z;
    std::vector<double> normals;
    std::vector<double> fe_shape;
    std::vector<double> mass_matrix;
  };

  /**
   * Angular-flux data of one surface tag and groupset.
   *
   * `omega` holds the groupset's direction vectors, three components per direction, and `weights`
   * its quadrature weights. The cosine of direction d with the normal of face f is
   * `omega_d . normal_f`.
   *
   * `psi` holds the face-node values of the problem's stored angular flux on the cell that owns the
   * face, ordered by face node (as in SurfaceMap), direction, and group: the value of node k,
   * direction d, and group g is `psi[(k * num_directions + d) * num_groups + g]`. The two sides of
   * an interior surface are stored under separate tags. For an adjoint problem the writer requires
   * the physical orientation that an adjoint solve leaves, so the stored angular flux is the
   * adjoint flux for the listed direction and forward and adjoint data with the same indices refer
   * to the same direction.
   *
   * `upwind_psi`, read for boundary tags only and laid out like `psi`, holds the face value upwind
   * of each direction along the direction the data transport in (`Omega_d` for forward data,
   * `-Omega_d` for adjoint data): the cell value of `psi` for a direction that leaves the domain
   * and the boundary-condition value the solve used for one that enters it (0 for vacuum, the
   * incoming flux for isotropic and arbitrary boundaries, the reflected final-iterate angular flux
   * for reflecting boundaries), as recorded by DiscreteOrdinatesProblem::RecordBoundaryInflow. It
   * is empty for interior tags. After a time step with theta < 1 that record is not at the time of
   * the stored angular flux, so the writer accepts only vacuum boundary tags then.
   */
  struct SurfaceData
  {
    std::vector<double> omega;
    std::vector<double> weights;
    std::vector<double> psi;
    std::vector<double> upwind_psi;
  };

  struct SurfaceAngularFlux
  {
    int groupset_id = 0;
    /// True when the data were written from an adjoint problem.
    bool adjoint = false;
    /// Number of files in the file set, one per writing rank.
    uint64_t num_partitions = 0;
    /// Random identifier shared by the files written by one WriteSurfaceAngularFluxes call.
    uint64_t file_set_id = 0;
    /// Direction and group counts of the groupset, also set when the surface has no local faces.
    uint64_t num_directions = 0;
    uint64_t num_groups = 0;
    /// First group of the groupset.
    uint64_t first_group = 0;
    std::string surface_name;
    /**
     * True when the tag is one side, `<name>_u` or `<name>_d`, of an interior surface; false for a
     * boundary, whatever its name.
     */
    bool interior = false;
    /// Face geometry of the tag, shared by the entries of every groupset of the tag.
    std::shared_ptr<const SurfaceMap> mapping;
    SurfaceData data;
  };

  /**
   * Version of the surface angular flux file format, stored in the `format_version` attribute of
   * every file. Increase it whenever the stored attributes or datasets change.
   */
  static constexpr uint64_t SURFACE_FILE_FORMAT_VERSION = 1;

  /**
   * Write surface angular flux vector(s) to a file.
   *
   * \param do_problem Discrete ordinates problem
   * \param file_base File name base
   * \param boundary_surfs Boundary surface names
   * \param planar_surfs Planar surfaces, keyed by name, as an axis ("x", "y", or
   * "z") and a coordinate. Each surface must lie inside the mesh, on cell faces (it must not cut
   * through a cell), must match at least one cell face, must not coincide with an exterior
   * boundary, and must not share a plane with another requested surface. Each surface is written
   * with an `_u` tag for face normals aligned with the positive specified axis and a `_d` tag for
   * the opposite orientation. Surfaces of every kind follow the same naming rules: the name must be
   * nonempty, and neither the name nor its tags may equal a requested boundary or surface name or
   * another surface's tag. Each tag's `mesh/<tag>` group records in its `interior` attribute
   * whether the tag is one side of an interior surface or a boundary, so boundaries may have any
   * name.
   * \param logvol_surfs Logical-volume surfaces, keyed by name, each given by a logical volume. A
   * logical-volume surface is the boundary between the cells whose centroids lie inside the volume
   * and the cells whose centroids do not, which is the cell test SetBlockIDFromLogicalVolume uses.
   * A volume that cuts through cells therefore selects the cell faces that enclose the selected
   * cells. Each face of the surface is written twice, like a planar surface: under `<name>_u`
   * from the inside cell, whose outward normal points out of the volume, and under `<name>_d` from
   * the outside cell. Where the volume reaches an exterior boundary, the boundary faces of inside
   * cells have no outside cell and are not written, so the surface is open there; a warning gives
   * the number of omitted faces. A surface response along such a surface omits the boundary part,
   * which contributes nothing where the boundary is vacuum, or reflecting, in both the forward and
   * adjoint problems, but can be nonzero where a boundary source prescribes an incoming flux.
   * Nested volumes count as inside, and a volume with a hole gives an outer and an inner part under
   * one name. A logical-volume surface must match at least one interior cell face and must not
   * share a face with another logical-volume, group, or planar surface. Its name follows the
   * naming rules of planar surfaces.
   * \param group_surfs Names of physical groups of the mesh file, of dimension one less
   * than the mesh, whose faces inside the mesh are exported (Mesh::GetInteriorFaceTags). The
   * group need not be closed. Each face is written twice: under `<name>_u` from the cell whose
   * outward normal points along the face's reference normal, and under `<name>_d` from the other
   * cell. The reference normal comes from the vertex order of the group's mesh-file element: in 2D
   * the tangent v1 - v0 rotated clockwise, and in 3D (v1 - v0) x (v2 - v0); for a 2D loop
   * traversed counterclockwise it points out of the loop. A face can belong to several groups, in
   * MSH 2.2 and 4.1 files alike. A group must have at least one face inside the mesh (faces on the
   * exterior boundary are exported with boundary_surfs instead), must not share a face with another
   * requested surface, so groups that share faces are written in separate calls, and follows the
   * naming rules of planar surfaces. Only meshes set up by a mesh generator's Execute from a file
   * keep the groups; DistributedMeshGenerator and SplitFileMeshGenerator do not.
   *
   * Collective over all ranks. Boundary and planar surface requests may differ by rank, but each
   * file contains only its rank's tags, and DistributeSurfaceAngularFluxes requires every requested
   * tag in every file of a set. Logical-volume and group surface requests must be the same on every
   * rank, as they are when every rank runs the same input; this is not checked. Plane-matching
   * tolerances are relative to the global mesh extent. Each rank writes
   * `<file_base><rank>.h5`, which records the file format version (`format_version`, see
   * SURFACE_FILE_FORMAT_VERSION), whether the problem is in adjoint mode, the number of files
   * written (`num_partitions`), and an identifier shared by the files of the set (`file_set_id`).
   * Each groupset records its first group. Boundary tags also store the upwind face values
   * (`upwind_flux`; see SurfaceData), taken from the problem's boundary conditions for the
   * directions that enter the domain.
   *
   * Requires `options.save_angular_flux=true`. An adjoint problem must hold its solution in the
   * physical orientation (`IsAdjointSolutionReoriented()`), which an adjoint steady-state or
   * k-eigenvalue solve leaves. Restart data are loaded in the internal sweep orientation, so an
   * adjoint solver must be executed after a restart read. The stored angular flux must not mix two
   * time levels on any rank (DiscreteOrdinatesProblem::IsAngularFluxMixed()), as a time step that
   * failed after its sweeps began to overwrite it leaves it. Throws `std::invalid_argument`
   * otherwise.
   *
   * The data are those GetSurfaceAngularFluxes returns for the same surfaces, so a write reuses
   * the problem's cached surface selection.
   */
  static void WriteSurfaceAngularFluxes(
    DiscreteOrdinatesProblem& do_problem,
    const std::string& file_base,
    const std::vector<std::string>& boundary_surfs,
    const std::map<std::string, std::pair<std::string, double>>& planar_surfs,
    const std::map<std::string, std::shared_ptr<LogicalVolume>>& logvol_surfs = {},
    const std::vector<std::string>& group_surfs = {});

  /**
   * Check `request` against the mesh and select its faces on this rank, with their geometry and
   * finite-element data. The rules, errors, and tags are those of WriteSurfaceAngularFluxes. The
   * selection depends only on the mesh and the spatial discretization, not on the solution.
   *
   * Collective over all ranks. Throws `std::invalid_argument` on every rank for an invalid request
   * and `std::logic_error` when no rank requests a surface or two faces of a tag on a rank have
   * the same centroid key.
   */
  static std::shared_ptr<const SurfaceSelection>
  SelectSurfaces(const DiscreteOrdinatesProblem& do_problem, const SurfaceRequest& request);

  /**
   * Return this rank's surface angular fluxes of the problem's stored solution on the faces of
   * `selection`, one entry per groupset and tag, groupset-major, with tags in the order of
   * `selection.tags`. The entries hold the values WriteSurfaceAngularFluxes writes and
   * ReadSurfaceAngularFluxes returns for this rank's file, with `num_partitions` the number of
   * ranks and `file_set_id` 0. Their `mapping` is shared with `selection`.
   *
   * Not collective. Throws `std::invalid_argument` if the stored solution cannot be exported (see
   * WriteSurfaceAngularFluxes); the conditions are the same on every rank, except that a mixed
   * angular flux is rejected on the ranks that hold one. It does not check that
   * the recorded boundary values are at the time of the angular flux, which depends on the
   * boundaries each rank requests: GetSurfaceAngularFluxes and WriteSurfaceAngularFluxes check
   * that collectively.
   */
  static std::vector<SurfaceAngularFlux>
  ExtractSurfaceAngularFluxes(const DiscreteOrdinatesProblem& do_problem,
                              const SurfaceSelection& selection);

  /**
   * Return this rank's surface angular fluxes of the problem's stored solution on the surfaces of
   * `request`, as ExtractSurfaceAngularFluxes does, without writing a file.
   *
   * The selection of a request is cached on the problem and reused by later calls with an equal
   * request (see SurfaceRequest) until the problem rebuilds its runtime objects, which setters such
   * as SetBlockID2XSMap do, so only the first call checks the surfaces against the mesh. Every call
   * extracts the current angular flux. Collective over all ranks: if any rank has no cached
   * selection for its request, every rank selects its surfaces again. Logical-volume and group
   * requests must be the same on every rank, which is not checked (see WriteSurfaceAngularFluxes).
   * Throws as SelectSurfaces and ExtractSurfaceAngularFluxes do.
   */
  static std::vector<SurfaceAngularFlux>
  GetSurfaceAngularFluxes(DiscreteOrdinatesProblem& do_problem, const SurfaceRequest& request);

  /**
   * Read surface angular fluxes from one file of a file set.
   *
   * \param file_base File name base
   * \param partition File index; the file `<file_base><partition>.h5` is read.
   * \param surfaces Surface names to read. Must be non-empty. A name that is a stored tag reads
   * that tag: a boundary name, or one side of an interior surface. `_u` holds the faces whose
   * outward normal is the positive axis of a planar surface, points out of the volume of a
   * logical-volume surface, or points along the reference normal of the mesh-file element of a
   * group surface; `_d` holds the opposite side. Any other name must be an interior surface whose
   * tags `<name>_u` and `<name>_d` both exist and are recorded as interior; both are read, `_u`
   * first. Each tag must be present in the file, possibly without faces, and the names must not
   * resolve to the same tag twice.
   *
   * Returns one entry per groupset and resolved tag, groupset-major, with `surface_name` set to
   * the tag. The file must have format version SURFACE_FILE_FORMAT_VERSION and carry every
   * attribute written by the current WriteSurfaceAngularFluxes, including `num_partitions`, which
   * must exceed `partition`. Every dataset size is checked against the face-node counts before data
   * are read, the data must be finite, and face centroid keys must be unique within each surface.
   * The data are not checked against a problem, so any rank can read any file of a set, whatever
   * number of ranks or partitioning wrote it. Not collective. Throws `std::invalid_argument` for an
   * empty `surfaces` and `std::logic_error` for a missing, malformed, or inconsistent file.
   */
  static std::vector<SurfaceAngularFlux> ReadSurfaceAngularFluxes(
    const std::string& file_base, uint64_t partition, const std::vector<std::string>& surfaces);
};

/**
 * The faces of a SurfaceRequest on one rank, made by DiscreteOrdinatesProblemIO::SelectSurfaces.
 * It holds the geometry of each tag and, for each face, the cell nodes whose angular flux is
 * exported, so the angular flux of any later solution on the same discretization can be extracted
 * without checking the surfaces again.
 */
struct SurfaceSelection
{
  /// A selected face of a local cell.
  struct Face
  {
    std::uint32_t cell_local_id = 0;
    unsigned int face_index = 0;
    /// Boundary ID of a boundary face; unset for a face of an interior tag.
    std::optional<uint64_t> boundary_id;
    /// Index of the face's tag in `tags`.
    std::size_t tag = 0;
    /// Outward normal of the face of the cell.
    Vector3 normal;
    /// Cell node index of each face node, in face-node order.
    std::vector<std::size_t> node_indices;
  };

  SurfaceRequest request;
  /// Every tag of the request, sorted, including tags without faces on this rank.
  std::vector<std::string> tags;
  /// Per tag, whether it is one side of an interior surface rather than a boundary.
  std::vector<bool> interior;
  /// Origin subtracted from face centroids: the minimum corner of the global mesh bounding box.
  std::array<double, 3> centroid_origin = {0.0, 0.0, 0.0};
  /// Face centroid key spacing: 1e-9 times the global mesh extent.
  double centroid_spacing = 1.0e-9;
  /// Selected faces, ordered by local cell and face; each tag's faces appear in its map's order.
  std::vector<Face> faces;
  /// Per tag, the geometry of its faces on this rank, including the centroid keys.
  std::vector<std::shared_ptr<const DiscreteOrdinatesProblemIO::SurfaceMap>> maps;
};

} // namespace opensn
