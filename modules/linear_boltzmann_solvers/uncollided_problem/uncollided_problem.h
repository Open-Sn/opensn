// SPDX-FileCopyrightText: 2025 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#pragma once

#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep/sweep.h"
#include "modules/linear_boltzmann_solvers/lbs_problem/lbs_problem.h"
#include "framework/mesh/mesh/mesh.h"
#include "framework/mesh/logical_volume/logical_volume.h"
#include "framework/mesh/raytrace/material_hull.h"
#include "framework/mesh/raytrace/direction_grid_tracer.h"
#include "framework/mesh/raytrace/mesh_segment_tracer.h"
#include "framework/mesh/raytrace/hull_segment_tracer.h"
#include "framework/mesh/mesh/cell.h"
#include "framework/data_types/dense_matrix.h"
#include "framework/data_types/vector.h"
#include "framework/data_types/vector3.h"
#include "hdf5.h"
#include <algorithm>
#include <array>
#include <atomic>
#include <cmath>
#include <memory>
#include <mutex>
#include <optional>
#include <string>
#include <thread>
#include <unordered_map>

namespace opensn
{

class UncollidedSolver;

struct UncollidedMatrices
{
  DenseMatrix<double> intV_shapeJ_omega_gradshapeI;
  std::vector<DenseMatrix<double>> intS_omega_n_shapeI_shapeJ;
};

class UncollidedProblem : public LBSProblem
{
public:
  ~UncollidedProblem() override;

  void ClearBoundarySources() override {}

  /// Generation steps run by UncollidedSolver: locate the point sources, add their images in the
  /// reflecting planes, and compute and write the uncollided flux moments.
  void BuildSourcePoints();
  void AddReflectedSourcePoints();
  /// @p diagnostics_file_name, when not empty, names a second HDF5 file that receives, for each
  /// physical source s, the global ids of the ray-traced cells ("cell ids s"), their scale
  /// factors and relative balance residuals after the conservation correction ("alpha s" and
  /// "balance residual s", indexed [cell * num_groups + group] in the order of the cell ids),
  /// and the same residuals for the swept cells ("bulk cell ids s", "bulk balance residual s").
  /// These per-source datasets exist only with the conservation correction: with
  /// conservation_correction = false the file holds the attributes alone. A reader checks the
  /// attribute "conservation correction" (1 or 0) before it opens them; the attributes
  /// "num groups" and "num sources" give the sizes.
  void Execute(const std::string& file_name,
               unsigned int progress_interval,
               const std::string& diagnostics_file_name = "");

protected:
  /// Factory-only constructor.
  explicit UncollidedProblem(const InputParameters& params);

  /// Uncollided-generation rules.
  void CheckConfigurationErrors(std::vector<std::string>& errors) const override;

  /// True when a point source lies on a boundary face of one of its cells. Collective.
  bool IsOnDomainBoundary(const PointSource& point_source) const;

  struct ReflectionPlane
  {
    std::uint64_t boundary_id = 0;
    Vector3 normal;
    double offset = 0.0;
    /// Shortest edge of the faces of the boundary, which scales the on-plane tolerance.
    double min_edge = 0.0;
  };

  struct SourcePoint
  {
    struct Subscriber
    {
      std::uint32_t cell_local_id = 0;
      double volume_weight = 1.0;
    };

    Vector3 location;
    std::vector<double> strength;
    std::vector<Subscriber> subscribers;
    std::shared_ptr<LogicalVolume> near_source_logvol;
    std::vector<ReflectionPlane> reflection_planes;
    /// Material-hull ray tracer only: the hull material at the source, and the sorted hull
    /// triangles that a path ending at the source ignores. For an image source, the material is
    /// that of its physical source, where its path ends.
    std::uint32_t hull_material = 0;
    std::vector<std::uint32_t> hull_excluded_triangles;
    /// Material-hull ray tracer with reflecting boundaries only: the sorted triangles of the
    /// unfolded hull at the physical source, which the paths to it and to its images ignore.
    std::vector<std::uint32_t> unfolded_excluded_triangles;
    /// Bit p is set when reflection_planes_[p] contains the physical source. Such a plane has no
    /// image across it: the image coincides with the source, whose strength is that of the whole
    /// source, and the source emits domain_fraction = 2^-k of it into the domain, with k the
    /// number of bits set. Images keep the values of their physical source.
    std::uint32_t on_plane_mask = 0;
    double domain_fraction = 1.0;
    /// Index in source_points_ of the physical source (its own index for a physical source).
    size_t physical_source_index = 0;
  };

  /// How the optical depth between a point and a source is computed.
  enum class RayTracerType
  {
    /// Walk from cell to cell along the path.
    CELL_WALK,
    /// Intersect the path with the material hull of the mesh.
    MATERIAL_HULL
  };

  /// How the material-hull ray tracer searches the hull for the triangles a path can cross.
  enum class HullSearch
  {
    /// Every path searches the hierarchy of the tracer.
    SEGMENT,
    /// The hierarchy is searched once for the paths from a cell to a source.
    CELL_SHAFT,
    /// The triangles are binned by direction seen from the source, and a path tests those of
    /// its direction.
    SOURCE_DIRECTIONS
  };

  /// The search that a value of hull_tracer_search stands for. "auto" depends on the method:
  /// SOURCE_DIRECTIONS when every cell is ray traced ("ray_trace"), SEGMENT otherwise.
  static HullSearch ResolveHullSearch(const std::string& search, const std::string& method);

  enum class CellRegion
  {
    NEAR_SOURCE,
    BULK
  };

  struct Moment
  {
    unsigned int ell;
    int m;
  };

  void PrintSimHeader() override;

  void InitializeSpatialDiscretization() override;

  static Vector3 ComputeOmega(const Vector3& point0, const Vector3& point1)
  {
    double norm = (point1 - point0).Norm();
    return norm == 0. ? Vector3(0., 0., 0.) : (point1 - point0).Normalized();
  }

  void BuildSweepOrdering(const SourcePoint& source_point);

  /// Returns the planes of the reflecting boundaries and appends an error for each invalid
  /// boundary condition.
  std::vector<ReflectionPlane> ComputeReflectionPlanes(std::vector<std::string>& errors) const;

  /**
   * Signed distance from @p point to @p plane, and whether the point lies on the plane, to the
   * tolerance used for every on-plane decision about a point source. The tolerance, 1e-12 times
   * the shortest edge of the faces of the plane, is that of SubtendedAngleFraction for a face
   * that contains the point, 1e-12 times the longest edge of a side triangle of the face, or
   * smaller. A point on the plane is therefore also on the face of its cell for the solid-angle
   * calculation, which then gives the half of the directions on the domain side. The tolerance
   * does not grow with the distance of the plane from the origin: a point within round-off of an
   * oblique plane far from the origin is not on it, and the placement check rejects it.
   */
  static double PlaneDistance(const ReflectionPlane& plane, const Vector3& point)
  {
    return plane.normal.Dot(point) - plane.offset;
  }
  static bool IsOnPlane(const ReflectionPlane& plane, const Vector3& point)
  {
    return std::abs(PlaneDistance(plane, point)) <= 1.0e-12 * plane.min_edge;
  }

  /// Stores the reflection planes once the configuration has been validated.
  void BuildRuntimeData() override;

  /// Ray-traced data of a near-source cell, before its conservation correction.
  struct RawNearSourceCell
  {
    /// Leakage through each face, indexed [face][group]. Tracing fills the outgoing faces; the
    /// conservation pass scales them and copies the leakage of the upwind cell to the incoming
    /// faces.
    std::vector<std::vector<double>> leakage;
    /// Flux at the cell nodes, indexed [group](node).
    std::vector<Vector<double>> phi;
    /// Upwind face terms of the bulk cells next to this cell, by bulk degree of freedom and then
    /// by group.
    std::unordered_map<size_t, std::vector<double>> bulk_rhs;
    /// For each face towards the bulk region, the share of a uniform face flux that goes to each
    /// bulk degree of freedom.
    std::vector<std::vector<std::pair<size_t, double>>> bulk_face_rhs_weights;
    bool is_source_cell = false;
    bool is_exact_neighbor = false;
    /// True when the cell was integrated exactly over direction.
    bool integrated_exactly = false;
  };

  /// Totals of the conservation correction over the ray-traced cells of a source.
  struct ConservationSummary
  {
    /// Cells, and cell-group pairs, corrected by more than 1%.
    size_t mismatched_cell_count = 0;
    size_t mismatched_cell_group_count = 0;
    /// Uncorrected removal of the pairs corrected by more than 1%, and that removal weighted by
    /// the relative correction.
    double original_outgoing_sum = 0.0;
    double outgoing_change_sum = 0.0;
    double max_relative_outgoing_change = 0.0;

    /// Number of cells corrected.
    size_t num_cells = 0;
    /// Smallest and largest scale factor over the cells and groups.
    double min_alpha = std::numeric_limits<double>::max();
    double max_alpha = 0.0;
    /// Upper bounds of the bands of |alpha - 1| in which the cell-group pairs are counted. A
    /// factor far from one marks a cell whose flux the quadratures do not resolve, such as a cell
    /// cut by the shadow of a material edge.
    static constexpr std::array<double, 4> alpha_bands = {1.0e-3, 1.0e-2, 1.0e-1, 0.5};
    /// Number of cell-group pairs in each band; the last entry counts the pairs above all bands.
    std::array<size_t, 5> alpha_histogram = {0, 0, 0, 0, 0};
    /// Number of cell-group pairs whose outgoing faces share the source equally.
    size_t leakage_fallback_count = 0;
    /// Largest |inflow + source - outflow - removal| after the correction, relative to
    /// inflow + source.
    double max_balance_residual = 0.0;
    /// The pair with the largest |alpha - 1|.
    double largest_change = 0.0;
    std::uint64_t largest_change_cell = 0;
    size_t largest_change_group = 0;
    double largest_change_alpha = 1.0;
    /// When set, the global id of every cell and the scale factor and relative balance residual
    /// of every cell and group are kept, in the order in which the cells are corrected.
    bool keep_cells = false;
    std::vector<std::uint64_t> cell_ids;
    std::vector<double> cell_alphas;
    std::vector<double> cell_residuals;
  };

  /// Per-cell results of one physical source for the diagnostics file.
  struct SourceDiagnostics
  {
    std::vector<std::uint64_t> cell_ids;
    std::vector<double> alphas;
    std::vector<double> residuals;
    std::vector<std::uint64_t> bulk_cell_ids;
    std::vector<double> bulk_residuals;
  };

  /// Wall time of rank 0 in each phase of Execute, in seconds.
  struct PhaseTimings
  {
    double material_hull = 0.0;
    double sweep_ordering = 0.0;
    double ray_tracing = 0.0;
    double conservation = 0.0;
    double bulk_sweep = 0.0;
    double image_sources = 0.0;
    double volumetric_sources = 0.0;
    double moments = 0.0;
    double output = 0.0;
  };

  /// Work and time of the material-hull ray tracer, for monitoring.
  struct HullStatistics
  {
    /// Paths between a point and a source whose optical depth was computed.
    std::uint64_t paths = 0;
    HullTraceCounters counters;
    /// Time spent searching the hull for the crossings of the paths, in nanoseconds and summed
    /// over the threads. Measured only with hull_tracer_statistics.
    std::uint64_t search_time = 0;
    /// Part of the search time spent collecting candidate sets.
    std::uint64_t collection_time = 0;

    HullStatistics& operator+=(const HullStatistics& other)
    {
      paths += other.paths;
      counters += other.counters;
      search_time += other.search_time;
      collection_time += other.collection_time;
      return *this;
    }

    /// The statistics by name, in the order they are reported.
    std::array<std::pair<const char*, std::uint64_t*>, 10> Entries()
    {
      return {{{"paths", &paths},
               {"segments", &counters.segments},
               {"box tests", &counters.box_tests},
               {"triangle tests", &counters.triangle_tests},
               {"crossings", &counters.crossings},
               {"candidate sets", &counters.candidate_sets},
               {"candidate box tests", &counters.candidate_box_tests},
               {"candidate triangles", &counters.candidate_triangles},
               {"search time", &search_time},
               {"collection time", &collection_time}}};
    }
  };

  /// Candidate triangles of the paths from one cell to one source, kept by each thread.
  struct HullCandidateCache
  {
    /// The hull, cell and source the candidates are for.
    std::uint64_t hull_generation = 0;
    std::uint64_t cell_local_id = 0;
    Vector3 apex;
    /// Box that holds the cell.
    Vector3 lower;
    Vector3 upper;
    std::vector<std::uint32_t> candidates;
  };

  /**
   * Returns the candidate triangles of the paths from a cell to a physical source, collecting
   * them when the calling thread last asked for another cell or source.
   */
  const HullCandidateCache& GetHullCandidates(const Cell& cell, const SourcePoint& source_point);

  /// The statistics that the calling thread gathered since its last flush.
  static HullStatistics& ThreadHullStatistics();

  /// Adds the statistics of the calling thread to those of the problem and resets them. Each
  /// thread that traces paths calls this when it is done. Thread-safe.
  void FlushHullThreadStatistics();

  /// Adds what the statistics of the calling thread gained since @p before to those of a local
  /// cell, when the statistics of the cells are kept. A cell is traced by one thread at a time.
  void AddHullCellStatistics(size_t cell_local_id, HullStatistics before);

  /// Sums the statistics over the ranks and reports them from rank 0. When the statistics of
  /// the cells are kept, gathers them on rank 0. Collective.
  void ReportHullStatistics();

  /// Writes the diagnostics file from rank 0. Collective.
  void WriteDiagnostics(const std::string& file_name) const;

  /**
   * Conservation correction of one ray-traced cell, Eqs. (24)-(25) of Woodsford et al. (2026).
   *
   * In each group, the leakage out of the cell and the removal in it are scaled by
   * alpha = (source + inflow) / (outflow + sigma_t * integral of the projected flux), so that
   * the cell balance closes. When the denominator vanishes although the numerator does not,
   * alpha is one and the outgoing faces share the numerator equally.
   *
   * @param orientations Orientation of each face with respect to the source.
   * @param vacuum_boundary_faces True for the boundary faces that are not reflecting.
   * The vectors by group hold a contiguous range of groups, starting at @p first_group, which
   * numbers the groups in messages and in @p summary.
   *
   * @param sigma_t Total cross section of the cell, by group.
   * @param projected_integral Integral of the projected flux over the cell, by group.
   * @param source In: rate at which the point source emits into the cell, by group. Out: that
   *        rate plus the leakage into the cell.
   * @param leakage Indexed [face][group]. In: the corrected leakage of the upwind cell on the
   *        incoming faces and the ray-traced leakage on the outgoing faces. Out: the outgoing
   *        faces hold the corrected leakage.
   * @param alpha Out: scale factor to apply to the flux of the cell, by group.
   * @param leakage_fallback Out: nonzero for the groups in which the outgoing faces share the
   *        source equally.
   * @param summary Totals to which this cell is added.
   * @param out_flow Total to which the corrected leakage through the vacuum boundary faces is
   *        added.
   * @param first_group Group of the first entry of the vectors by group.
   */
  void CorrectCellBalance(std::uint64_t cell_global_id,
                          const std::vector<FaceOrientation>& orientations,
                          const std::vector<bool>& vacuum_boundary_faces,
                          const std::vector<double>& sigma_t,
                          const std::vector<double>& projected_integral,
                          std::vector<double>& source,
                          std::vector<std::vector<double>>& leakage,
                          std::vector<double>& alpha,
                          std::vector<char>& leakage_fallback,
                          ConservationSummary& summary,
                          double& out_flow,
                          size_t first_group = 0) const;

  /**
   * Ray traces the near-source region of a source and enforces conservation cell by cell.
   *
   * The cells are first traced independently, on OPENSN_NUM_THREADS threads, and then corrected
   * one after the other in sweep order. The result does not depend on the number of threads.
   */
  void RaytraceNearSourceRegion(const SourcePoint& source_point);

  /**
   * What the conservation correction of method = "ray_trace" needs from the ray-traced cells of
   * this rank, in the order of near_spls_: a few numbers per face and per cell (keys), and a few
   * per face and group and per group (values). The groups are split into contiguous ranges, one
   * for each rank that corrects them (see CorrectRayTracedCells), and values holds the numbers of
   * each range. See PackRayTracedCells.
   */
  struct PackedRayTracedCells
  {
    std::vector<std::uint64_t> keys;
    /// By rank that corrects a range of groups.
    std::vector<std::vector<double>> values;
  };

  /**
   * Appends to @p packed what the conservation correction needs from the ray-traced cells
   * near_spls_[begin] to near_spls_[begin + raw_cells.size() - 1], whose ray-traced data is
   * @p raw_cells, and stores their projected flux in destination_phi_, where
   * CorrectRayTracedCells scales it. Makes no MPI call.
   */
  void PackRayTracedCells(const SourcePoint& source_point,
                          size_t begin,
                          const std::vector<RawNearSourceCell>& raw_cells,
                          PackedRayTracedCells& packed);

  /**
   * Conservation correction of the ray-traced cells of all ranks, for method = "ray_trace".
   *
   * The correction of a cell needs the corrected leakage of the cells upwind of it, which can be
   * on other ranks, so the cells of the whole mesh are corrected one after the other, from the
   * source outward. The groups are independent: the groups are split into contiguous ranges over
   * the first min(groups, ranks) ranks, and each of these ranks receives what the cells of every
   * rank contribute in its groups, @p packed, corrects the whole mesh in its groups with
   * CorrectCellBalance and sends each rank the scale factors of its cells, which scale their flux
   * in destination_phi_. The order depends only on the mesh and the arithmetic of a group does
   * not involve the other groups, so the fluxes depend neither on the partitioning nor on the
   * number of ranks. @p packed is taken over and released once sent. Collective.
   *
   * Rank 0 adds the totals of all cells to @p summary, @p source_angle_fraction and the two
   * counts; every rank sets @p num_cells to the number of cells of all ranks; the ranks that
   * correct groups add the corrected leakage through the vacuum boundary in their groups to
   * out_flow_, which FinalizeBalance sums over the ranks.
   */
  void CorrectRayTracedCells(const SourcePoint& source_point,
                             PackedRayTracedCells&& packed,
                             ConservationSummary& summary,
                             double& source_angle_fraction,
                             size_t& exact_neighbor_count,
                             size_t& exact_neighbor_fallback_count,
                             size_t& num_cells);

  /**
   * Stores the flux of the ray-traced cells near_spls_[begin] to
   * near_spls_[begin + raw_cells.size() - 1] as it was projected, without the conservation
   * correction, and adds their ray-traced leakage through the vacuum boundary to out_flow_.
   * Adds to @p source_angle_fraction the fraction of the source emitted into these cells and to
   * @p counts the numbers of exact neighbor cells integrated exactly and not, and of cells.
   * Makes no MPI call: the totals of the ranks are summed afterwards.
   */
  void KeepRayTracedCells(const SourcePoint& source_point,
                          size_t begin,
                          const std::vector<RawNearSourceCell>& raw_cells,
                          double& source_angle_fraction,
                          std::array<std::uint64_t, 3>& counts);

  /**
   * Ray traces one near-source cell: the leakage through its outgoing faces, its flux projected
   * on the finite element basis, and the upwind face terms of its bulk neighbors, all before
   * the conservation correction. It reads nothing that the tracing or the correction of another
   * cell writes, so several threads may trace different cells.
   */
  void TraceNearSourceCell(const SourcePoint& source_point,
                           size_t c,
                           bool is_exact_neighbor,
                           RawNearSourceCell& raw);

  void ProjectReflectedImageSources(unsigned int progress_interval);

  /**
   * Sets the emission rate of each hull material from the volumetric sources and the bounding
   * sphere of the emitting cells and of their images across the reflecting planes. Collective.
   */
  void BuildVolumetricSources();

  /**
   * Uncollided angular flux at @p point, in a cell of hull material @p start_material, in the
   * direction of travel -@p toward_source, by group: the emission of the volumetric sources
   * along the ray from @p point towards @p toward_source, over @p length, attenuated to the
   * point. The emission and the total cross section are constant between hull crossings, so the
   * integral along each piece is exact. The ray is folded at the reflecting planes and stops
   * where it leaves the domain through a vacuum boundary. @p excluded_triangles are the sorted
   * hull triangles that the ray may touch without crossing (the reflecting planes, and the
   * boundary triangles at a start point on the boundary). Returns false when the crossings stay
   * inconsistent from every displaced start point; @p psi is then zero.
   */
  bool TraceVolumetricRay(const Cell& cell,
                          const Vector3& point,
                          const Vector3& toward_source,
                          double length,
                          std::uint32_t start_material,
                          const std::vector<std::uint32_t>& excluded_triangles,
                          std::vector<double>& psi);

  /**
   * Directions of travel and weights of the angular quadrature at @p point for the volumetric
   * sources, and the length of the ray to trace in each direction: the whole sphere near or
   * inside the bounding sphere of the sources, otherwise only the cone that holds it. Directions
   * whose ray misses the bounding sphere are left out.
   */
  void VolumetricDirections(const Vector3& point,
                            std::vector<Vector3>& directions,
                            std::vector<double>& weights,
                            std::vector<double>& lengths) const;

  /**
   * Adds the uncollided flux and moments of the volumetric sources to every local cell, with
   * the removal, production and outflow they bring to the balance. Not corrected for
   * conservation. Makes no MPI call.
   */
  void ProjectVolumetricSources(unsigned int progress_interval);

  /// Uncollided flux at @p qp_xyz, a point of @p cell. @p face_index is the face of the cell
  /// the point lies on, or -1 for a point inside the cell.
  std::vector<double> RaytraceLine(const Cell& cell,
                                   const Vector3& qp_xyz,
                                   const SourcePoint& source_point,
                                   int face_index = -1,
                                   double tolerance = 1.0e-12);

  /// Zero-allocation variant: writes into pre-allocated @p phi_out and reuses the three
  /// scratch vectors. All four buffers must be sized to @p num_groups_ before the first call
  /// (they are reset internally each call, so no manual clearing is needed between calls).
  /// On return, @p scratch_mfp holds the optical depth from the source to @p qp_xyz per group.
  /// The optical depth is computed by the ray tracer selected with the "ray_tracer" parameter.
  void RaytraceLineInto(const Cell& cell,
                        const Vector3& qp_xyz,
                        const SourcePoint& source_point,
                        std::vector<double>& phi_out,
                        std::vector<std::pair<size_t, double>>& scratch_segs,
                        std::vector<double>& scratch_bp,
                        std::vector<double>& scratch_mfp,
                        int face_index = -1,
                        double tolerance = 1.0e-12);

  /// Number of displaced start points tried for a path whose crossings are not consistent.
  static constexpr size_t num_start_displacements = 4;

  /**
   * Returns @p point displaced into its cell: by @p attempt times 1e-10 of @p to_centroid, the
   * vector from the point to the cell centroid, plus 1e-11 of its length in a direction that
   * differs for each attempt, 1 to num_start_displacements. A path that passes through an edge
   * within round-off, or lies in the plane of a face, has no consistent set of crossings; the
   * path from the displaced point does, and its lengths differ by about 1e-10 of the cell size.
   */
  static Vector3
  DisplaceStartPoint(const Vector3& point, const Vector3& to_centroid, size_t attempt);

  /**
   * Returns the part of the path from @p point towards a source between the fractions @p begin
   * and @p end of the unfolded path, which runs along @p unfolded_direction, folded back into
   * the domain by reflection in the planes it has crossed. For a physical source there is no
   * plane and the path is returned unchanged.
   */
  static std::pair<Vector3, Vector3> FoldSegment(const Vector3& point,
                                                 const Vector3& unfolded_direction,
                                                 double begin,
                                                 double end,
                                                 const std::vector<ReflectionPlane>& planes);

  /**
   * Optical depth between a point of a cell and a source, by walking from cell to cell with the
   * MeshSegmentTracer.
   *
   * @p breakpoints are the fractions of the unfolded path at which it crosses a reflecting
   * plane, with 0 and 1 at the ends. The path through each cell is accumulated in
   * @p scratch_segs. A path to a physical source that leaves a non-convex domain gets an infinite
   * optical depth, so the source contributes no uncollided flux at that point, and is counted in
   * rays_left_mesh_; a path to an image source that leaves the mesh is an error. Thread-safe.
   */
  void ComputeCellWalkOpticalDepth(const Cell& cell,
                                   const Vector3& qp_xyz,
                                   const SourcePoint& source_point,
                                   std::vector<std::pair<size_t, double>>& scratch_segs,
                                   const std::vector<double>& breakpoints,
                                   std::vector<double>& optical_depth,
                                   double tolerance);

  /**
   * Optical depth between a point of a cell and a source, from the lengths of the path in each
   * material. The path is intersected with the material hull only, so its cost does not grow
   * with the number of cells it crosses.
   *
   * The crossings must be consistent with the material of the cell; for a point on a face
   * (@p face_index >= 0) the material beyond the face is accepted too. When they are not, which
   * can only happen when the path passes through a hull edge or vertex within round-off, the
   * start point is displaced into the cell by about 1e-10 of its distance to the cell centroid
   * and the path is traced again.
   *
   * A path to a physical source that leaves a non-convex domain, through the exterior material
   * of the hull, gets an infinite optical depth and is counted in rays_left_mesh_, as with the
   * cell walk; a path to an image source that leaves the mesh is an error.
   *
   * The path to an image source is traced in the unfolded hull: it is the mirror image, across
   * the reflecting planes of the image, of the straight path from the mirrored point to the
   * physical source. Thread-safe.
   */
  void ComputeHullOpticalDepth(const Cell& cell,
                               const Vector3& qp_xyz,
                               const SourcePoint& source_point,
                               int face_index,
                               std::vector<double>& optical_depth);

  /// Builds the material hull, its tracer and the hull data of the source points. Collective.
  void BuildMaterialHull();

  /// Builds the direction grid of a physical source, with hull_tracer_search =
  /// "source_directions": on the hull into hull_direction_grid_, or, when unfolded is true, on
  /// the unfolded hull into unfolded_direction_grid_, for the images of the source. Not
  /// thread-safe.
  void BuildHullDirectionGrid(const SourcePoint& source_point, bool unfolded = false);

  /// Returns the mirror image of a point across each of the planes, which are mutually
  /// orthogonal, so the order does not matter.
  static Vector3 MirrorPoint(const Vector3& point, const std::vector<ReflectionPlane>& planes);

  /// Integrals of the uncollided flux of a point source over a cell.
  struct ExactCellIntegrals
  {
    /// Volume integral of the scalar flux over the cell, per group.
    std::vector<double> volume_integral;
    /// Outgoing leakage through each cell face, indexed [face][group]; zero for other faces.
    std::vector<std::vector<double>> face_leakage;
  };

  /**
   * Integrates the uncollided flux of a point source over a cell, and its leakage through each
   * outgoing face, exactly over direction.
   *
   * Every direction from the source through the cell leaves it through an outgoing face. Along
   * it the flux is S exp(-tau(r)) / (4 pi r^2), so with tau_in the optical depth from the source
   * to where the ray enters the cell and Delta the chord through the homogeneous cell, the leakage
   * integrand is S exp(-tau_in - sigma_t Delta) / (4 pi) and the volume integrand is
   * S exp(-tau_in) (1 - exp(-sigma_t Delta)) / (4 pi sigma_t). The optical depth comes from ray
   * tracing, so heterogeneous media are handled. For the cell containing the source, the ray
   * starts in the cell, so tau_in = 0 and Delta is the distance to the face.
   *
   * The directions through each PWL side triangle of each outgoing face are integrated with a
   * composite Gauss-Legendre rule in variables that keep the integrands smooth however close the
   * source is to a face, edge, or vertex, at points that lie on the face.
   *
   * Returns std::nullopt when a ray from the source could cross the cell more than once: for a
   * cell that does not contain the source, when it is not convex; and for the cell containing
   * the source, when a face is not directly visible from it. Also returns std::nullopt when the
   * source is on the inner side of a face that is not outgoing.
   */
  std::optional<ExactCellIntegrals> IntegrateCellExactly(const Cell& cell,
                                                         const SourcePoint& source_point);

  /**
   * Returns the fraction of the full solid angle that a cell subtends at a point on or in it.
   *
   * The signed solid angles of the PWL side triangles of the cell's faces are summed, so the
   * result is exact for cells of any shape, including non-convex ones. It is 1 for a point
   * inside the cell, 1/2 on a planar face, and smaller on an edge or vertex.
   */
  double SubtendedAngleFraction(const Cell& cell, const Vector3& point) const;

  /// True when every vertex of the cell lies on the inner side of the plane of every face.
  bool IsConvex(const Cell& cell) const;

  void SweepBulkRegion(const SourcePoint& source_point);

  UncollidedMatrices ComputeUncollidedIntegrals(const Cell& cell, const Vector3& pt_loc);

  void UpdateBalance(const SourcePoint& source_point);

  void AccumulateMoments(const Vector3& pt_loc);

  void WriteFluxMoments(hid_t file);

  void FinalizeBalance(hid_t file);

  bool IsReflectingBoundary(std::uint64_t boundary_id) const
  {
    return reflecting_boundary_ids_.count(boundary_id) != 0;
  }

  /// Near source region logical volumes.
  std::vector<std::shared_ptr<LogicalVolume>> near_source_logvols_;
  std::vector<SourcePoint> source_points_;
  std::vector<SourcePoint> reflected_source_points_;
  /// Boundary conditions as (name, type).
  std::vector<std::pair<std::string, std::string>> boundary_conditions_;
  std::vector<ReflectionPlane> reflection_planes_;
  std::set<std::uint64_t> reflecting_boundary_ids_;
  /// Cell face orientations for the cells in the local cell graph.
  std::vector<std::vector<FaceOrientation>> cell_face_orientations_;
  /// Near source uncollided sweep-plane local subgrid.
  std::vector<size_t> near_spls_;
  /// Bulk region uncollided sweep-plane local subgrid.
  std::vector<size_t> bulk_spls_;
  std::vector<CellRegion> cell_regions_;

  std::vector<double> destination_phi_;
  /// Bounding-box diagonal of each local cell, which scales geometric tolerances.
  std::vector<double> cell_sizes_;
  /// False when the mesh contains any geometrically non-convex cell; true for standard hex/tet
  /// meshes.
  bool all_cells_convex_ = true;

  /// Exact traversal of the rays from quadrature points to the point sources.
  std::unique_ptr<MeshSegmentTracer> mesh_segment_tracer_;
  /// Rays from quadrature points to a point source that left the mesh before reaching it. In a
  /// non-convex domain with vacuum boundaries their uncollided flux is zero.
  mutable std::atomic<size_t> rays_left_mesh_ = 0;

  RayTracerType ray_tracer_type_ = RayTracerType::CELL_WALK;
  /// Name of the HullSegmentTracer implementation used by the material-hull ray tracer.
  std::string hull_tracer_backend_;
  /// True when every cell is ray traced and corrected for conservation and no cell is swept
  /// (method = "ray_trace").
  bool ray_trace_all_cells_ = false;
  HullSearch hull_search_ = HullSearch::SEGMENT;
  /// Search of the paths to image sources, which every cell is traced to whatever the method:
  /// "auto" is resolved as for method = "ray_trace".
  HullSearch hull_image_search_ = HullSearch::SEGMENT;
  /// Number of bins along each side of a face of the direction grid.
  unsigned int hull_direction_bins_ = 0;
  /// Largest number of triangles in a leaf of the hierarchy of the "bvh" tracer.
  unsigned int hull_leaf_size_ = 0;
  /// True when the work of the material-hull ray tracer is timed and reported.
  bool hull_tracer_statistics_ = false;
  /// Identifies the hull built by the last BuildMaterialHull among all hulls of the process.
  std::uint64_t hull_generation_ = 0;
  std::shared_ptr<const MaterialHull> hull_;
  std::shared_ptr<const HullSegmentTracer> hull_tracer_;
  /// The triangles of the hull by direction seen from the physical source being traced, with
  /// hull_tracer_search = "source_directions".
  std::unique_ptr<const DirectionGridTracer> hull_direction_grid_;
  /// Memory of the largest direction grid built in this generation, in bytes.
  std::size_t max_direction_grid_bytes_ = 0;
  /// Hull triangles on reflecting boundaries, sorted: a path folded there touches them without
  /// crossing them.
  std::vector<std::uint32_t> hull_reflecting_triangles_;
  /// With reflecting boundaries: the hull mirrored across every combination of the reflecting
  /// planes, without the triangles on the planes, and its tracer. The path from a point to an
  /// image source is the mirror image of the straight path from the mirrored point to the
  /// physical source, which is traced in this hull.
  std::shared_ptr<const MaterialHull> unfolded_hull_;
  std::shared_ptr<const HullSegmentTracer> unfolded_tracer_;
  /// The triangles of the unfolded hull by direction seen from the physical source whose images
  /// are being traced, with hull_tracer_search = "source_directions".
  std::unique_ptr<const DirectionGridTracer> unfolded_direction_grid_;

  /// Emission rate of the volumetric sources in each hull material, /cm^3/s, indexed
  /// [material][group]; the exterior emits nothing. Empty without volumetric sources.
  std::vector<std::vector<double>> hull_source_;
  /// Bounding sphere of the emitting cells and of their images across the reflecting planes.
  Vector3 volumetric_source_center_;
  double volumetric_source_radius_ = 0.0;
  /// Polar and azimuthal numbers of directions of the angular quadrature, near (or inside) the
  /// bounding sphere and far from it.
  std::array<unsigned int, 2> volumetric_near_directions_ = {32, 64};
  std::array<unsigned int, 2> volumetric_far_directions_ = {16, 32};
  /// Gauss-Legendre points and weights on [-1, 1] of the polar quadratures, near and far.
  std::array<std::vector<double>, 2> volumetric_polar_points_;
  std::array<std::vector<double>, 2> volumetric_polar_weights_;
  /// Rays of the volumetric sources traced again from a displaced start point, and rays left
  /// out because their crossings stayed inconsistent.
  std::atomic<size_t> volumetric_retraced_rays_ = 0;
  std::atomic<size_t> volumetric_dropped_rays_ = 0;

  /// Total cross section of each hull material, indexed [material][group]. The last material is
  /// the exterior, a void.
  std::vector<std::vector<double>> hull_sigma_t_;
  /// Hull material of each local cell.
  std::vector<std::uint32_t> cell_hull_materials_;
  /// Number of paths of this rank traced again from a displaced start point.
  std::atomic<size_t> hull_retraced_segments_ = 0;
  /// Statistics of the material-hull ray tracer: those of this rank while paths are traced, those
  /// of all ranks after ReportHullStatistics.
  HullStatistics hull_statistics_;
  std::mutex hull_statistics_mutex_;
  /// Statistics of the paths traced for each local cell, summed over the sources. Kept when
  /// the statistics are on and a diagnostics file is written; empty otherwise.
  std::vector<HullStatistics> hull_cell_statistics_;
  /// On rank 0 after ReportHullStatistics: the global ids of the cells of all ranks, in
  /// increasing order, and their statistics, indexed [cell * number of entries + entry].
  std::vector<std::uint64_t> hull_cell_ids_;
  std::vector<std::uint64_t> hull_cell_values_;

  PhaseTimings timings_;
  /// True while Execute collects the data of the diagnostics file.
  bool write_diagnostics_ = false;
  std::vector<SourceDiagnostics> source_diagnostics_;

  unsigned int ell_max_ = 0;
  /// Integrate the leakages and volume integrals of the cells that share a vertex with a point
  /// source's cell exactly over direction instead of with spatial quadrature.
  bool exact_near_source_leakage_ = false;
  /// False when the ray-traced cells keep their projected flux and no cell balance is enforced.
  bool conservation_correction_ = true;
  std::vector<Moment> moments_;
  std::vector<std::string> moment_names_;
  std::vector<std::vector<double>> accumulated_moments_;

  /// Rate emitted into the domain, and strength of the whole physical sources: they differ when
  /// a source lies on reflecting planes.
  double production_ = 0.;
  double source_strength_ = 0.;
  double physical_removal_ = 0.;
  double reflected_removal_ = 0.;
  double out_flow_ = 0.;

public:
  static InputParameters GetInputParameters();
  static std::shared_ptr<UncollidedProblem> Create(const ParameterBlock& params);
};

} // namespace opensn
