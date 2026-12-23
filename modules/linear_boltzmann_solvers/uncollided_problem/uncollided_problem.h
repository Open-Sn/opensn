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
  /**
   * Compute the uncollided flux moments of the sources and write them to an HDF5 file.
   *
   * When diagnostics_file_name is not empty, a second HDF5 file receives, for each physical
   * source s, the global ids of the ray-traced cells ("cell ids s"), their scale factors and
   * relative balance residuals after the conservation correction ("alpha s" and
   * "balance residual s", indexed [cell * num_groups + group] in the order of the cell ids), and
   * the same residuals for the swept cells ("bulk cell ids s", "bulk balance residual s"). These
   * per-source datasets exist only with the conservation correction: with
   * conservation_correction = false they are not written. A reader checks the attribute
   * "conservation correction" (1 or 0) before it opens them; the attributes "num groups" and
   * "num sources" give the sizes. With hull_tracer_statistics and the material-hull ray tracer,
   * the file also holds the tracer statistics, as attributes "hull tracer <entry>" and as
   * datasets "hull tracer cell ids" and "hull tracer cell <entry>". Collective.
   *
   * \param file_name Name of the uncollided flux HDF5 file to create.
   * \param progress_interval Percentage interval of the progress reports; zero disables them.
   * \param diagnostics_file_name Name of the diagnostics HDF5 file; none is written when empty.
   * \throw std::invalid_argument If diagnostics_file_name names the same file as file_name, if
   *        a file cannot be created, or if BuildMaterialHull or BuildVolumetricSources rejects
   *        the sources.
   * \throw std::logic_error On the ranks other than rank 0, when only rank 0 detects one of
   *        the file failures above.
   */
  void Execute(const std::string& file_name,
               unsigned int progress_interval,
               const std::string& diagnostics_file_name = "");

protected:
  /// Factory-only constructor.
  explicit UncollidedProblem(const InputParameters& params);

  /// Uncollided-generation rules.
  void CheckConfigurationErrors(std::vector<std::string>& errors) const override;

  /**
   * Check whether a point source lies on a boundary face of one of its cells.
   *
   * The distance of the source to the plane of the face must be at most 1e-12 times the
   * shortest edge of the face. Collective.
   *
   * \param point_source Point source to test; its cells can be on any rank.
   * \return True when the source lies on a boundary face of one of its cells on any rank.
   */
  bool IsOnDomainBoundary(const PointSource& point_source) const;

  /// Plane of a reflecting boundary.
  struct ReflectionPlane
  {
    /// Boundary id of the reflecting boundary.
    std::uint64_t boundary_id = 0;
    /// Unit outward normal of the faces of the boundary.
    Vector3 normal;
    /// Dot product of the normal with a point of the plane: the largest over the vertices of the
    /// boundary, the same on every rank.
    double offset = 0.0;
    /// Shortest edge of the faces of the boundary, which scales the on-plane tolerance.
    double min_edge = 0.0;
  };

  /**
   * Physical point source, or image of one across reflecting planes.
   *
   * A reflecting plane that contains the physical source has no image across it: the image
   * coincides with the source, whose strength is that of the whole source, and the source emits
   * domain_fraction = 2^-k of it into the domain, with k the number of bits set in
   * on_plane_mask. Images keep the on_plane_mask and domain_fraction of their physical source.
   */
  struct SourcePoint
  {
    /// Local cell that contains the physical source.
    struct Subscriber
    {
      /// Local id of the cell.
      std::uint32_t cell_local_id = 0;
      /// Volume weight of the cell, copied from the point-source subscriber.
      double volume_weight = 1.0;
    };

    /// Location of the physical source or of the image.
    Vector3 location;
    /// Strength of the whole physical source, by group.
    std::vector<double> strength;
    /// Local cells that contain the physical source.
    std::vector<Subscriber> subscribers;
    /// Near-source region of a physical source; null for an image and with method = "ray_trace".
    std::shared_ptr<LogicalVolume> near_source_logvol;
    /// Planes across which the physical source is mirrored; empty for a physical source.
    std::vector<ReflectionPlane> reflection_planes;
    /// Hull material at the physical source, for the material-hull ray tracer.
    std::uint32_t hull_material = 0;
    /// Sorted hull triangles that a path ending at the source ignores; empty for an image.
    std::vector<std::uint32_t> hull_excluded_triangles;
    /// Sorted unfolded-hull triangles that the paths to the physical source and its images ignore.
    std::vector<std::uint32_t> unfolded_excluded_triangles;
    /// Mask whose bit p is set when reflection_planes_[p] contains the physical source.
    std::uint32_t on_plane_mask = 0;
    /// Fraction of the strength emitted into the domain.
    double domain_fraction = 1.0;
    /// Index in source_points_ of the physical source (its own index for a physical source).
    size_t physical_source_index = 0;
  };

  /// Method that computes the optical depth between a point and a source.
  enum class RayTracerType
  {
    /// Cell-to-cell walk along the path.
    CELL_WALK,
    /// Intersection of the path with the material hull of the mesh.
    MATERIAL_HULL
  };

  /// Search of the material hull for the triangles that a path can cross.
  enum class HullSearch
  {
    /// Search of the hierarchy of the tracer for every path.
    SEGMENT,
    /// Single search of the hierarchy for all the paths from a cell to a source.
    CELL_SHAFT,
    /// Triangles binned by direction seen from the source; a path tests those of its direction.
    SOURCE_DIRECTIONS
  };

  /**
   * Return the search that a value of hull_tracer_search stands for.
   *
   * "auto" depends on the method: SOURCE_DIRECTIONS when every cell is ray traced
   * ("ray_trace"), SEGMENT otherwise.
   *
   * \param search Value of hull_tracer_search: "segment", "cell_shaft", "source_directions" or
   *        "auto".
   * \param method Value of method: "sweep" or "ray_trace".
   * \return Search to use.
   */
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
  /// boundary condition, including a reflecting boundary that the mesh extends beyond or that
  /// shares its plane with faces of another boundary.
  /// Collective.
  std::vector<ReflectionPlane> ComputeReflectionPlanes(std::vector<std::string>& errors) const;

  /**
   * Return the signed distance from a point to a plane.
   *
   * \param plane Plane to measure from.
   * \param point Point to measure.
   * \return Distance, positive on the side to which the normal of the plane points.
   */
  static double PlaneDistance(const ReflectionPlane& plane, const Vector3& point)
  {
    return plane.normal.Dot(point) - plane.offset;
  }
  /**
   * Check whether a point lies on a plane, to the tolerance of every on-plane decision.
   *
   * This tolerance is used for every on-plane decision about a point source. The tolerance,
   * 1e-12 times the shortest edge of the faces of the plane, is that of SubtendedAngleFraction
   * for a face that contains the point, 1e-12 times the longest edge of a side triangle of the
   * face, or smaller. A point on the plane is therefore also on the face of its cell for the
   * solid-angle calculation, which then gives the half of the directions on the domain side. The
   * tolerance does not grow with the distance of the plane from the origin: a point within
   * round-off of an oblique plane far from the origin is not on it, and the placement check
   * rejects it.
   *
   * \param plane Plane to test against.
   * \param point Point to test.
   * \return True when |PlaneDistance(plane, point)| <= 1e-12 * plane.min_edge.
   */
  static bool IsOnPlane(const ReflectionPlane& plane, const Vector3& point)
  {
    return std::abs(PlaneDistance(plane, point)) <= 1.0e-12 * plane.min_edge;
  }

  /// Stores the reflection planes once the configuration has been validated.
  void BuildRuntimeData() override;

  /**
   * Ray-traced data of a near-source cell, before its conservation correction.
   *
   * Tracing fills the leakage through the outgoing faces; the conservation pass scales it and
   * copies the leakage of the upwind cell to the incoming faces.
   */
  struct RawNearSourceCell
  {
    /// Leakage through each face, indexed [face][group].
    std::vector<std::vector<double>> leakage;
    /// Flux at the cell nodes, indexed [group](node).
    std::vector<Vector<double>> phi;
    /// Upwind face terms of the bulk cells next to this cell, by bulk degree of freedom and group.
    std::unordered_map<size_t, std::vector<double>> bulk_rhs;
    /// Share of a uniform face flux for each bulk degree of freedom, by face towards the bulk.
    std::vector<std::vector<std::pair<size_t, double>>> bulk_face_rhs_weights;
    /// Flag set when the cell contains the source.
    bool is_source_cell = false;
    /// Flag set when the cell shares a vertex with a source cell, with exact_near_source_leakage.
    bool is_exact_neighbor = false;
    /// Flag set when the cell was integrated exactly over direction.
    bool integrated_exactly = false;
  };

  /**
   * Totals of the conservation correction over the ray-traced cells of a source.
   *
   * A scale factor alpha far from one marks a cell whose flux the quadratures do not resolve,
   * such as a cell cut by the shadow of a material edge.
   */
  struct ConservationSummary
  {
    /// Number of cells corrected by more than 1% in some group.
    size_t mismatched_cell_count = 0;
    /// Number of cell-group pairs corrected by more than 1%.
    size_t mismatched_cell_group_count = 0;
    /// Uncorrected removal of the pairs corrected by more than 1%.
    double original_outgoing_sum = 0.0;
    /// Uncorrected removal of the pairs corrected by more than 1%, weighted by |alpha - 1|.
    double outgoing_change_sum = 0.0;
    /// Largest |alpha - 1| of the pairs corrected by more than 1%; zero when there is none.
    double max_relative_outgoing_change = 0.0;

    /// Number of cells corrected.
    size_t num_cells = 0;
    /// Smallest scale factor over the cells and groups.
    double min_alpha = std::numeric_limits<double>::max();
    /// Largest scale factor over the cells and groups.
    double max_alpha = 0.0;
    /// Upper bounds of the bands of |alpha - 1| in which the cell-group pairs are counted.
    static constexpr std::array<double, 4> alpha_bands = {1.0e-3, 1.0e-2, 1.0e-1, 0.5};
    /// Number of cell-group pairs in each band; the last entry counts the pairs above all bands.
    std::array<size_t, 5> alpha_histogram = {0, 0, 0, 0, 0};
    /// Number of cell-group pairs whose outgoing faces share the source equally.
    size_t leakage_fallback_count = 0;
    /**
     * Largest balance residual after the correction, relative to the inflow plus the source.
     * The residual is |inflow + source - outflow - removal|.
     */
    double max_balance_residual = 0.0;
    /// Largest |alpha - 1| over the cell-group pairs.
    double largest_change = 0.0;
    /// Global id of the cell of the pair with the largest |alpha - 1|.
    std::uint64_t largest_change_cell = 0;
    /// Group of the pair with the largest |alpha - 1|.
    size_t largest_change_group = 0;
    /// Scale factor of the pair with the largest |alpha - 1|.
    double largest_change_alpha = 1.0;
    /// Flag set to keep the global id, scale factors and residuals of every corrected cell.
    bool keep_cells = false;
    /// Global id of every kept cell, in the order in which the cells are corrected.
    std::vector<std::uint64_t> cell_ids;
    /// Scale factor of every kept cell and group, cell after cell in the order of cell_ids.
    std::vector<double> cell_alphas;
    /// Relative balance residual of every kept cell and group, in the order of cell_alphas.
    std::vector<double> cell_residuals;
  };

  /// Per-cell results of one physical source for the diagnostics file.
  struct SourceDiagnostics
  {
    /// Global ids of the ray-traced cells, in the order in which they are corrected.
    std::vector<std::uint64_t> cell_ids;
    /// Scale factor of each ray-traced cell and group, indexed [cell * num_groups + group].
    std::vector<double> alphas;
    /// Relative balance residual of each ray-traced cell and group, in the order of alphas.
    std::vector<double> residuals;
    /// Global ids of the swept cells.
    std::vector<std::uint64_t> bulk_cell_ids;
    /// Relative balance residual of each swept cell and group, indexed [cell * num_groups + group].
    std::vector<double> bulk_residuals;
  };

  /// Wall time of rank 0 in each phase of Execute, in seconds.
  struct PhaseTimings
  {
    /// Time to build the material hull and the volumetric sources.
    double material_hull = 0.0;
    /// Time to order the cells for each physical source.
    double sweep_ordering = 0.0;
    /// Time to ray trace the cells of the physical sources, direction grids included.
    double ray_tracing = 0.0;
    /// Time of the conservation correction, or of keeping the uncorrected flux.
    double conservation = 0.0;
    /// Time of the sweeps of the bulk region.
    double bulk_sweep = 0.0;
    /// Time to project the image sources.
    double image_sources = 0.0;
    /// Time to project the volumetric sources.
    double volumetric_sources = 0.0;
    /// Time to update the balance and accumulate the moments.
    double moments = 0.0;
    /// Time to write the output files.
    double output = 0.0;
  };

  /// Work and time of the material-hull ray tracer, for monitoring.
  struct HullStatistics
  {
    /// Number of paths traced through the hull.
    std::uint64_t paths = 0;
    /// Work counters of the hull searches.
    HullTraceCounters counters;
    /**
     * Time spent searching the hull for the crossings of the paths, in nanoseconds.
     * It is summed over the threads and measured only with hull_tracer_statistics.
     */
    std::uint64_t search_time = 0;
    /// Part of the search time spent collecting candidate sets, in nanoseconds.
    std::uint64_t collection_time = 0;

    /**
     * Add the statistics of another set.
     *
     * \param other Statistics to add.
     * \return This set of statistics.
     */
    HullStatistics& operator+=(const HullStatistics& other)
    {
      paths += other.paths;
      counters += other.counters;
      search_time += other.search_time;
      collection_time += other.collection_time;
      return *this;
    }

    /**
     * Return the statistics by name, in the order they are reported.
     *
     * \return Name of each statistic and a pointer to its value in this object.
     */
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
    /// Generation of the hull in which the candidates were collected.
    std::uint64_t hull_generation = 0;
    /// Local id of the cell the candidates are for.
    std::uint64_t cell_local_id = 0;
    /// Location of the source the candidates are for.
    Vector3 apex;
    /// Lower corner of the box that holds the cell.
    Vector3 lower;
    /// Upper corner of the box that holds the cell.
    Vector3 upper;
    /// Indices of the hull triangles that a path from the box to the source can cross.
    std::vector<std::uint32_t> candidates;
  };

  /**
   * Return the candidate triangles of the paths from a cell to a physical source.
   *
   * The candidates are collected when the calling thread last asked for another hull, cell or
   * source, and reused otherwise.
   *
   * \param cell Cell from which the paths start.
   * \param source_point Physical source at which the paths end.
   * \return Cache of the calling thread that holds the candidates, valid until its next call.
   */
  const HullCandidateCache& GetHullCandidates(const Cell& cell, const SourcePoint& source_point);

  /**
   * Return the statistics that the calling thread gathered since its last flush.
   *
   * \return Statistics of the calling thread, which the caller may modify.
   */
  static HullStatistics& ThreadHullStatistics();

  /**
   * Add the statistics of the calling thread to those of the problem and reset them.
   *
   * Each thread that traces paths calls this when it is done. Thread-safe.
   */
  void FlushHullThreadStatistics();

  /**
   * Add the statistics that the calling thread gained since a snapshot to those of a local cell.
   *
   * Does nothing unless the statistics of the cells are kept. A cell is traced by one thread at
   * a time.
   *
   * \param cell_local_id Local id of the cell.
   * \param before Statistics of the calling thread when the work on the cell began.
   */
  void AddHullCellStatistics(size_t cell_local_id, HullStatistics before);

  /**
   * Sum the statistics over the ranks and report them from rank 0.
   *
   * When the statistics of the cells are kept, also gathers them on rank 0. Collective.
   */
  void ReportHullStatistics();

  /**
   * Write the diagnostics file from rank 0.
   *
   * Collective.
   *
   * \param file_name Name of the HDF5 file to create.
   * \throw std::invalid_argument If rank 0 cannot create the file.
   * \throw std::logic_error If rank 0 cannot write the file, and on the other ranks whenever
   *        rank 0 fails.
   */
  void WriteDiagnostics(const std::string& file_name) const;

  /**
   * Correct one ray-traced cell for conservation, Eqs. (24)-(25) of Woodsford et al. (2026).
   *
   * In each group, the leakage out of the cell and the removal in it are scaled by
   * alpha = (source + inflow) / (outflow + sigma_t * integral of the projected flux), so that
   * the cell balance closes. When the denominator vanishes although the numerator does not,
   * alpha is one and the outgoing faces share the numerator equally. The vectors by group hold a
   * contiguous range of groups, starting at first_group.
   *
   * \param cell_global_id Global id of the cell, for messages and for summary.
   * \param orientations Orientation of each face with respect to the source.
   * \param vacuum_boundary_faces True for the boundary faces that are not reflecting.
   * \param sigma_t Total cross section of the cell, by group.
   * \param projected_integral Integral of the projected flux over the cell, by group.
   * \param source In: rate at which the point source emits into the cell, by group. Out: that
   *        rate plus the leakage into the cell.
   * \param leakage Indexed [face][group]. In: the corrected leakage of the upwind cell on the
   *        incoming faces and the ray-traced leakage on the outgoing faces. Out: the outgoing
   *        faces hold the corrected leakage.
   * \param alpha Out: scale factor to apply to the flux of the cell, by group.
   * \param leakage_fallback Out: nonzero for the groups in which the outgoing faces share the
   *        source equally.
   * \param summary Totals to which this cell is added.
   * \param out_flow Total to which the corrected leakage through the vacuum boundary faces is
   *        added.
   * \param first_group Group of the first entry of the vectors by group, which numbers the
   *        groups in messages and in summary.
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
   * Ray trace the near-source region of a source and enforce conservation cell by cell.
   *
   * The cells are first traced independently, on OPENSN_NUM_THREADS threads, and then corrected
   * one after the other in sweep order. The result does not depend on the number of threads.
   * Collective.
   *
   * \param source_point Physical source whose near-source region is traced.
   */
  void RaytraceNearSourceRegion(const SourcePoint& source_point);

  /**
   * Data of the ray-traced cells of this rank for the conservation correction.
   *
   * This is what the conservation correction of method = "ray_trace" needs from the ray-traced
   * cells of this rank, in the order of near_spls_: a few numbers per face and per cell (keys),
   * and a few per face and group and per group (values). The groups are split into contiguous
   * ranges, one for each rank that corrects them (see CorrectRayTracedCells), and values holds
   * the numbers of each range. See PackRayTracedCells.
   */
  struct PackedRayTracedCells
  {
    /// Integer data of each cell and of each of its faces.
    std::vector<std::uint64_t> keys;
    /// Real data of the cells, by rank that corrects a range of groups.
    std::vector<std::vector<double>> values;
  };

  /**
   * Append the data that the conservation correction needs from a range of ray-traced cells.
   *
   * The cells are near_spls_[begin] to near_spls_[begin + raw_cells.size() - 1]. Their projected
   * flux is stored in destination_phi_, where CorrectRayTracedCells scales it. Makes no MPI call.
   *
   * \param source_point Source whose cells are packed.
   * \param begin Position in near_spls_ of the first cell.
   * \param raw_cells Ray-traced data of the cells.
   * \param packed Data to which the cells are appended.
   */
  void PackRayTracedCells(const SourcePoint& source_point,
                          size_t begin,
                          const std::vector<RawNearSourceCell>& raw_cells,
                          PackedRayTracedCells& packed);

  /**
   * Correct the ray-traced cells of all ranks for conservation, for method = "ray_trace".
   *
   * The correction of a cell needs the corrected leakage of the cells upwind of it, which can be
   * on other ranks, so the cells of the whole mesh are corrected one after the other, from the
   * source outward. The groups are independent: the groups are split into contiguous ranges over
   * the first min(groups, ranks) ranks, and each of these ranks receives what the cells of every
   * rank contribute in its groups, packed, corrects the whole mesh in its groups with
   * CorrectCellBalance and sends each rank the scale factors of its cells, which scale their flux
   * in destination_phi_. The order depends only on the mesh and the arithmetic of a group does
   * not involve the other groups, so the fluxes depend neither on the partitioning nor on the
   * number of ranks. The ranks that correct groups add the corrected leakage through the vacuum
   * boundary in their groups to out_flow_, which FinalizeBalance sums over the ranks. Collective.
   *
   * \param source_point Source whose cells are corrected.
   * \param packed Data of the cells of this rank, from PackRayTracedCells; taken over and
   *        released once sent.
   * \param summary Totals to which rank 0 adds those of all cells.
   * \param source_angle_fraction Total to which rank 0 adds the fraction of the source emitted
   *        into the cells of the source.
   * \param exact_neighbor_count Count to which rank 0 adds the exact neighbor cells integrated
   *        exactly.
   * \param exact_neighbor_fallback_count Count to which rank 0 adds the exact neighbor cells not
   *        integrated exactly.
   * \param num_cells Out: number of cells of all ranks, on every rank.
   * \throw std::logic_error If the data of a rank is too large for the MPI message counts.
   */
  void CorrectRayTracedCells(const SourcePoint& source_point,
                             PackedRayTracedCells&& packed,
                             ConservationSummary& summary,
                             double& source_angle_fraction,
                             size_t& exact_neighbor_count,
                             size_t& exact_neighbor_fallback_count,
                             size_t& num_cells);

  /**
   * Keep the projected flux of a range of ray-traced cells, without the conservation correction.
   *
   * The cells are near_spls_[begin] to near_spls_[begin + raw_cells.size() - 1]. Their flux is
   * stored in destination_phi_ as it was projected, and their ray-traced leakage through the
   * vacuum boundary is added to out_flow_. Makes no MPI call: the totals of the ranks are summed
   * afterwards.
   *
   * \param source_point Source whose cells are kept.
   * \param begin Position in near_spls_ of the first cell.
   * \param raw_cells Ray-traced data of the cells.
   * \param source_angle_fraction Total to which the fraction of the source emitted into these
   *        cells is added.
   * \param counts Counts to which are added the numbers of exact neighbor cells integrated
   *        exactly and not, and of cells.
   */
  void KeepRayTracedCells(const SourcePoint& source_point,
                          size_t begin,
                          const std::vector<RawNearSourceCell>& raw_cells,
                          double& source_angle_fraction,
                          std::array<std::uint64_t, 3>& counts);

  /**
   * Ray trace one near-source cell, before the conservation correction.
   *
   * Computes the leakage through the outgoing faces of the cell, its flux projected on the
   * finite element basis, and the upwind face terms of its bulk neighbors. It reads nothing
   * that the tracing or the correction of another cell writes, so several threads may trace
   * different cells.
   *
   * \param source_point Source to trace to.
   * \param c Local id of the cell.
   * \param is_exact_neighbor True when the cell shares a vertex with a cell of the source and
   *        exact_near_source_leakage is on.
   * \param raw Out: ray-traced data of the cell.
   */
  void TraceNearSourceCell(const SourcePoint& source_point,
                           size_t c,
                           bool is_exact_neighbor,
                           RawNearSourceCell& raw);

  void ProjectReflectedImageSources(unsigned int progress_interval);

  /**
   * Set the emission rate of each hull material from the volumetric sources.
   *
   * Also sets the bounding box and the bounding sphere of the emitting cells and of their
   * images across the reflecting planes, and the polar quadratures of the directions.
   * Collective.
   *
   * \throw std::invalid_argument If a volumetric source names a block that is not a block of
   *        the mesh, or if the volumetric sources have zero strength in every group of every
   *        block they name.
   */
  void BuildVolumetricSources();

  /**
   * Compute the uncollided angular flux of the volumetric sources at a point in one direction.
   *
   * The flux is that in the direction of travel -toward_source, by group: the emission of the
   * volumetric sources along the ray from point towards toward_source, over length, attenuated
   * to the point. The emission and the total cross section are constant between hull crossings,
   * so the integral along each piece is exact. The ray is folded at the reflecting planes and
   * stops where it leaves the domain through a vacuum boundary.
   *
   * \param cell Cell that contains the point.
   * \param point Point at which the flux is computed.
   * \param toward_source Unit direction of the ray from the point, opposite to the direction of
   *        travel.
   * \param length Length of the ray to trace.
   * \param start_material Hull material of the cell.
   * \param start_triangles Sorted boundary triangles at a start point on the boundary, which the
   *        first piece of the ray ignores; empty for a point inside the domain. The triangles of
   *        the reflecting planes are ignored by every piece.
   * \param psi Out: angular flux by group; zero when the function returns false.
   * \return False when the crossings stay inconsistent from every displaced start point.
   */
  bool TraceVolumetricRay(const Cell& cell,
                          const Vector3& point,
                          const Vector3& toward_source,
                          double length,
                          std::uint32_t start_material,
                          const std::vector<std::uint32_t>& start_triangles,
                          std::vector<double>& psi);

  /**
   * Compute the angular quadrature at a point for the volumetric sources.
   *
   * The quadrature covers the whole sphere near or inside the bounding sphere of the sources,
   * otherwise only the cone that holds it. Directions whose ray misses the bounding box of the
   * sources are left out: their flux is zero. The other rays end a little past the point where
   * they leave the box, beyond which they meet no source, and no farther than the far side of
   * the bounding sphere.
   *
   * \param point Point at which the flux is computed.
   * \param directions Out: directions of travel.
   * \param weights Out: quadrature weight of each direction.
   * \param lengths Out: length of the ray to trace in each direction, from the point to a
   *        hundredth of the radius of the bounding sphere past the far side of the bounding box,
   *        or to the far side of the bounding sphere if that is nearer, as it is close to a
   *        corner of the box.
   */
  void VolumetricDirections(const Vector3& point,
                            std::vector<Vector3>& directions,
                            std::vector<double>& weights,
                            std::vector<double>& lengths) const;

  /**
   * Add the uncollided flux and moments of the volumetric sources to every local cell.
   *
   * Also adds the removal, production and outflow they bring to the balance. Not corrected for
   * conservation. Makes no MPI call.
   *
   * \param progress_interval Percentage interval of the progress reports; zero disables them.
   */
  void ProjectVolumetricSources(unsigned int progress_interval);

  /**
   * Compute the uncollided flux of a point source at a point of a cell.
   *
   * \param cell Cell that contains the point.
   * \param qp_xyz Point at which the flux is computed.
   * \param source_point Physical or image source.
   * \param face_index Face of the cell the point lies on, or -1 for a point inside the cell.
   * \param tolerance Geometric tolerance of the reflecting-plane crossings and of the cell walk.
   * \return Uncollided flux at the point, by group.
   */
  std::vector<double> RaytraceLine(const Cell& cell,
                                   const Vector3& qp_xyz,
                                   const SourcePoint& source_point,
                                   int face_index = -1,
                                   double tolerance = 1.0e-12);

  /**
   * Compute the uncollided flux of a point source at a point of a cell, into buffers of the
   * caller.
   *
   * phi_out must hold num_groups_ values before the call. The three scratch vectors are reset in
   * each call and reused from call to call, so they need no size and grow only until they hold
   * the largest path. The optical depth is computed by the ray tracer selected with the
   * "ray_tracer" parameter.
   *
   * \param cell Cell that contains the point.
   * \param qp_xyz Point at which the flux is computed.
   * \param source_point Physical or image source.
   * \param phi_out Out: uncollided flux at the point, by group.
   * \param scratch_segs Scratch: local cell id and length of the path in each cell it crosses.
   * \param scratch_bp Scratch: fractions of the unfolded path at which it crosses a reflecting
   *        plane.
   * \param scratch_mfp Out: optical depth from the source to qp_xyz, by group.
   * \param face_index Face of the cell the point lies on, or -1 for a point inside the cell.
   * \param tolerance Geometric tolerance of the reflecting-plane crossings and of the cell walk.
   */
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
   * Return a point displaced into its cell.
   *
   * The point moves by attempt times 1e-10 of to_centroid, plus 1e-11 of its length in a
   * direction that differs for each attempt. A path that passes through an edge within
   * round-off, or lies in the plane of a face, has no consistent set of crossings; the path from
   * the displaced point does, and its lengths differ by about 1e-10 of the cell size.
   *
   * \param point Point to displace.
   * \param to_centroid Vector from the point to the cell centroid.
   * \param attempt Attempt number, 1 to num_start_displacements.
   * \return Displaced point.
   */
  static Vector3
  DisplaceStartPoint(const Vector3& point, const Vector3& to_centroid, size_t attempt);

  /**
   * Return a part of the path from a point towards a source, folded back into the domain.
   *
   * The part lies between the fractions begin and end of the unfolded path and is folded back
   * by reflection in the planes it has crossed. For a physical source there is no plane and the
   * part is returned unchanged.
   *
   * \param point Start of the path.
   * \param unfolded_direction Vector from the start to the end of the unfolded path.
   * \param begin Fraction of the unfolded path at which the part begins.
   * \param end Fraction of the unfolded path at which the part ends.
   * \param planes Reflecting planes of the source.
   * \return Start and end of the folded part.
   */
  static std::pair<Vector3, Vector3> FoldSegment(const Vector3& point,
                                                 const Vector3& unfolded_direction,
                                                 double begin,
                                                 double end,
                                                 const std::vector<ReflectionPlane>& planes);

  /**
   * Compute the optical depth between a point of a cell and a source by a cell-to-cell walk.
   *
   * The walk uses the MeshSegmentTracer. A path to a physical source, or a piece of the folded
   * path to an image source, that leaves a non-convex domain gets an infinite optical depth, so
   * the source contributes no uncollided flux at that point, and is counted in rays_left_mesh_.
   * Thread-safe.
   *
   * \param cell Cell that contains the point.
   * \param qp_xyz Point at which the path starts.
   * \param source_point Physical or image source at which the path ends.
   * \param scratch_segs Out: local cell id and length of the path in each cell it crosses.
   * \param breakpoints Fractions of the unfolded path at which it crosses a reflecting plane,
   *        with 0 and 1 at the ends.
   * \param optical_depth Out: optical depth by group.
   * \param tolerance Length below which a folded piece of the path is skipped.
   */
  void ComputeCellWalkOpticalDepth(const Cell& cell,
                                   const Vector3& qp_xyz,
                                   const SourcePoint& source_point,
                                   std::vector<std::pair<size_t, double>>& scratch_segs,
                                   const std::vector<double>& breakpoints,
                                   std::vector<double>& optical_depth,
                                   double tolerance);

  /**
   * Compute the optical depth between a point of a cell and a source from the material lengths.
   *
   * The optical depth comes from the lengths of the path in each material. The path is
   * intersected with the material hull only, so its cost does not grow with the number of cells
   * it crosses.
   *
   * The crossings must be consistent with the material of the cell; for a point on a face
   * (face_index >= 0) the material beyond the face is accepted too. When they are not, which
   * can only happen when the path passes through a hull edge or vertex within round-off, the
   * start point is displaced into the cell by about 1e-10 of its distance to the cell centroid
   * and the path is traced again.
   *
   * A path that leaves a non-convex domain, through the exterior material of the hull, gets an
   * infinite optical depth and is counted in rays_left_mesh_, as with the cell walk.
   *
   * The path to an image source is traced in the unfolded hull: it is the mirror image, across
   * the reflecting planes of the image, of the straight path from the mirrored point to the
   * physical source. Thread-safe.
   *
   * \param cell Cell that contains the point.
   * \param qp_xyz Point at which the path starts.
   * \param source_point Physical or image source at which the path ends.
   * \param face_index Face of the cell the point lies on, or -1 for a point inside the cell.
   * \param optical_depth Out: optical depth by group.
   * \throw std::logic_error If the crossings stay inconsistent from every displaced start point.
   */
  void ComputeHullOpticalDepth(const Cell& cell,
                               const Vector3& qp_xyz,
                               const SourcePoint& source_point,
                               int face_index,
                               std::vector<double>& optical_depth);

  /**
   * Build the material hull, its tracer and the hull data of the source points.
   *
   * With point-source images, also builds the unfolded hull and its tracer. Collective.
   *
   * \throw std::invalid_argument If a point source lies on an interface between two materials.
   */
  void BuildMaterialHull();

  /**
   * Build the direction grid of a physical source, with hull_tracer_search = "source_directions".
   *
   * The grid is built on the hull into hull_direction_grid_, or, when unfolded is true, on the
   * unfolded hull into unfolded_direction_grid_, for the images of the source. When the grid
   * would be too large, it is left empty and the paths use the "segment" search, with a warning.
   * Not thread-safe.
   *
   * \param source_point Physical source seen from the grid.
   * \param unfolded True to build the grid on the unfolded hull, for the images of the source.
   */
  void BuildHullDirectionGrid(const SourcePoint& source_point, bool unfolded = false);

  /**
   * Return the mirror image of a point across each of the planes.
   *
   * The planes are mutually orthogonal, so the order does not matter.
   *
   * \param point Point to mirror.
   * \param planes Planes across which the point is mirrored.
   * \return Mirrored point.
   */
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

  /// Sweeps the bulk region of a source point, in chunks of cells in sweep order.
  void SweepBulkRegion(const SourcePoint& source_point);

  /// Volume and surface integrals of the uncollided operator of a cell for a source point.
  UncollidedMatrices ComputeUncollidedIntegrals(const Cell& cell, const Vector3& pt_loc) const;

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

  /// Method that computes the optical depth, from the "ray_tracer" parameter.
  RayTracerType ray_tracer_type_ = RayTracerType::CELL_WALK;
  /// Name of the HullSegmentTracer implementation used by the material-hull ray tracer.
  std::string hull_tracer_backend_;
  /// Flag set when every cell is ray traced and no cell is swept (method = "ray_trace").
  bool ray_trace_all_cells_ = false;
  /// Search of the material-hull ray tracer for the paths to the physical sources.
  HullSearch hull_search_ = HullSearch::SEGMENT;
  /**
   * Search of the material-hull ray tracer for the paths to the image sources.
   * Every cell is traced to the image sources whatever the method, so "auto" is resolved as for
   * method = "ray_trace".
   */
  HullSearch hull_image_search_ = HullSearch::SEGMENT;
  /// Number of bins along each side of a face of the direction grid.
  unsigned int hull_direction_bins_ = 0;
  /// Largest number of triangles in a leaf of the hierarchy of the "bvh" tracer.
  unsigned int hull_leaf_size_ = 0;
  /// Flag set when the work of the material-hull ray tracer is timed and reported.
  bool hull_tracer_statistics_ = false;
  /// Identifier of the hull built by the last BuildMaterialHull among all hulls of the process.
  std::uint64_t hull_generation_ = 0;
  /// Material hull of the mesh.
  std::shared_ptr<const MaterialHull> hull_;
  /// Segment tracer of the material hull.
  std::shared_ptr<const HullSegmentTracer> hull_tracer_;
  /**
   * Hull triangles by direction seen from the physical source being traced.
   * Built with hull_tracer_search = "source_directions".
   */
  std::unique_ptr<const DirectionGridTracer> hull_direction_grid_;
  /// Memory of the largest direction grid built in this generation, in bytes.
  std::size_t max_direction_grid_bytes_ = 0;
  /// Sorted hull triangles on reflecting boundaries, which a folded path touches without crossing.
  std::vector<std::uint32_t> hull_reflecting_triangles_;
  /**
   * Hull mirrored across every combination of the reflecting planes.
   * Built only for point-source images, without the triangles on the reflecting planes.
   * The path from a point to an image source is the mirror image of the straight path from the
   * mirrored point to the physical source, which is traced in this hull.
   */
  std::shared_ptr<const MaterialHull> unfolded_hull_;
  /// Segment tracer of the unfolded hull.
  std::shared_ptr<const HullSegmentTracer> unfolded_tracer_;
  /**
   * Unfolded-hull triangles by direction seen from the physical source whose images are traced.
   * Built with hull_tracer_search = "source_directions".
   */
  std::unique_ptr<const DirectionGridTracer> unfolded_direction_grid_;

  /**
   * Emission rate of the volumetric sources in each hull material, in /cm^3/s.
   * Indexed [material][group]; the exterior emits nothing. Empty without volumetric sources.
   */
  std::vector<std::vector<double>> hull_source_;
  /// Center of the bounding sphere of the emitting cells and of their images.
  Vector3 volumetric_source_center_;
  /// Radius of the bounding sphere of the emitting cells and of their images.
  double volumetric_source_radius_ = 0.0;
  /// Lower and upper corners of the bounding box of the emitting cells and of their images.
  Vector3 volumetric_source_box_lower_;
  Vector3 volumetric_source_box_upper_;
  /// Polar and azimuthal numbers of directions near or inside the bounding sphere.
  std::array<unsigned int, 2> volumetric_near_directions_ = {32, 64};
  /// Polar and azimuthal numbers of directions far from the bounding sphere.
  std::array<unsigned int, 2> volumetric_far_directions_ = {16, 32};
  /// Gauss-Legendre points on [-1, 1] of the polar quadratures, near and far.
  std::array<std::vector<double>, 2> volumetric_polar_points_;
  /// Gauss-Legendre weights of the polar quadratures, near and far.
  std::array<std::vector<double>, 2> volumetric_polar_weights_;
  /// Number of volumetric-source rays traced again from a displaced start point.
  std::atomic<size_t> volumetric_retraced_rays_ = 0;
  /// Number of volumetric-source rays left out because their crossings stayed inconsistent.
  std::atomic<size_t> volumetric_dropped_rays_ = 0;

  /**
   * Total cross section of each hull material, indexed [material][group].
   * The last material is the exterior, a void.
   */
  std::vector<std::vector<double>> hull_sigma_t_;
  /// Hull material of each local cell.
  std::vector<std::uint32_t> cell_hull_materials_;
  /// Number of paths of this rank traced again from a displaced start point.
  std::atomic<size_t> hull_retraced_segments_ = 0;
  /**
   * Statistics of the material-hull ray tracer.
   * Those of this rank while paths are traced, those of all ranks after ReportHullStatistics.
   */
  HullStatistics hull_statistics_;
  /// Mutex that guards hull_statistics_ and max_direction_grid_bytes_.
  std::mutex hull_statistics_mutex_;
  /**
   * Statistics of the paths traced for each local cell, summed over the sources.
   * Kept when the statistics are on and a diagnostics file is written; empty otherwise.
   */
  std::vector<HullStatistics> hull_cell_statistics_;
  /// Global ids of the cells of all ranks, ascending, set on rank 0 by ReportHullStatistics.
  std::vector<std::uint64_t> hull_cell_ids_;
  /**
   * Statistics of the cells of hull_cell_ids_, indexed [cell * number of entries + entry].
   * Set on rank 0 by ReportHullStatistics.
   */
  std::vector<std::uint64_t> hull_cell_values_;

  /// Wall time of each phase of the last Execute.
  PhaseTimings timings_;
  /// Flag set when Execute collects the data of the diagnostics file.
  bool write_diagnostics_ = false;
  /// Per-cell results of each physical source for the diagnostics file, on rank 0.
  std::vector<SourceDiagnostics> source_diagnostics_;

  unsigned int ell_max_ = 0;
  /// Integrate the leakages and volume integrals of the cells that share a vertex with a point
  /// source's cell exactly over direction instead of with spatial quadrature.
  bool exact_near_source_leakage_ = false;
  /**
   * Flag set when the ray-traced cells are corrected for conservation.
   * When unset, the ray-traced cells keep their projected flux and no cell balance is enforced.
   */
  bool conservation_correction_ = true;
  std::vector<Moment> moments_;
  std::vector<std::string> moment_names_;
  std::vector<std::vector<double>> accumulated_moments_;

  /**
   * Rate emitted into the domain by the sources.
   * It differs from source_strength_ when a source lies on reflecting planes.
   */
  double production_ = 0.;
  /// Strength of the whole physical sources.
  double source_strength_ = 0.0;
  double physical_removal_ = 0.;
  double reflected_removal_ = 0.;
  double out_flow_ = 0.;

public:
  static InputParameters GetInputParameters();
  static std::shared_ptr<UncollidedProblem> Create(const ParameterBlock& params);
};

} // namespace opensn
