// SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#pragma once

#include "framework/data_types/vector3.h"
#include <cstddef>
#include <cstdint>
#include <map>
#include <memory>
#include <optional>
#include <vector>

namespace opensn
{
class Mesh;
class LogicalVolume;

struct CMFDFineFace
{
  uint64_t cell_id = 0;
  int cell_partition_id = 0;
  std::size_t face_index = 0;
  std::optional<uint64_t> neighbor_id;
  int neighbor_partition_id = 0;
};

/// Absolute first moments and weighted vertex-mean error for the centroid test.
/// The associated fine cell or fine face list supplies the number of terms.
struct CMFDCentroidMoments
{
  Vector3 absolute;
  double vertex_error = 0.0;
};

struct CMFDCoarseFace
{
  bool has_neighbor = false;
  uint64_t neighbor_id = 0;
  int neighbor_partition_id = 0;
  unsigned int neighbor_block_id = 0;
  Vector3 neighbor_centroid;
  Vector3 normal;
  Vector3 centroid;
  double area = 0.0;
  std::vector<CMFDFineFace> fine_faces;
  CMFDCentroidMoments moments;
  double neighbor_centroid_error = 0.0;
};

struct CMFDCoarseCell
{
  uint64_t global_id = 0;
  uint32_t local_id = 0;
  int partition_id = 0;
  unsigned int block_id = 0;
  Vector3 centroid;
  double volume = 0.0;
  std::vector<uint64_t> fine_cell_ids;
  std::vector<CMFDCoarseFace> faces;
  CMFDCentroidMoments moments;
};

struct CMFDLocalFineCellMembership
{
  uint64_t fine_cell_id = 0;
  uint64_t coarse_cell_id = 0;
  int coarse_cell_partition_id = 0;
};

/**
 * Global geometry diagnostics of a Cartesian or reactor-lattice overlay coarse mesh.
 *
 * Every rank holds the same values. An interface fine face separates fine cells assigned to
 * different overlay regions. It conforms when the two regions differ by one interval along one axis
 * and every face vertex lies on the overlay plane between them.
 */
struct CMFDOverlayDiagnostics
{
  /// Fine faces that separate two different overlay regions.
  std::size_t num_interface_faces = 0;
  /// Interface fine faces that do not lie on an overlay plane.
  std::size_t num_nonconforming_faces = 0;
  /// Total area of the interface fine faces.
  double interface_area = 0.0;
  /// Total area of the nonconforming interface fine faces.
  double nonconforming_area = 0.0;
  /// Occupied overlay intervals narrower than the sliver fraction of their axis median.
  std::size_t num_thin_intervals = 0;
  /// Smallest ratio of an occupied interval width to the median occupied width of its axis.
  double min_interval_width_ratio = 1.0;
};

class CMFDCoarseMesh
{
public:
  const std::vector<CMFDCoarseCell>& LocalCells() const { return local_cells_; }
  const std::vector<CMFDLocalFineCellMembership>& LocalFineCellMemberships() const
  {
    return local_fine_cell_memberships_;
  }
  const std::map<uint64_t, uint64_t>& FineToCoarseCellMap() const { return fine_to_coarse_cell_; }
  const CMFDCoarseCell& LocalCell(uint32_t local_id) const { return local_cells_.at(local_id); }
  const CMFDCoarseCell& LocalCellFromGlobalID(uint64_t coarse_cell_global_id) const;

  bool HasCoarseCell(uint64_t fine_cell_global_id) const;
  bool HasLocalCoarseCell(uint64_t coarse_cell_global_id) const;
  uint64_t MapFineCell(uint64_t fine_cell_global_id) const;

  size_t NumLocalCells() const { return local_cells_.size(); }
  size_t NumGlobalCells() const { return num_global_cells_; }
  /**
   * Number of sides of interior coarse faces on which both coarse-cell centroids lie, summed over
   * all ranks. Such a face, between two nonconvex coarse cells, has no diffusion distance. A face
   * side counts when each cell-to-face distance in the 1-norm is at most the sum of the
   * two centroid error bounds. These cover vertex averaging and weighted aggregation
   * with the fine mesh volumes and areas as given. Collective.
   * The bounds use N. J. Higham, Accuracy and Stability of Numerical Algorithms, 2nd ed.,
   * SIAM, Philadelphia, 2002, Sec. 3.1, Lemma 3.1 and Sec. 4.2, Algorithm 4.1 and the
   * argument from (4.1) immediately after (4.4).
   */
  size_t CountFacesWithBothCentroidsOnFace() const;
  /// Geometry diagnostics of a Cartesian or reactor-lattice overlay. Empty for other coarse meshes.
  const std::optional<CMFDOverlayDiagnostics>& OverlayDiagnostics() const
  {
    return overlay_diagnostics_;
  }

  /// Occupied overlay intervals narrower than this fraction of their axis median are reported.
  static constexpr double overlay_sliver_fraction = 0.1;

private:
  /// Number of weighted averages along a path from a fine entity to its coarse centroid.
  std::size_t centroid_levels_ = 1;
  void AddLocalCell(CMFDCoarseCell&& coarse_cell);
  void AddLocalFineCellMembership(uint64_t fine_cell_id,
                                  uint64_t coarse_cell_id,
                                  int coarse_cell_partition_id);
  void BuildExteriorFaces(const Mesh& grid);
  static CMFDCoarseMesh BuildOverlay(const Mesh& grid,
                                     const std::map<uint64_t, uint64_t>& local_cell_keys);

  std::vector<CMFDCoarseCell> local_cells_;
  std::vector<CMFDLocalFineCellMembership> local_fine_cell_memberships_;
  std::map<uint64_t, uint64_t> fine_to_coarse_cell_;
  std::map<uint64_t, uint32_t> coarse_to_local_cell_;
  std::size_t num_global_cells_ = 0;
  std::optional<CMFDOverlayDiagnostics> overlay_diagnostics_;

public:
  static CMFDCoarseMesh BuildIdentity(const Mesh& grid);
  /**
   * Build connected aggregates of local fine cells that do not cross MPI rank boundaries.
   *
   * Collective.
   *
   * \param grid Transport mesh.
   * \param target_fine_cells_per_coarse_cell Maximum number of fine cells per aggregate.
   * \param allow_mixed_materials Whether an aggregate may cross material-block boundaries.
   * \return The coarse mesh.
   * \throw std::invalid_argument If target_fine_cells_per_coarse_cell is zero.
   */
  static CMFDCoarseMesh BuildLocalAggregation(const Mesh& grid,
                                              std::size_t target_fine_cells_per_coarse_cell,
                                              bool allow_mixed_materials = false);
  /**
   * Build connected aggregates of fine cells that may span MPI ranks.
   *
   * Collective.
   *
   * \param grid Transport mesh.
   * \param target_fine_cells_per_coarse_cell Target number of fine cells per aggregate. Rank-local
   *        aggregates hold at most this many. An undersized aggregate is then merged with one
   *        same-block neighbor, so a merged aggregate holds fewer than twice the target.
   * \param allow_mixed_materials Whether an aggregate may cross material-block boundaries.
   * \return The coarse mesh.
   * \throw std::invalid_argument If target_fine_cells_per_coarse_cell is zero.
   */
  static CMFDCoarseMesh BuildGlobalAggregation(const Mesh& grid,
                                               std::size_t target_fine_cells_per_coarse_cell,
                                               bool allow_mixed_materials = false);
  /**
   * Builds decomposition-independent coarse regions from logical volumes.
   *
   * Fine cells are classified by centroid and must match exactly one volume. Each logical-volume
   * region is split only by face-connected component. A region may contain several material block
   * IDs, whose coefficients CMFDAcceleration homogenizes. Collective.
   *
   * \throw std::invalid_argument If no logical volume is given or one is null.
   * \throw std::logic_error On every rank, if a fine-cell centroid lies in no volume or in more
   *        than one.
   */
  static CMFDCoarseMesh
  BuildLogicalVolumeOverlay(const Mesh& grid,
                            const std::vector<std::shared_ptr<LogicalVolume>>& logical_volumes);
  /**
   * Build decomposition-independent coarse regions from Cartesian intervals.
   *
   * A fine cell belongs to the interval that contains its centroid. Intervals are half open, except
   * that the last interval of an axis includes its upper edge. An empty edge array leaves that axis
   * unbounded. Each region is split only by face-connected component. The result carries
   * OverlayDiagnostics(). Collective.
   *
   * \throw std::invalid_argument If no edge array is given or an edge array is invalid.
   * \throw std::logic_error On every rank, if a fine-cell centroid lies outside the given edges.
   */
  static CMFDCoarseMesh BuildCartesianOverlay(const Mesh& grid,
                                              const std::vector<double>& x_edges,
                                              const std::vector<double>& y_edges,
                                              const std::vector<double>& z_edges);
};

} // namespace opensn
