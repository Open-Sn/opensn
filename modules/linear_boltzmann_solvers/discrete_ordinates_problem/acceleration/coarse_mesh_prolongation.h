// SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#pragma once

#include "framework/data_types/vector3.h"
#include <array>
#include <cstddef>
#include <cstdint>
#include <functional>
#include <map>
#include <vector>

namespace opensn
{
class Cell;
class CoarseMesh;
class Mesh;

/**
 * Returns the bounding box {min x, min y, min z, max x, max y, max z} of the fine-cell vertices of
 * each local coarse cell, by local ID. Collective.
 */
std::vector<std::array<double, 6>> ComputeCoarseCellBoxes(const Mesh& grid,
                                                          const CoarseMesh& coarse_mesh);

/// A point that carries the value of a coarse cell into the prolongation.
struct CoarseProlongationSite
{
  /// Position of the kernel center.
  Vector3 position;
  /// Per-group factor that multiplies the coarse value at this site. Empty means one.
  std::vector<double> factors;
};

/**
 * Continuous prolongation of coarse-cell values to points of the transport cells.
 *
 * Each coarse cell contributes a kernel at its centroid and at each of its extra sites, such as
 * points on boundary faces. The value at a point x is the partition of unity
 * `sum_s w_s(x) f_s v_s / sum_s w_s(x)`, where `v_s` is the value of the site's coarse cell,
 * `f_s` its factor and `w_s` the Wendland C2 kernel `(1 - r)^4 (4 r + 1)` of the scaled distance
 * `r = |(x - p_s) / R_s|`. The kernel radius `R_s` is `radius_factor` times the extent of the
 * coarse cell's bounding box along each axis. Axes along which no coarse cell has extent are
 * ignored. Where some kernel reaches x, the value depends only on x, so it is continuous across
 * coarse-cell faces, and it reproduces constants away from sites with factors. A point that no
 * kernel reaches takes the value of its own transport cell's coarse cell instead, so the
 * prolongation can jump there. A small radius factor can leave such points, for example where
 * coarse cells meet when the factor is 0.5. Prolong returns their number. A kernel radius of 1.5
 * coarse cells keeps the transition smooth on the coarse scale, which the stability of an additive
 * coarse correction needs on optically thick coarse cells.
 *
 * Construction gathers the centroid, bounding box and sites of every coarse cell to every rank,
 * like the coarse-cell data CoarseMesh replicates for global aggregation. Each evaluation
 * exchanges only the values of the coarse cells whose kernels reach local cells.
 */
class CoarseMeshProlongation
{
public:
  /**
   * Builds the kernels. Collective.
   *
   * \param grid Transport mesh.
   * \param coarse_mesh Coarse mesh of `grid`.
   * \param num_groups Number of values per coarse cell. It must be positive and the same on every
   *        rank.
   * \param local_sites Extra sites of each local coarse cell, indexed by local id. A site's
   *        factors are empty or have `num_groups` entries.
   * \param radius_factor Kernel radius in coarse-cell extents. Must be positive.
   * \throw std::invalid_argument On every rank, if any rank's input is invalid.
   */
  CoarseMeshProlongation(const Mesh& grid,
                         const CoarseMesh& coarse_mesh,
                         unsigned int num_groups,
                         const std::vector<std::vector<CoarseProlongationSite>>& local_sites,
                         double radius_factor);

  /**
   * Evaluates the prolongation at the points of every local transport cell. Collective.
   *
   * \param coarse_values Values of the local coarse cells, indexed by
   *        `local id * num_groups + group`.
   * \param points Returns the points of a local transport cell.
   * \param add Receives the value of each point and group: (cell local id, point index, group,
   *        value).
   * \return The number of local points that no kernel reaches. Those take the value of their own
   *         coarse cell.
   * \throw std::invalid_argument On every rank, if any rank's value vector has the wrong size.
   */
  std::size_t
  Prolong(const std::vector<double>& coarse_values,
          const std::function<std::vector<Vector3>(const Cell&)>& points,
          const std::function<void(std::uint32_t, std::size_t, unsigned int, double)>& add) const;

private:
  struct Site
  {
    Vector3 position;
    /// Kernel radius per axis. Zero means the axis is ignored.
    Vector3 radius;
    /// Index of the site's coarse cell among the values an evaluation gathers.
    std::size_t slot = 0;
    /// Offset of the site's factors in factors_, or -1 for a factor of one.
    std::ptrdiff_t factor_offset = -1;
  };

  static double Kernel(const Site& site, const Vector3& x);

  const Mesh& grid_;
  const CoarseMesh& coarse_mesh_;
  const unsigned int num_groups_;
  std::vector<Site> sites_;
  std::vector<double> factors_;
  /// Candidate sites of each coarse cell that owns a local transport cell.
  std::map<std::uint64_t, std::vector<std::size_t>> candidates_;
  /// Value slot of each coarse cell whose values an evaluation gathers.
  std::map<std::uint64_t, std::size_t> slots_;
  /// Per rank, the local ids of the coarse cells whose values it needs.
  std::map<int, std::vector<std::uint32_t>> send_local_ids_;
  /// Per rank, the slots that receive its values, in the order it sends them.
  std::map<int, std::vector<std::size_t>> receive_slots_;
};

} // namespace opensn
