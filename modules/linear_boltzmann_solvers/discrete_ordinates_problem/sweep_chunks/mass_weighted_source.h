// SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#pragma once

#include "framework/simd/simd_allocator.h"
#include <cstddef>
#include <span>
#include <vector>

namespace opensn
{

struct UnitCellMatrices;
class CellLBSView;

/**
 * Return true if a host sweep is faster when it applies the cell mass matrix M one time to the
 * source moments. Otherwise the sweep applies M to the angular source of each direction.
 *
 * Count the multiply-adds of the source term for each cell, direction and group. The form for
 * each direction computes R q (n L) and then M times it (n^2). The other form computes M q one
 * time in each sweep (n^2 L, shared by the D directions). Then it computes R (M q) (n L) and adds
 * it to the right-hand side (n). Thus it saves n (n - 1) - n^2 L / D.
 *
 * The source term is not the main cost of the kernel. For each cell, direction and group, the R
 * product reads n L source values, and the flux-moment update adds to n L values. These loops
 * move data through memory, and the run time follows them. The mass product uses values in
 * registers. Thus the saving gives a real gain only if it is larger than the R product (n L),
 * which stays in each direction:
 *
 *   n (n - 1) - n^2 L / D > n L,   or   D (n - 1) > L (n + D).
 *
 * The rule compares two counts and has no tuned constant. If L < D, the difference of the two
 * sides grows with n. Thus the cell with the fewest nodes decides. A Galerkin quadrature has
 * L = D, so the rule is false for it.
 *
 * \param num_directions Number of directions D that the groupset sweep solves.
 * \param num_moments Number of flux moments L.
 * \param min_num_cell_nodes Smallest number of nodes n in a local cell.
 * \return True if D (n - 1) > L (n + D), otherwise false. False if n is zero.
 */
inline bool
MassWeightedSourceSavesWork(std::size_t num_directions,
                            std::size_t num_moments,
                            std::size_t min_num_cell_nodes)
{
  return min_num_cell_nodes > 0 and num_directions * (min_num_cell_nodes - 1) >
                                      num_moments * (min_num_cell_nodes + num_directions);
}

/**
 * Apply the mass matrix of each local cell to the source moments of a groupset.
 *
 * Entry (k * num_moments + m) * num_groups + g of `weighted_source` gets the sum over j of
 * M(i, j) q(j, m, first_group + g). Here node k is node i of the cell, M is the cell mass matrix
 * `intV_shapeI_shapeJ`, and q(j, m, g) is the source moment at `MapBlockDOF(j, m, g)` of the
 * groupset block. The node index k is the first node of the cell, `GetFirstNode()`, plus i.
 *
 * The threads compute contiguous ranges of cells. One thread computes each value, with the sum
 * over j in increasing order. Thus the result is bitwise the same for each thread count.
 *
 * \param unit_cell_matrices Unit cell matrices of the local cells, by cell local ID.
 * \param cell_transport_views Transport views of the local cells, by cell local ID.
 * \param source_moments Groupset block of the source moments, in the flux-moment layout of the
 *        transport views.
 * \param num_moments Number of moments L.
 * \param first_group First group of the groupset.
 * \param num_groups Number of groups G of the groupset.
 * \param weighted_source Output with at least (number of local nodes) * L * G values.
 * \param num_threads Number of threads. Zero or one computes on the calling thread.
 * \throw std::logic_error If the matrix and transport-view counts differ, either
 *        the moment or group count is zero, or `weighted_source` is too small.
 */
void ComputeMassWeightedSource(const std::vector<UnitCellMatrices>& unit_cell_matrices,
                               const std::vector<CellLBSView>& cell_transport_views,
                               std::span<const double> source_moments,
                               unsigned int num_moments,
                               unsigned int first_group,
                               std::size_t num_groups,
                               std::span<double> weighted_source,
                               std::size_t num_threads);

/**
 * Storage of the mass-weighted source, shared by the host sweep chunks of one problem.
 *
 * A host sweep chunk holds the storage from the start to the end of its sweep. The storage grows
 * to the largest size that a chunk requests and does not shrink. The host sweeps of a problem run
 * one at a time on the calling thread, so one storage is sufficient for all groupsets. If a later
 * change runs two sweeps of a problem at the same time, each chunk must have its own storage.
 * Acquire() detects that case and throws.
 */
class MassWeightedSourceStorage
{
public:
  /**
   * Hold the storage for a sweep.
   *
   * \param holder Identity of the sweep chunk that holds the storage.
   * \param size Number of values that the sweep needs.
   * \return The first `size` values of the storage. Their values are not specified.
   * \throw std::logic_error If another holder has the storage. After a sweep fails, its chunk
   *        keeps the storage until it starts a sweep again or releases it.
   */
  std::span<double> Acquire(const void* holder, std::size_t size);

  /// Release the storage if `holder` has it. Otherwise do nothing.
  void Release(const void* holder);

private:
  SimdVector<double> values_;
  const void* holder_ = nullptr;
};

} // namespace opensn
