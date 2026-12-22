// SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#pragma once

#include "framework/simd/simd_allocator.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep/scheduler/spmd_threadpool.h"
#include <cstddef>
#include <span>
#include <vector>

namespace opensn
{

struct UnitCellMatrices;
class CellLBSView;

/**
 * Estimate when a host sweep saves work by applying the mass matrix to source moments once.
 *
 * For a cell with n nodes, L moments and D directions, weighting once saves
 * n (n - 1) - n^2 L / D operations per direction and group. Require the saving to exceed
 * the n L operations for the moment-to-direction transform that remains in the sweep.
 * This gives D (n - 1) > L (n + D), which cannot hold for Galerkin quadrature (L = D).
 * When L < D, the smallest cell gives the most restrictive test.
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
 * Store the sum over j of M(i, j) q(j, m, first_group + g) at
 * (k * num_moments + m) * num_groups + g, where k = GetFirstNode() + i.
 * M is intV_shapeI_shapeJ and q comes from MapBlockDOF in the source block.
 * Workers own disjoint cell ranges and sum in increasing j, independently of thread count.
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
 * \param pool Optional persistent workers, so that repeated calls do not start threads.
 *        The call resizes it to `num_threads - 1` workers. It must be quiescent.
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
                               std::size_t num_threads,
                               SPMD_ThreadPool* pool = nullptr);

/**
 * One problem's host sweep chunks share this storage across groupsets.
 * Callers serialize Acquire and Release. A chunk holds the storage until its sweep ends.
 * Acquiring held storage for another chunk throws. The storage grows to the largest request and
 * stays allocated between sweeps until Free().
 */
class MassWeightedSourceStorage
{
public:
  /**
   * Create empty storage.
   *
   * \param num_threads Number of threads that compute the source. The result does not depend on it.
   */
  explicit MassWeightedSourceStorage(std::size_t num_threads) : num_threads_(num_threads) {}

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

  /**
   * Release the storage if the supplied holder currently has it.
   *
   * \param holder Identity passed to Acquire.
   */
  void Release(const void* holder);

  /**
   * Free the memory of the values and keep the workers. The next Acquire allocates it again.
   *
   * \throw std::logic_error If a sweep holds the storage.
   */
  void Free();

  /// Return the number of values that the storage has allocated.
  std::size_t GetSize() const noexcept { return values_.size(); }

  /// Return the number of threads that compute the source.
  std::size_t GetNumThreads() const noexcept { return num_threads_; }

  /// Return the workers that compute the source. The holder of the storage uses them.
  SPMD_ThreadPool& GetWorkers() noexcept { return workers_; }

  /**
   * Free the values and stop the workers when a solver has finished. Do nothing if a sweep holds
   * the storage, as it does after the sweep fails.
   *
   * \return Number of values that the storage had room for, or zero if a sweep holds it.
   */
  std::size_t FreeUnused()
  {
    if (holder_)
      return 0;
    workers_.Stop();
    const auto capacity = values_.capacity();
    Free();
    return capacity;
  }

private:
  SimdVector<double> values_;
  std::size_t num_threads_;
  SPMD_ThreadPool workers_;
  const void* holder_ = nullptr;
};

} // namespace opensn
