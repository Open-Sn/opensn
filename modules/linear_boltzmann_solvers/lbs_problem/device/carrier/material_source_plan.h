// SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#pragma once

#include <cstddef>
#include <cstdint>
#include <span>
#include <utility>
#include <vector>

namespace opensn
{

class MultiGroupXS;

/**
 * Entry ranges of one packed transfer row S_ell(material)[g, :].
 * The ranges are relative to the first entry of the row. The columns of a packed row are in
 * increasing order, so the entries with a column in the groupset of g are [within_begin,
 * within_end), the entries with column g are [diagonal_begin, diagonal_end), and the other entries
 * are [0, within_begin) and [within_end, row size). The device source reads each range in one loop
 * with no test per entry.
 */
struct DeviceSourceRowRanges
{
  /// First entry in the within-groupset column range.
  unsigned int within_begin = 0;
  /// First entry for the destination group.
  unsigned int diagonal_begin = 0;
  /// End of the entries for the destination group.
  unsigned int diagonal_end = 0;
  /// End of the within-groupset column range.
  unsigned int within_end = 0;
};

/// Transfer rows of all materials packed for the device source, by material, ell, then g.
struct DeviceSourceTransferRows
{
  /// Start of each row in `columns` and `values`, followed by the total entry count.
  std::vector<std::size_t> offsets{0};
  /// Column gp of each entry, in increasing order within a row.
  std::vector<unsigned int> columns;
  /// S_ell(material)[g, gp] of each entry.
  std::vector<double> values;
  /// Ranges of each row.
  std::vector<DeviceSourceRowRanges> ranges;
  /**
   * Entry counts of the rows of each groupset: index (material * orders + ell) * groupsets + k
   * holds the sum over the groups g of groupset k of the within-groupset (or across-groupset)
   * entry count of row g.
   */
  std::vector<std::uint64_t> within_entries, across_entries;
  /// Sorted source groupset indices read by each destination groupset, across all materials and
  /// orders.
  std::vector<std::vector<std::size_t>> scatter_inputs;
};

/**
 * Pack the transfer rows of `materials` for orders 0 to `orders` - 1 and groups 0 to `groups` - 1.
 * `groupsets` holds the first and last group of each groupset; the groupsets must partition the
 * groups in order. Entries with a column at or above `groups` are not packed. The columns of each
 * row are sorted in increasing order, so a row sum is in a different order than in the host source
 * and the results can differ by round-off.
 *
 * \param materials Cross sections of each material.
 * \param orders Number of scattering orders.
 * \param groups Number of groups.
 * \param groupsets First and last group of each groupset.
 * \param adjoint Whether to pack the transposed transfer matrices.
 * \return Packed rows, their ranges, and their entry counts.
 * \throw std::logic_error If the input is inconsistent.
 */
DeviceSourceTransferRows
PackDeviceSourceTransferRows(const std::vector<const MultiGroupXS*>& materials,
                             std::size_t orders,
                             unsigned int groups,
                             const std::vector<std::pair<unsigned int, unsigned int>>& groupsets,
                             bool adjoint);

/**
 * Pack the represented production matrix by output row, transposed for an adjoint solve.
 * An empty delayed spectrum includes only prompt production. Otherwise the spectrum
 * includes the precursor yields and, for a transient, the time integration weights.
 *
 * \param xs Cross sections of the material.
 * \param groups Number of groups.
 * \param adjoint Whether to transpose the matrix.
 * \param delayed_spectrum Delayed emission by group, or empty.
 * \param matrix Receives groups * groups entries by output row.
 * \throw std::invalid_argument If the cross sections or the spectrum have too few groups.
 * \throw std::logic_error If the matrix is too large.
 */
void PackDeviceProductionMatrix(const MultiGroupXS& xs,
                                unsigned int groups,
                                bool adjoint,
                                std::span<const double> delayed_spectrum,
                                std::vector<double>& matrix);

/**
 * Get the relative tolerance with which FactorProductionMatrix accepts a rank-one factor.
 *
 * Cross-section data gives F[g][gp] = chi[g] nu_sigma_f[gp] with at most k = 3 roundings per entry
 * (the product, a scale such as a density or 1/k, and the sum of the prompt and delayed parts), so
 * F[g][gp] = c[g] d[gp] (1 + t) with |t| <= gamma_k = k u / (1 - k u) and u = 2^-53. The factor is
 * read from the pivot row q and column p: a[g] = F[g][p], b[gp] = F[q][gp] / F[q][p], with two more
 * roundings in a[g] b[gp]. With normal-range arithmetic, the first-order reconstruction error
 * is (4 gamma_k + 2 u) |F[g][gp]|, or 14 u for k = 3. The test uses 16 u, the next power of two.
 * If the computed factors cannot reconstruct the entries, for example because a ratio underflows,
 * the factor test can reject even a rank-one matrix. This tolerance bounds the reconstructed
 * coefficients. Evaluation also rounds the factored dot product and subsequent scaling.
 *
 * \return Relative tolerance of 16 u.
 */
double ProductionFactorTolerance();

/**
 * Find a[g] and b[gp] with matrix[g * groups + gp] = a[g] b[gp] for all g and gp, within
 * ProductionFactorTolerance relative to each entry, and with a[g] b[gp] = 0 exactly where the entry
 * is zero. The function rejects a matrix with a nonfinite or subnormal entry. Subnormal entries can
 * hide relative reconstruction error when the product rounds. A zero matrix has zero
 * factors.
 *
 * \param matrix Production matrix with groups * groups entries by output row.
 * \param groups Number of groups.
 * \param spectrum Receives a, with `groups` entries.
 * \param weights Receives b, with `groups` entries.
 * \return Whether the factor exists. If not, `spectrum` and `weights` are unspecified.
 * \throw std::logic_error If the size of a span does not match `groups`.
 */
bool FactorProductionMatrix(std::span<const double> matrix,
                            unsigned int groups,
                            std::span<double> spectrum,
                            std::span<double> weights);

/**
 * Compute the number of nodes in one tile of the tiled device source kernel.
 *
 * A work-group of `block` threads holds the scalar flux of a tile of nodes at one moment in shared
 * memory, `node_doubles` doubles per node. The tile uses at most `shared_bytes` bytes. A tile with
 * at least one warp of nodes has a multiple of `warp` nodes, so every warp holds whole rows of
 * nodes. A smaller tile has a power of two nodes, so a warp holds whole tiles.
 *
 * \param shared_bytes Shared memory available to a tile in bytes.
 * \param node_doubles Number of doubles stored for each node.
 * \param warp Number of lanes per warp.
 * \param block Number of threads per block.
 * \return Number of nodes, or zero when fewer than two nodes fit, because a tile of one node
 * shares no transfer row.
 * \throw std::logic_error If `node_doubles`, `warp`, or `block` is zero.
 */
unsigned int DeviceSourceTileNodes(std::size_t shared_bytes,
                                   unsigned int node_doubles,
                                   unsigned int warp,
                                   unsigned int block);

/**
 * Decide whether the tiled device source kernel moves less memory than the row kernel.
 *
 * The row kernel gives each thread one output (node, moment, g), with consecutive threads on
 * consecutive g. Each thread reads its own transfer row: `entries_per_output` entries of 12 bytes
 * (a value and a column), which threads of one warp do not share. The tiled kernel gives
 * consecutive threads consecutive nodes of one material at one moment, so `lanes_per_row` threads
 * of a warp read the same transfer row at the same time and share each transaction. Its other
 * global accesses per output (`accesses_per_output`: the source write, and reads of a host base,
 * fixed source, or fission base) are not contiguous and take one 32-byte sector each, against 8
 * bytes, a quarter sector, in the row kernel. The tiled kernel moves fewer sectors when
 *
 *   entries_per_output * (12 / 32) * (1 - 1 / lanes_per_row) > accesses_per_output * (1 - 8 / 32),
 *
 * that is, entries_per_output * (1 - 1 / lanes_per_row) > 2 accesses_per_output. Both kernels read
 * the same scalar flux: the tile loads it once per node and moment with contiguous reads, and the
 * row kernel reads it through the cache.
 *
 * The 32-byte sector is an estimate of the cache transfer unit. The choice affects only the speed:
 * both kernels build the same sources.
 *
 * \param entries_per_output Mean number of transfer entries read for each output.
 * \param accesses_per_output Mean number of other global accesses for each output.
 * \param lanes_per_row Number of threads of a warp that read the same transfer row.
 * \return Whether to use the tiled kernel.
 */
bool
UseDeviceSourceTiles(double entries_per_output, double accesses_per_output, double lanes_per_row);

} // namespace opensn
