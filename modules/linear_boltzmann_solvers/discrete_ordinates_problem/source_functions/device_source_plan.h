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
 * Entry ranges of one packed transfer row S_ell(material)[g, :], relative to the first entry of the
 * row. The columns of a packed row are in increasing order, so the entries with a column in the
 * groupset of g are [within_begin, within_end), the entries with column g are
 * [diagonal_begin, diagonal_end), and the other entries are [0, within_begin) and
 * [within_end, row size). The device source reads each range in one loop with no test per entry.
 */
struct DeviceSourceRowRanges
{
  unsigned int within_begin = 0;
  unsigned int diagonal_begin = 0;
  unsigned int diagonal_end = 0;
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
};

/**
 * Packs the transfer rows of `materials` for orders 0 to `orders` - 1 and groups 0 to `groups` - 1.
 * `groupsets` holds the first and last group of each groupset; the groupsets must partition the
 * groups in order. Entries with a column at or above `groups` are not packed. The columns of each
 * row are sorted in increasing order, so a row sum is in a different order than in the host source
 * and the results can differ by round-off. Throws std::logic_error on inconsistent input.
 */
DeviceSourceTransferRows
PackDeviceSourceTransferRows(const std::vector<const MultiGroupXS*>& materials,
                             std::size_t orders,
                             unsigned int groups,
                             const std::vector<std::pair<unsigned int, unsigned int>>& groupsets,
                             bool adjoint);

/**
 * Relative tolerance with which FactorProductionMatrix accepts a rank-one factor.
 *
 * Cross-section data gives F[g][gp] = chi[g] nu_sigma_f[gp] with at most k = 3 roundings per entry
 * (the product, a scale such as a density or 1/k, and the sum of the prompt and delayed parts), so
 * F[g][gp] = c[g] d[gp] (1 + t) with |t| <= gamma_k = k u / (1 - k u) and u = 2^-53. The factor is
 * read from the pivot row q and column p: a[g] = F[g][p], b[gp] = F[q][gp] / F[q][p], with two more
 * roundings in a[g] b[gp]. To first order, |F[g][gp] - a[g] b[gp]| <= (4 gamma_k + 2 u) |F[g][gp]|,
 * which is 14 u for k = 3. The tolerance is 16 u, the next power of two. The fission source
 * evaluated from the factor then differs from the matrix product by at most 16 u sum |F| |phi|,
 * which is not more than the rounding error bound gamma_G sum |F| |phi| of the G-term matrix
 * product itself for G >= 16.
 */
double ProductionFactorTolerance();

/**
 * Finds a[g] and b[gp] with matrix[g * groups + gp] = a[g] b[gp] for all g and gp, within
 * ProductionFactorTolerance relative to each entry, and with a[g] b[gp] = 0 exactly where the entry
 * is zero. Returns false, and leaves `spectrum` and `weights` unspecified, when there is no such
 * factor or when an entry is not finite. A zero matrix has the factor a = 0, b = 0.
 * `matrix` must have groups * groups entries and `spectrum` and `weights` groups entries each.
 */
bool FactorProductionMatrix(std::span<const double> matrix,
                            unsigned int groups,
                            std::span<double> spectrum,
                            std::span<double> weights);

/**
 * Number of nodes in one tile of the tiled device source kernel.
 *
 * A work-group of `block` threads holds the scalar flux of a tile of nodes at one moment in shared
 * memory, `node_doubles` doubles per node. The tile uses at most `shared_bytes` bytes. A tile with
 * at least one warp of nodes has a multiple of `warp` nodes, so every warp holds whole rows of
 * nodes. A smaller tile has a power of two nodes, so a warp holds whole tiles. Returns 0 when fewer
 * than two nodes fit, because a tile of one node shares no transfer row.
 */
unsigned int DeviceSourceTileNodes(std::size_t shared_bytes,
                                   unsigned int node_doubles,
                                   unsigned int warp,
                                   unsigned int block);

/**
 * Selects the tiled device source kernel over the row kernel by counted memory transactions.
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
 */
bool
UseDeviceSourceTiles(double entries_per_output, double accesses_per_output, double lanes_per_row);

/// Selection of the device source kernel.
enum class DeviceSourceKernel
{
  /// UseDeviceSourceTiles selects the kernel.
  AUTOMATIC,
  /// The row kernel.
  ROWS,
  /// The tiled kernel, where the tile shape allows it; otherwise the row kernel.
  TILES
};

/**
 * Overrides the device source kernel selection of this process, for tests and profiling. The
 * default is AUTOMATIC. All ranks must use the same value.
 */
void SetDeviceSourceKernel(DeviceSourceKernel kernel);

/// Returns the device source kernel selection of this process.
DeviceSourceKernel GetDeviceSourceKernel();

/// Records the kernel of the last device source evaluation of this process (ROWS or TILES).
void SetLastDeviceSourceKernel(DeviceSourceKernel kernel);

/// Returns the kernel of the last device source evaluation of this process, for tests. AUTOMATIC
/// before the first evaluation.
DeviceSourceKernel GetLastDeviceSourceKernel();

/// Host-to-device transfers of the device source.
enum class DeviceSourceUpload
{
  /// Scalar flux blocks (phi_old).
  FLUX,
  /// External source moments or projected point and volumetric sources.
  FIXED
};

/// Adds `bytes` to the transfer count of `kind` of this process.
void CountDeviceSourceUpload(DeviceSourceUpload kind, std::size_t bytes);

/// Bytes sent for `kind` since the last ResetDeviceSourceUploads, for tests and reports.
std::uint64_t GetDeviceSourceUploadBytes(DeviceSourceUpload kind);

/// Sets all transfer counts to zero.
void ResetDeviceSourceUploads();

/// Waits that order the device source before the sweep.
enum class DeviceSourceWait
{
  /// The source records its event.
  RECORD,
  /// A sweep stream waits for the event, once for each record.
  STREAM
};

/// Adds one to the count of `kind` of this process.
void CountDeviceSourceWait(DeviceSourceWait kind);

/// Count of `kind` since the last ResetDeviceSourceWaits, for tests and reports.
std::uint64_t GetDeviceSourceWaits(DeviceSourceWait kind);

/// Sets all wait counts to zero.
void ResetDeviceSourceWaits();

} // namespace opensn
