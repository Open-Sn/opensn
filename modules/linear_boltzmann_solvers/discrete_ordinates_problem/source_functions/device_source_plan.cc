// SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/source_functions/device_source_plan.h"
#include "framework/materials/multi_group_xs/multi_group_xs.h"
#include "framework/utils/error.h"
#include <algorithm>
#include <array>
#include <atomic>
#include <bit>
#include <cmath>
#include <limits>

namespace opensn
{

DeviceSourceTransferRows
PackDeviceSourceTransferRows(const std::vector<const MultiGroupXS*>& materials,
                             std::size_t orders,
                             unsigned int groups,
                             const std::vector<std::pair<unsigned int, unsigned int>>& groupsets,
                             bool adjoint)
{
  OpenSnLogicalErrorIf(orders == 0 or groups == 0 or groupsets.empty(),
                       "Device source transfer rows need orders, groups and groupsets.");
  // Groupset of each group. The groupsets partition the groups in order.
  std::vector<std::size_t> groupset_of(groups);
  unsigned int next = 0;
  for (std::size_t k = 0; k < groupsets.size(); ++k)
  {
    const auto [first, last] = groupsets[k];
    OpenSnLogicalErrorIf(first != next or last < first or last >= groups,
                         "Device source groupsets do not partition the groups in order.");
    for (auto g = first; g <= last; ++g)
      groupset_of[g] = k;
    next = last + 1;
  }
  OpenSnLogicalErrorIf(next != groups, "Device source groupsets do not cover all groups.");
  OpenSnLogicalErrorIf(materials.size() > (std::numeric_limits<std::size_t>::max() - 1) / orders /
                                            groups / groupsets.size(),
                       "Device source scattering row extent overflow.");

  DeviceSourceTransferRows result;
  const auto rows = materials.size() * orders * groups;
  result.offsets.reserve(rows + 1);
  result.ranges.reserve(rows);
  result.within_entries.assign(materials.size() * orders * groupsets.size(), 0);
  result.across_entries.assign(result.within_entries.size(), 0);
  std::vector<std::pair<unsigned int, double>> row;
  for (std::size_t material = 0; material < materials.size(); ++material)
  {
    const auto& transfer = materials[material]->GetTransferMatrices(adjoint);
    for (std::size_t ell = 0; ell < orders; ++ell)
      for (unsigned int g = 0; g < groups; ++g)
      {
        row.clear();
        if (ell < transfer.size())
          for (const auto& [row_index, gp, value] : transfer[ell].Row(g))
            if (gp < groups)
              row.emplace_back(static_cast<unsigned int>(gp), value);
        // A sparse row has each column once, so the sort is a permutation.
        std::ranges::sort(row, {}, &std::pair<unsigned int, double>::first);
        OpenSnLogicalErrorIf(row.size() > std::numeric_limits<unsigned int>::max(),
                             "Device source transfer row has too many entries.");

        const auto [first, last] = groupsets[groupset_of[g]];
        const auto position = [&row](unsigned int column)
        {
          return static_cast<unsigned int>(
            std::ranges::lower_bound(row, column, {}, &std::pair<unsigned int, double>::first) -
            row.begin());
        };
        DeviceSourceRowRanges ranges;
        ranges.within_begin = position(first);
        ranges.diagonal_begin = position(g);
        ranges.diagonal_end = position(g + 1);
        ranges.within_end = position(last + 1);
        result.ranges.push_back(ranges);

        const auto count = (material * orders + ell) * groupsets.size() + groupset_of[g];
        const auto within = ranges.within_end - ranges.within_begin;
        result.within_entries[count] += within;
        result.across_entries[count] += row.size() - within;
        for (const auto& [gp, value] : row)
        {
          result.columns.push_back(gp);
          result.values.push_back(value);
        }
        result.offsets.push_back(result.columns.size());
      }
  }
  return result;
}

double
ProductionFactorTolerance()
{
  // 16 u with u = 2^-53, the unit roundoff of double.
  return 8.0 * std::numeric_limits<double>::epsilon();
}

bool
FactorProductionMatrix(std::span<const double> matrix,
                       unsigned int groups,
                       std::span<double> spectrum,
                       std::span<double> weights)
{
  OpenSnLogicalErrorIf(matrix.size() != std::size_t{groups} * groups or spectrum.size() != groups or
                         weights.size() != groups,
                       "Production factor extent mismatch.");
  if (groups == 0)
    return true;
  // Pivot on the entry of largest magnitude.
  std::size_t pivot = 0;
  for (std::size_t i = 0; i < matrix.size(); ++i)
  {
    if (not std::isfinite(matrix[i]))
      return false;
    if (std::abs(matrix[i]) > std::abs(matrix[pivot]))
      pivot = i;
  }
  const auto q = pivot / groups;
  const auto p = pivot % groups;
  const auto scale = matrix[pivot];
  if (scale == 0.0)
  {
    std::ranges::fill(spectrum, 0.0);
    std::ranges::fill(weights, 0.0);
    return true;
  }
  for (unsigned int g = 0; g < groups; ++g)
  {
    spectrum[g] = matrix[std::size_t{g} * groups + p];
    weights[g] = matrix[q * groups + g] / scale;
  }
  const auto tolerance = ProductionFactorTolerance();
  for (unsigned int g = 0; g < groups; ++g)
    for (unsigned int gp = 0; gp < groups; ++gp)
    {
      const auto entry = matrix[g * groups + gp];
      const auto product = spectrum[g] * weights[gp];
      if (not std::isfinite(product) or
          not(std::abs(entry - product) <= tolerance * std::abs(entry)))
        return false;
    }
  return true;
}

unsigned int
DeviceSourceTileNodes(std::size_t shared_bytes,
                      unsigned int node_doubles,
                      unsigned int warp,
                      unsigned int block)
{
  OpenSnLogicalErrorIf(warp == 0 or block == 0 or node_doubles == 0,
                       "Device source tile needs a warp, a block and a node size.");
  const auto node_bytes = std::size_t{node_doubles} * sizeof(double);
  const auto fit = std::min<std::size_t>(shared_bytes / node_bytes, block);
  if (fit < 2)
    return 0;
  if (fit >= warp)
    return static_cast<unsigned int>(fit - fit % warp);
  return static_cast<unsigned int>(std::bit_floor(fit));
}

bool
UseDeviceSourceTiles(double entries_per_output, double accesses_per_output, double lanes_per_row)
{
  if (not(lanes_per_row > 1.0))
    return false;
  return entries_per_output * (1.0 - 1.0 / lanes_per_row) > 2.0 * accesses_per_output;
}

namespace
{
std::atomic<DeviceSourceKernel> device_source_kernel{DeviceSourceKernel::AUTOMATIC};
std::atomic<DeviceSourceKernel> last_device_source_kernel{DeviceSourceKernel::AUTOMATIC};
std::array<std::atomic<std::uint64_t>, 2> device_source_uploads{};
std::array<std::atomic<std::uint64_t>, 2> device_source_waits{};
} // namespace

void
SetDeviceSourceKernel(DeviceSourceKernel kernel)
{
  device_source_kernel.store(kernel);
}

DeviceSourceKernel
GetDeviceSourceKernel()
{
  return device_source_kernel.load();
}

void
SetLastDeviceSourceKernel(DeviceSourceKernel kernel)
{
  last_device_source_kernel.store(kernel);
}

DeviceSourceKernel
GetLastDeviceSourceKernel()
{
  return last_device_source_kernel.load();
}

void
CountDeviceSourceUpload(DeviceSourceUpload kind, std::size_t bytes)
{
  device_source_uploads.at(static_cast<std::size_t>(kind)).fetch_add(bytes);
}

std::uint64_t
GetDeviceSourceUploadBytes(DeviceSourceUpload kind)
{
  return device_source_uploads.at(static_cast<std::size_t>(kind)).load();
}

void
ResetDeviceSourceUploads()
{
  for (auto& count : device_source_uploads)
    count.store(0);
}

void
CountDeviceSourceWait(DeviceSourceWait kind)
{
  device_source_waits.at(static_cast<std::size_t>(kind)).fetch_add(1);
}

std::uint64_t
GetDeviceSourceWaits(DeviceSourceWait kind)
{
  return device_source_waits.at(static_cast<std::size_t>(kind)).load();
}

void
ResetDeviceSourceWaits()
{
  for (auto& count : device_source_waits)
    count.store(0);
}

} // namespace opensn
