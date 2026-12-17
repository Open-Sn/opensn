// SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#include "modules/linear_boltzmann_solvers/lbs_problem/device/carrier/material_source_plan.h"
#include "framework/materials/multi_group_xs/multi_group_xs.h"
#include "framework/utils/error.h"
#include <algorithm>
#include <bit>
#include <cmath>
#include <limits>
#include <set>
#include <string>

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
  if (const auto missing = std::ranges::find(materials, nullptr); missing != materials.end())
    OpenSnLogicalError("Device source transfer rows have no cross sections for material " +
                       std::to_string(missing - materials.begin()) + ".");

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
  std::vector<std::set<std::size_t>> inputs(groupsets.size());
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
        std::ranges::sort(row, {}, &std::pair<unsigned int, double>::first);
        OpenSnLogicalErrorIf(row.size() > std::numeric_limits<unsigned int>::max(),
                             "Device source transfer row has too many entries.");

        const auto [first, last] = groupsets[groupset_of[g]];
        const auto Position = [&row](unsigned int column)
        {
          return static_cast<unsigned int>(
            std::ranges::lower_bound(row, column, {}, &std::pair<unsigned int, double>::first) -
            row.begin());
        };
        DeviceSourceRowRanges ranges;
        ranges.within_begin = Position(first);
        ranges.diagonal_begin = Position(g);
        ranges.diagonal_end = Position(g + 1);
        ranges.within_end = Position(last + 1);
        result.ranges.push_back(ranges);

        const auto count = (material * orders + ell) * groupsets.size() + groupset_of[g];
        const auto within = ranges.within_end - ranges.within_begin;
        result.within_entries[count] += within;
        result.across_entries[count] += row.size() - within;
        for (const auto& [gp, value] : row)
        {
          inputs[groupset_of[g]].insert(groupset_of[gp]);
          result.columns.push_back(gp);
          result.values.push_back(value);
        }
        result.offsets.push_back(result.columns.size());
      }
  }
  for (const auto& input : inputs)
    result.scatter_inputs.emplace_back(input.begin(), input.end());
  return result;
}

void
PackDeviceProductionMatrix(const MultiGroupXS& xs,
                           unsigned int groups,
                           bool adjoint,
                           std::span<const double> delayed_spectrum,
                           std::vector<double>& matrix)
{
  const auto& prompt = xs.GetProductionMatrix(adjoint);
  const auto& nu_delayed = xs.GetNuDelayedSigmaF();
  const bool delayed = not delayed_spectrum.empty();
  OpenSnInvalidArgumentIf(
    groups == 0 or prompt.size() < groups or
      (delayed and (nu_delayed.size() < groups or delayed_spectrum.size() != groups)),
    "Device fission: the production matrix has " + std::to_string(prompt.size()) +
      " groups, nu-delayed fission " + std::to_string(nu_delayed.size()) +
      ", and the delayed spectrum " + std::to_string(delayed_spectrum.size()) +
      ", but the problem has " + std::to_string(groups) + ".");
  OpenSnLogicalErrorIf(groups > matrix.max_size() / groups,
                       "Device fission: the production table for " + std::to_string(groups) +
                         " groups is too large.");
  matrix.clear();
  matrix.reserve(std::size_t{groups} * groups);
  for (unsigned int g = 0; g < groups; ++g)
  {
    OpenSnInvalidArgumentIf(prompt[g].size() < groups,
                            "Device fission: row " + std::to_string(g) +
                              " of the production matrix has " + std::to_string(prompt[g].size()) +
                              " groups, but the problem has " + std::to_string(groups) + ".");
    for (unsigned int gp = 0; gp < groups; ++gp)
    {
      const double emission =
        delayed ? delayed_spectrum[adjoint ? gp : g] * nu_delayed[adjoint ? g : gp] : 0.0;
      matrix.push_back(prompt[g][gp] + emission);
    }
  }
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
                       "Device fission: a " + std::to_string(groups) +
                         "-group factorization got a matrix of " + std::to_string(matrix.size()) +
                         " values.");
  if (groups == 0)
    return true;
  std::size_t pivot = 0;
  for (std::size_t i = 0; i < matrix.size(); ++i)
  {
    if (not std::isfinite(matrix[i]) or std::fpclassify(matrix[i]) == FP_SUBNORMAL)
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
      const auto entry = matrix[std::size_t{g} * groups + gp];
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
  // A scattered access costs (32 - 8) / 12 extra transfer entries. See UseDeviceSourceTiles.
  constexpr double extra_entries_per_access = 2.0;
  return entries_per_output * (1.0 - 1.0 / lanes_per_row) >
         extra_entries_per_access * accesses_per_output;
}

} // namespace opensn
