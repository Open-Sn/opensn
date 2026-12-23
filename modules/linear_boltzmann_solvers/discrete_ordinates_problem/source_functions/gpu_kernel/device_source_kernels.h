// SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#pragma once

#include "modules/linear_boltzmann_solvers/lbs_problem/device/carrier/material_source_plan.h"
#include "caribou/kernel.hpp"
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>

namespace opensn::gpu_kernel
{

/**
 * Return the number of production factors per material.
 * Each material stores the emission spectrum followed by the production weights.
 *
 * \param groups Number of energy groups.
 * \return Distance between the factors of consecutive materials.
 */
__CRB_DEVICE_FUNC__ std::size_t
ProductionFactorStride(std::size_t groups)
{
  return groups + groups;
}

/// Production tag for a nonfissile material.
constexpr unsigned char no_fission = 0;
/// Production tag for a dense group-to-group matrix.
constexpr unsigned char dense_fission = 1;
/// Production tag for a separable matrix.
constexpr unsigned char factored_fission = 2;

/**
 * Fission production of each material. kind[material] is no_fission, dense_fission (the
 * production matrix F, row-major groups x groups, at values + offsets[material]), or
 * factored_fission (F[g][gp] = a[g] b[gp] with a at factors + material * 2 groups and b after it).
 * kind is null when no material has fission.
 */
struct ProductionTables
{
  /// Production representation by material.
  const unsigned char* kind;
  /// Dense production matrices packed by material.
  const double* values;
  /// Material offsets into the production matrices.
  const std::size_t* offsets;
  /// Factors for materials with separable production.
  const double* factors;
};

/// Previous precursor inventory and emission coefficients of each material, by family then group.
struct PreviousPrecursorSource
{
  /// Previous precursor concentrations in device storage.
  const double* inventory = nullptr;
  /// Emission coefficient for each material, precursor family, and destination group.
  const double* coefficients = nullptr;
  /// Material offsets into the emission coefficient table.
  const std::size_t* offsets = nullptr;
  /// Number of precursor inventory values per node.
  std::size_t stride = 0;
};

/**
 * Scalar flux moments in the flux-moment layout.
 * The index of (node, moment, g) is
 * group_base[g] - block_offset + (node * moments + moment) * group_stride[g].
 */
struct FluxMoments
{
  /// Flux moment values in the groupset-blocked layout.
  const double* values;
  /// Index of node zero, moment zero for each group.
  const std::size_t* group_base;
  /// Stride between moments for each group.
  const std::size_t* group_stride;
  /// Index in the flux-moment layout of the first entry of `values`.
  std::size_t block_offset = 0;
};

/**
 * Sum w[gp] phi(gp) over the columns [0, first) and [end, groups) when `across`, and
 * [first, end) when `within`, in this order.
 *
 * \tparam I Index type.
 * \tparam scaled Whether to multiply each weight by `scale`.
 * \param w Weight of each group.
 * \param groups Number of energy groups.
 * \param first First group of the groupset.
 * \param end End of the group range of the groupset.
 * \param across Whether to add the groups outside the groupset.
 * \param within Whether to add the groups of the groupset.
 * \param phi_within Callable that returns the flux of a group of the groupset.
 * \param phi_across Callable that returns the flux of a group outside the groupset.
 * \param scale Factor of each weight, read only if `scaled` is true.
 * \return Weighted sum.
 */
template <class I, bool scaled = false, class Within, class Across>
__CRB_DEVICE_FUNC__ double
WeightedSum(const double* w,
            I groups,
            I first,
            I end,
            bool across,
            bool within,
            Within phi_within,
            Across phi_across,
            double scale = 1.0)
{
  const auto Weight = [&](I column)
  {
    if constexpr (scaled)
      return scale * w[column];
    else
      return w[column];
  };
  double value = 0.0;
  if (across)
  {
    for (I gp = 0; gp < first; ++gp)
      value += Weight(gp) * phi_across(gp);
    for (auto gp = end; gp < groups; ++gp)
      value += Weight(gp) * phi_across(gp);
  }
  if (within)
    for (auto gp = first; gp < end; ++gp)
      value += Weight(gp) * phi_within(gp);
  return value;
}

/// Views and settings for a device source launch.
struct SourceArguments
{
  /// Material index of each node.
  const std::size_t* material;
  /// Entry offsets for the packed transfer rows.
  const std::size_t* row_offsets;
  /// Source group index of each transfer entry.
  const unsigned int* columns;
  /// Coefficient of each transfer entry.
  const double* scattering;
  /// Within-groupset and diagonal entry ranges by transfer row.
  const DeviceSourceRowRanges* ranges;
  /// Scattering order of each flux moment.
  const unsigned int* ell;
  /// Flux-moment index of node 0, moment 0 of each group.
  const std::size_t* group_base;
  /// Stride between moments for each group.
  const std::size_t* group_stride;
  /// Input flux moments in device storage.
  const double* phi;
  /// Fixed-source moments in device storage when present.
  const double* fixed;
  /// Material production tables in device storage.
  ProductionTables production;
  /// Previous-precursor source data for a transient evaluation.
  PreviousPrecursorSource previous_precursors;
  /// Weighted production sum of each node, for materials with factored production.
  const double* production_sum;
  /// Scalar flux base for power-iteration fission when active.
  const double* pi_base;
  /// Device source-moment destination.
  double* q;
  /// Output size, moment, group and order counts, and groupset block offset.
  std::size_t count, moments, groups, orders, block_offset;
  /// First and last group indices of the destination groupset.
  unsigned int first, last;
  /// Scattering scopes, diagonal suppression, and fixed-source layout.
  bool across, within, suppress_diagonal, nodal_fixed;
  /// Fission scopes and whether to preserve the host source base.
  bool fission_across, fission_within, host_base;
  /// Multiplier for the fission source.
  double fission_scale;
  /// Flux-moment index of the first entry of `phi`, nonzero for a groupset-local input.
  std::size_t phi_offset = 0;
};

/**
 * Evaluate the scattering source of one output.
 *
 * \param a Source arguments.
 * \param row Transfer row of the material, scattering order, and destination group.
 * \param phi_within Callable that returns the flux of a group of the groupset.
 * \param phi_across Callable that returns the flux of a group outside the groupset.
 * \return Scattering source.
 */
template <class I, class Within, class Across>
__CRB_DEVICE_FUNC__ double
ScatterSum(const SourceArguments& a, I row, Within phi_within, Across phi_across)
{
  const auto begin = a.row_offsets[row];
  const auto size = static_cast<unsigned int>(a.row_offsets[row + 1] - begin);
  const auto ranges = a.ranges[row];
  const auto* columns = a.columns + begin;
  const auto* values = a.scattering + begin;
  double value = 0.0;
  if (a.across)
  {
    for (unsigned int e = 0; e < ranges.within_begin; ++e)
      value += values[e] * phi_across(columns[e]);
    for (auto e = ranges.within_end; e < size; ++e)
      value += values[e] * phi_across(columns[e]);
  }
  if (a.within)
  {
    if (a.suppress_diagonal)
    {
      for (auto e = ranges.within_begin; e < ranges.diagonal_begin; ++e)
        value += values[e] * phi_within(columns[e]);
      for (auto e = ranges.diagonal_end; e < ranges.within_end; ++e)
        value += values[e] * phi_within(columns[e]);
    }
    else
      for (auto e = ranges.within_begin; e < ranges.within_end; ++e)
        value += values[e] * phi_within(columns[e]);
  }
  return value;
}

/**
 * Evaluate one production row over [first, end) and its complement in WeightedSum order.
 * Only factored rows read sum. The PI base uses the full range and a single reader.
 *
 * \param production Production tables.
 * \param kind Production tag of the material.
 * \param material Material index.
 * \param g Destination group.
 * \param sum Weighted production sum of the node.
 * \param groups Number of energy groups.
 * \param first First group of the groupset.
 * \param end End of the group range of the groupset.
 * \param across Whether to add the groups outside the groupset.
 * \param within Whether to add the groups of the groupset.
 * \param phi_within Callable that returns the flux of a group of the groupset.
 * \param phi_across Callable that returns the flux of a group outside the groupset.
 * \return Fission source, zero for a nonfissile material.
 */
template <class I, class Within, class Across>
__CRB_DEVICE_FUNC__ double
EvaluateProduction(const ProductionTables& production,
                   unsigned char kind,
                   I material,
                   I g,
                   const double* sum,
                   I groups,
                   I first,
                   I end,
                   bool across,
                   bool within,
                   Within phi_within,
                   Across phi_across)
{
  if (kind == factored_fission)
  {
    const auto* factors =
      production.factors + std::size_t{material} * ProductionFactorStride(groups);
    // NOLINTNEXTLINE(clang-analyzer-core.NullDereference)
    const double value = factors[g] * *sum;
    if (std::isfinite(value) and
        (std::abs(factors[g]) <= 1.0 or std::abs(*sum) >= std::numeric_limits<double>::min()))
      return value;

    // Scale individual weights when factoring would overflow or lose subnormal terms.
    return WeightedSum<I, true>(
      factors + groups, groups, first, end, across, within, phi_within, phi_across, factors[g]);
  }
  if (kind == dense_fission)
    return WeightedSum<I>(production.values + production.offsets[material] +
                            static_cast<std::size_t>(g) * groups,
                          groups,
                          first,
                          end,
                          across,
                          within,
                          phi_within,
                          phi_across);
  return 0.0;
}

/**
 * Evaluate the fission source of one group at a node.
 *
 * \param a Source arguments.
 * \param material Material index of the node.
 * \param g Destination group.
 * \param sum Weighted production sum of the node, read only for factored production.
 * \param phi_within Callable that returns the flux of a group of the groupset.
 * \param phi_across Callable that returns the flux of a group outside the groupset.
 * \return Fission source, without the fission scale.
 */
template <class I, class Within, class Across>
__CRB_DEVICE_FUNC__ double
FissionSource(const SourceArguments& a,
              I material,
              I g,
              const double* sum,
              Within phi_within,
              Across phi_across)
{
  return EvaluateProduction<I>(a.production,
                               a.production.kind[material],
                               material,
                               g,
                               sum,
                               a.groups,
                               a.first,
                               a.last + I{1},
                               a.fission_across,
                               a.fission_within,
                               phi_within,
                               phi_across);
}

/**
 * Write the source of one output.
 *
 * \param a Source arguments.
 * \param index Index of the output in the source moments.
 * \param block_index `index` minus the groupset block offset.
 * \param node Local node index.
 * \param moment Moment index.
 * \param g Destination group.
 * \param material Material index of the node.
 * \param scatter Scattering source.
 * \param fission Fission source, without the fission scale.
 */
template <class I>
__CRB_DEVICE_FUNC__ void
StoreSource(const SourceArguments& a,
            I index,
            I block_index,
            I node,
            I moment,
            I g,
            I material,
            double scatter,
            double fission)
{
  double rhs = a.fixed and a.nodal_fixed ? a.fixed[block_index] : 0.0;
  if (a.fission_scale != 1.0)
    rhs += a.fission_scale * fission;
  rhs += scatter;
  if (a.fission_scale == 1.0)
    rhs += fission;
  const auto& previous = a.previous_precursors;
  if (moment == 0 and previous.inventory)
  {
    const auto begin = previous.offsets[material];
    const auto end = previous.offsets[static_cast<std::size_t>(material) + 1];
    const auto base = static_cast<std::size_t>(node) * previous.stride;
    for (auto entry = begin, family = std::size_t{0}; entry < end; entry += a.groups, ++family)
      rhs += previous.coefficients[entry + g] * previous.inventory[base + family];
  }
  if (a.host_base)
    rhs = a.q[index] + rhs;
  else if (a.pi_base and moment == 0)
    rhs = a.pi_base[node * a.groups + g] + rhs;
  if (a.fixed and not a.nodal_fixed and moment == 0)
    rhs += a.fixed[node * (a.last - a.first + I{1}) + g - a.first];
  a.q[index] = rhs;
}

/**
 * Compute the weighted production sum of each node with factored production, over the columns that
 * WeightedSum selects with `first`, `end`, `across` and `within`.
 *
 * \param index Execution index of the thread.
 * \param production Production tables.
 * \param materials Material index of each node.
 * \param phi Scalar flux moments.
 * \param sums Output with one value per node. Other nodes keep their values.
 * \param nodes Number of local nodes.
 * \param groups Number of energy groups.
 * \param moments Number of moments.
 * \param first First group of the groupset.
 * \param end End of the group range of the groupset.
 * \param across Whether to add the groups outside the groupset.
 * \param within Whether to add the groups of the groupset.
 */
template <class I>
__CRB_GLOBAL_FUNC__ void
ProductionSums(caribou::Index index,
               ProductionTables production,
               const std::size_t* materials,
               FluxMoments phi,
               // NOLINTNEXTLINE(readability-non-const-parameter)
               double* sums,
               I nodes,
               I groups,
               I moments,
               I first,
               I end,
               bool across,
               bool within)
{
  const I stride = index.get_global_range<0>();
  for (I node = index.get_global_id<0>(); node < nodes; node += stride)
  {
    const I material = materials[node];
    if (production.kind[material] != factored_fission)
      continue;
    const I node_moment = node * moments;
    const auto Read = [&](I gp)
    {
      return phi.values[static_cast<I>(phi.group_base[gp] - phi.block_offset) +
                        node_moment * static_cast<I>(phi.group_stride[gp])];
    };
    sums[node] =
      WeightedSum<I>(production.factors +
                       static_cast<std::size_t>(material) * ProductionFactorStride(groups) + groups,
                     groups,
                     first,
                     end,
                     across,
                     within,
                     Read,
                     Read);
  }
}

/**
 * Assemble one output (node, moment, g) per work item, with consecutive work items on
 * consecutive g. The output index in the groupset block is the work index, because the block is
 * stored [node][moment][group in groupset].
 *
 * \param index Execution index of the thread.
 * \param a Source arguments.
 */
template <class I>
__CRB_GLOBAL_FUNC__ void
AssembleRows(caribou::Index index, SourceArguments a)
{
  const I width = a.last - a.first + 1;
  const I moments = a.moments;
  const I groups = a.groups;
  const I first_work = index.get_global_id<0>();
  const I stride = index.get_global_range<0>();
  const I count = a.count;
  const I block_offset = a.block_offset;
  for (auto work = first_work; work < count; work += stride)
  {
    const I j = work % width;
    const I node_moment = work / width;
    const I moment = node_moment % moments;
    const I node = node_moment / moments;
    const I g = a.first + j;
    const I index = block_offset + work;
    const I material = a.material[node];
    // Unsigned wraparound cancels when subtracting the first group's offset.
    const I within_base = block_offset - a.phi_offset + node_moment * width - a.first;
    const auto PhiWithin = [&](I gp) { return a.phi[within_base + gp]; };
    const auto PhiAcross = [&](I gp)
    {
      return a
        .phi[static_cast<I>(a.group_base[gp]) + node_moment * static_cast<I>(a.group_stride[gp])];
    };

    double fission = 0.0;
    if (moment == 0 and a.production.kind)
      fission = FissionSource<I>(
        a, material, g, a.production_sum ? a.production_sum + node : nullptr, PhiWithin, PhiAcross);
    double scatter = 0.0;
    if (a.across or a.within)
      scatter =
        ScatterSum<I>(a, (material * a.orders + a.ell[moment]) * groups + g, PhiWithin, PhiAcross);
    StoreSource<I>(a, index, work, node, moment, g, material, scatter, fission);
  }
}

/// Tiles of nodes of one material for the tiled kernel.
struct TileArguments
{
  /// Local nodes, grouped by material.
  const unsigned int* nodes;
  /// First position in `nodes` of each tile.
  const unsigned int* start;
  /// Node count of each tile.
  const unsigned int* size;
  /// Material index of each tile.
  const unsigned int* material;
  /// Number of tiles.
  unsigned int tiles;
  /// Maximum nodes of a tile and shared-memory doubles per node of the flux tile.
  unsigned int tile_nodes, pitch;
  /// Flux columns that the source reads.
  bool read_within, read_across;
};

} // namespace opensn::gpu_kernel
