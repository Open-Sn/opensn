// SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/discrete_ordinates_problem.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/source_functions/source_function.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/source_functions/device_source_plan.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/source_functions/fixed_source_transfer.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/iterative_methods/wgs_context.h"
#include "modules/linear_boltzmann_solvers/lbs_problem/compute/lbs_compute.h"
#include "framework/utils/collective_error.h"
#include "modules/linear_boltzmann_solvers/lbs_problem/device/device_vector_mirror.h"
#include "framework/utils/caliper_scopes.h"
#include "framework/gpu/device_memory.h"
#include "framework/utils/error.h"
#include "caribou/device.hpp"
#include "caribou/event.hpp"
#include "caribou/kernel.hpp"
#include <algorithm>
#include <atomic>
#include <bit>
#include <cstdint>
#include <map>
#include <cmath>
#include <cstring>
#include <limits>
#include <optional>
#include <span>
#include <utility>

namespace opensn
{

namespace
{

template <class T>
caribou::DeviceMemory<T>
Upload(const std::vector<T>& values)
{
  if (values.empty())
    return {};
  caribou::DeviceMemory<T> device(values.size());
  caribou::copy(device, values, values.size());
  return device;
}

constexpr unsigned char no_fission = 0;
constexpr unsigned char dense_fission = 1;
constexpr unsigned char factored_fission = 2;

/// Distinct numbers for device source evaluations of all problems of the process. 0 is none.
std::atomic<std::uint64_t> source_evaluations{0};

/**
 * Fission production of each material. kind[material] is no_fission, dense_fission (the
 * production matrix F, row-major groups x groups, at values + offsets[material]), or
 * factored_fission (F[g][gp] = a[g] b[gp] with a at factors + material * 2 groups and b after it).
 * kind is null when no material has fission.
 */
struct ProductionTables
{
  const unsigned char* kind;
  const double* values;
  const std::size_t* offsets;
  const double* factors;
};

/// Scalar flux moments in the flux-moment layout. The index of (node, moment, g) is
/// group_base[g] + (node * moments + moment) * group_stride[g].
struct FluxMoments
{
  const double* values;
  const std::size_t* group_base;
  const std::size_t* group_stride;
};

/// Sum of w[gp] phi(gp) over the columns [0, first) and [end, groups) when `across`, and
/// [first, end) when `within`, in this order.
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
  const auto weight = [&](I column)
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
      value += weight(gp) * phi_across(gp);
    for (auto gp = end; gp < groups; ++gp)
      value += weight(gp) * phi_across(gp);
  }
  if (within)
    for (auto gp = first; gp < end; ++gp)
      value += weight(gp) * phi_within(gp);
  return value;
}

struct SourceArguments
{
  const std::size_t* material;
  const std::size_t* row_offsets;
  const unsigned int* columns;
  const double* scattering;
  const DeviceSourceRowRanges* ranges;
  const unsigned int* ell;
  /// Flux-moment index of node 0, moment 0 of each group, and its moment stride.
  const std::size_t* group_base;
  const std::size_t* group_stride;
  const double* phi;
  const double* fixed;
  ProductionTables production;
  /// Weighted production sum of each node, for materials with factored production.
  const double* production_sum;
  const double* pi_base;
  double* q;
  std::size_t count, moments, groups, orders, block_offset;
  unsigned int first, last;
  bool across, within, suppress_diagonal, nodal_fixed;
  bool fission_across, fission_within, host_base;
  double fission_scale;
  DiscreteOrdinatesProblem::DeviceSweepDestination destination;
};

/// Scattering source of one output from transfer row `row`. phi_within reads a column of the
/// groupset and phi_across a column of another groupset.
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

/// Fission source of group g of `material` at a node. `sum` points to the weighted production sum
/// of the node, read only for factored production.
template <class I, class Within, class Across>
__CRB_DEVICE_FUNC__ double
FissionSource(const SourceArguments& a,
              I material,
              I g,
              const double* sum,
              Within phi_within,
              Across phi_across)
{
  const I groups = a.groups;
  const auto kind = a.production.kind[material];
  if (kind == factored_fission)
  {
    // The row launch allocates sums for factored production. Tiles use shared memory.
    const auto* factors = a.production.factors + std::size_t{material} * 2 * groups;
    // NOLINTNEXTLINE(clang-analyzer-core.NullDereference)
    const double value = factors[g] * *sum;
    if (std::isfinite(value))
      return value;

    // The shared dot product can overflow before a factor less than one scales it down.
    return WeightedSum<I, true>(factors + groups,
                                groups,
                                a.first,
                                a.last + I{1},
                                a.fission_across,
                                a.fission_within,
                                phi_within,
                                phi_across,
                                factors[g]);
  }
  if (kind == dense_fission)
    return WeightedSum<I>(a.production.values + a.production.offsets[material] + g * groups,
                          groups,
                          a.first,
                          a.last + I{1},
                          a.fission_across,
                          a.fission_within,
                          phi_within,
                          phi_across);
  return 0.0;
}

/// Writes the source of one output. `block_index` is `index` minus the groupset block offset.
template <class I>
__CRB_DEVICE_FUNC__ void
StoreSource(const SourceArguments& a,
            I index,
            I block_index,
            I node,
            I moment,
            I g,
            double scatter,
            double fission)
{
  // Nodal fixed moments hold the groupset's block of the flux-moment layout.
  double rhs = a.fixed and a.nodal_fixed ? a.fixed[block_index] : 0.0;
  if (a.fission_scale != 1.0)
    rhs += a.fission_scale * fission;
  rhs += scatter;
  if (a.fission_scale == 1.0)
    rhs += fission;
  if (a.host_base)
    rhs = a.q[index] + rhs;
  else if (a.pi_base and moment == 0)
    rhs = a.pi_base[node * a.groups + g] + rhs;
  if (a.fixed and not a.nodal_fixed and moment == 0)
    rhs += a.fixed[node * (a.last - a.first + I{1}) + g - a.first];
  a.q[index] = rhs;
}

/// Clears the groupset's columns of the device outflow slice.
template <class I>
__CRB_DEVICE_FUNC__ void
ClearOutflow(const SourceArguments& a, I first_work, I stride, I width)
{
  const I count = a.destination.outflow.count;
  const I groups = a.groups;
  if (width == groups)
    for (auto i = first_work; i < count; i += stride)
      a.destination.outflow.data[i] = 0.0;
  else
    for (auto i = first_work; i < count; i += stride)
      a.destination.outflow.data[(i / width) * groups + a.first + i % width] = 0.0;
}

/// Weighted production sum of each node with factored production, over the columns that
/// WeightedSum selects with `first`, `end`, `across` and `within`.
template <class I>
__CRB_GLOBAL_FUNC__ void
ProductionSums(caribou::Index index,
               ProductionTables production,
               const std::size_t* materials,
               FluxMoments phi,
               // This kernel writes sums[node] for every factored material node.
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
    const auto read = [&](I gp)
    {
      return phi.values[static_cast<I>(phi.group_base[gp]) +
                        node_moment * static_cast<I>(phi.group_stride[gp])];
    };
    sums[node] = WeightedSum<I>(production.factors + material * 2 * groups + groups,
                                groups,
                                first,
                                end,
                                across,
                                within,
                                read,
                                read);
  }
}

/// Writes the scaled fission source of group g at a node to base[node * groups + g].
__CRB_GLOBAL_FUNC__ void
AssemblePIFissionBase(caribou::Index index,
                      ProductionTables production,
                      const std::size_t* materials,
                      FluxMoments phi,
                      const double* sums,
                      double* base,
                      std::size_t groups,
                      std::size_t moments,
                      std::size_t count,
                      double scale)
{
  const std::size_t stride = index.get_global_range<0>();
  for (std::size_t i = index.get_global_id<0>(); i < count; i += stride)
  {
    const auto node = i / groups;
    const auto g = i % groups;
    const auto material = materials[node];
    const auto kind = production.kind ? production.kind[material] : no_fission;
    double value = 0.0;
    const auto node_moment = node * moments;
    const auto read = [&](std::size_t gp)
    { return phi.values[phi.group_base[gp] + node_moment * phi.group_stride[gp]]; };
    if (kind == factored_fission)
    {
      const auto* factors = production.factors + material * 2 * groups;
      value = factors[g] * sums[node];
      if (not std::isfinite(value))
        value = WeightedSum<std::size_t, true>(
          factors + groups, groups, 0, groups, false, true, read, read, factors[g]);
    }
    else if (kind == dense_fission)
    {
      value =
        WeightedSum<std::size_t>(production.values + production.offsets[material] + g * groups,
                                 groups,
                                 0,
                                 groups,
                                 false,
                                 true,
                                 read,
                                 read);
    }
    base[i] = scale * value;
  }
}

/**
 * Row kernel: one output (node, moment, g) per work item, with consecutive work items on
 * consecutive g. The output index in the groupset block is the work index, because the block is
 * stored [node][moment][group in groupset].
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
  ClearOutflow<I>(a, first_work, stride, width);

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
    // The groupset's flux at this node and moment is contiguous, so its column gp is at an
    // affine index. Unsigned arithmetic wraps, so the subtraction of first is exact.
    const I within_base = block_offset + node_moment * width - a.first;
    const auto phi_within = [&](I gp) { return a.phi[within_base + gp]; };
    const auto phi_across = [&](I gp)
    {
      return a
        .phi[static_cast<I>(a.group_base[gp]) + node_moment * static_cast<I>(a.group_stride[gp])];
    };

    double fission = 0.0;
    if (moment == 0 and a.production.kind)
      fission = FissionSource<I>(a,
                                 material,
                                 g,
                                 a.production_sum ? a.production_sum + node : nullptr,
                                 phi_within,
                                 phi_across);
    double scatter = 0.0;
    if (a.across or a.within)
      scatter = ScatterSum<I>(
        a, (material * a.orders + a.ell[moment]) * groups + g, phi_within, phi_across);
    StoreSource<I>(a, index, work, node, moment, g, scatter, fission);
    if (a.destination.phi_to_clear)
      a.destination.phi_to_clear[index] = 0.0;
  }
}

/// Tiles of nodes of one material for the tiled kernel.
struct TileArguments
{
  /// Local nodes, grouped by material.
  const unsigned int* nodes;
  /// First position in `nodes`, node count, and material of each tile.
  const unsigned int* start;
  const unsigned int* size;
  const unsigned int* material;
  unsigned int tiles;
  /// Maximum nodes of a tile and shared-memory doubles per node of the flux tile.
  unsigned int tile_nodes, pitch;
  /// Flux columns that the source reads.
  bool read_within, read_across;
};

/**
 * Tiled kernel: one work-group per (tile, moment). The work-group loads the flux of the tile's
 * nodes at the moment into shared memory with contiguous reads, then consecutive work items take
 * consecutive nodes of one group g. All nodes of a tile have one material and the moment has one
 * Legendre order, so work items with the same g read the same transfer row at the same time.
 */
__CRB_GLOBAL_FUNC__ void
AssembleTiles(caribou::Index index, SourceArguments a, TileArguments t)
{
  using I = std::uint32_t;
  void* storage = index.get_shared_mem();
  auto* flux = static_cast<double*>(storage);
  auto* sums = flux + std::size_t{t.tile_nodes} * t.pitch;
  const I width = a.last - a.first + 1;
  const I moments = a.moments;
  const I groups = a.groups;
  const I block_offset = a.block_offset;
  const I thread = index.get_local_id<0>();
  const I threads = index.get_local_range<0>();
  {
    // Clears with contiguous writes over the whole grid.
    const I first_work = index.get_global_id<0>();
    const I stride = index.get_global_range<0>();
    ClearOutflow<I>(a, first_work, stride, width);
    if (a.destination.phi_to_clear)
      for (auto i = first_work; i < a.count; i += stride)
        a.destination.phi_to_clear[block_offset + i] = 0.0;
  }

  // Columns of the flux tile: all groups when the source reads other groupsets, else the
  // groupset's groups.
  const I columns = t.read_across ? groups : width;
  const I shift = t.read_across ? 0 : a.first;
  const I items = t.tiles * moments;
  for (I item = index.get_group<0>(); item < items; item += index.get_group_range<0>())
  {
    // Uniform in the work-group, so every work item reaches each barrier.
    const I tile = item / moments;
    const I moment = item % moments;
    const I start = t.start[tile];
    const I size = t.size[tile];
    const I material = t.material[tile];
    for (auto e = thread; e < size * columns; e += threads)
    {
      const I local = e / columns;
      const I column = e % columns;
      const I gp = column + shift;
      const bool in_groupset = gp >= a.first and gp <= a.last;
      if (in_groupset ? t.read_within : t.read_across)
      {
        const I node_moment = t.nodes[start + local] * moments + moment;
        flux[local * t.pitch + column] = a.phi[static_cast<I>(a.group_base[gp]) +
                                               node_moment * static_cast<I>(a.group_stride[gp])];
      }
    }
    index.sync_block();

    const auto kind = moment == 0 and a.production.kind ? a.production.kind[material] : no_fission;
    if (kind == factored_fission)
    {
      const auto* weights =
        a.production.factors + static_cast<std::size_t>(material * 2 * groups) + groups;
      for (auto local = thread; local < size; local += threads)
      {
        const auto read = [&](I gp) { return flux[local * t.pitch + gp - shift]; };
        sums[local] = WeightedSum<I>(
          weights, groups, a.first, a.last + I{1}, a.fission_across, a.fission_within, read, read);
      }
      index.sync_block();
    }

    for (auto output = thread; output < t.tile_nodes * width; output += threads)
    {
      const I local = output % t.tile_nodes;
      if (local >= size)
        continue;
      const I j = output / t.tile_nodes;
      const I g = a.first + j;
      const I node = t.nodes[start + local];
      const I block_index = (node * moments + moment) * width + j;
      const auto read = [&](I gp) { return flux[local * t.pitch + gp - shift]; };
      double fission = 0.0;
      if (kind != no_fission)
        fission = FissionSource<I>(a, material, g, sums + local, read, read);
      double scatter = 0.0;
      if (a.across or a.within)
        scatter = ScatterSum<I>(a, (material * a.orders + a.ell[moment]) * groups + g, read, read);
      StoreSource<I>(a, block_offset + block_index, block_index, node, moment, g, scatter, fission);
    }
    // The next item overwrites the tile.
    index.sync_block();
  }
}

/// Threads per block of the source kernels: eight NVIDIA warps or four AMD wavefronts. The kernels
/// are memory bound and loop over their work with a grid stride, so the value is a tuning value.
constexpr unsigned int source_block_size = 256;
constexpr std::size_t max_source_grid = 65535;

/// Grid size for a grid-stride source kernel. The 65535-block cap only limits the grid; it is below
/// every device limit for the x dimension (2^31 - 1 on CUDA).
unsigned int
SourceGridSize(std::size_t work)
{
  return static_cast<unsigned int>(
    std::min<std::size_t>(1 + (work - 1) / source_block_size, max_source_grid));
}

} // namespace

/// Owns buffers for the current problem layout. Uploads finish before a call returns. Kernels run
/// on the null stream. The sweep streams wait for them (see OrderSourceBeforeSweep).
class DeviceSource
{
public:
  explicit DeviceSource(const DiscreteOrdinatesProblem& problem)
  {
    DeviceMemoryScope memory_scope(DeviceMemoryCategory::SOURCES);
    const auto nodes = problem.GetLocalNodeCount();
    const auto groups = problem.GetNumGroups();
    const auto moments = problem.GetNumMoments();
    OpenSnLogicalErrorIf(groups == 0 or moments == 0 or
                           nodes > std::numeric_limits<std::size_t>::max() / sizeof(double) /
                                     groups / moments,
                         "Device source moment extent overflow.");
    extent_ = nodes * groups * moments;

    std::map<const MultiGroupXS*, std::size_t> material_ids;
    for (const auto& view : problem.GetCellTransportViews())
    {
      const auto* xs = &view.GetXS();
      if (material_ids.try_emplace(xs, materials_.size()).second)
        materials_.push_back(xs);
    }

    std::vector<std::size_t> node_material(nodes, materials_.size());
    const auto& views = problem.GetCellTransportViews();
    for (const auto& cell : problem.GetGrid()->GetLocalCells())
    {
      const auto& view = views.at(cell->local_id);
      const auto material = material_ids.at(&view.GetXS());
      for (int i = 0; i < view.GetNumNodes(); ++i)
      {
        const auto node = view.GetFirstNode() + i;
        OpenSnLogicalErrorIf(node >= nodes or node_material[node] != materials_.size(),
                             "Device source node layout mismatch.");
        node_material[node] = material;
      }
    }
    OpenSnLogicalErrorIf(std::ranges::find(node_material, materials_.size()) != node_material.end(),
                         "Device source has an unmapped node.");
    material_ = Upload(node_material);
    revisions_.resize(materials_.size());

    // Local nodes grouped by material, in increasing node order, for the tiles of the tiled kernel.
    material_nodes_.assign(materials_.size() + 1, 0);
    for (const auto material : node_material)
      ++material_nodes_[material + 1];
    for (std::size_t m = 0; m < materials_.size(); ++m)
      material_nodes_[m + 1] += material_nodes_[m];
    if (nodes <= std::numeric_limits<unsigned int>::max())
    {
      std::vector<unsigned int> order(nodes);
      auto next = material_nodes_;
      for (std::size_t node = 0; node < nodes; ++node)
        order[next[node_material[node]]++] = static_cast<unsigned int>(node);
      tile_order_ = Upload(order);
    }
    production_revisions_.resize(materials_.size());

    // The kernel indexes the flux moments through the flux-moment layout:
    // index(node, moment, g) = MapDOF(0, 0, g) + (node * moments + moment) * GetMomentStride(g).
    const auto& layout = problem.GetFluxMomentLayout();
    OpenSnLogicalErrorIf(layout.GetNumLocalUnknowns() != extent_ or
                           layout.GetNumLocalNodes() != nodes or
                           layout.GetNumMoments() != moments or layout.GetNumGroups() != groups,
                         "Device source flux-moment layout mismatch.");
    num_local_dofs_ = layout.GetNumLocalDOFs();
    std::vector<std::size_t> group_base(groups), group_stride(groups);
    for (unsigned int g = 0; g < groups; ++g)
    {
      group_base[g] = nodes > 0 ? layout.MapDOF(0, 0, g) : 0;
      group_stride[g] = layout.GetMomentStride(g);
    }
    group_base_ = Upload(group_base);
    group_stride_ = Upload(group_stride);
    flux_tokens_.assign(layout.GetNumBlocks(), 0);

    for (const auto& groupset : problem.GetGroupsets())
      for (const auto& moment : groupset.quadrature->GetMomentToHarmonicsIndexMap())
        orders_ = std::max(orders_, static_cast<std::size_t>(moment.ell) + 1);
    OpenSnLogicalErrorIf(orders_ == 0, "Device source has no scattering orders.");

    // 32-bit indices hold every flux-moment index, pad entries between blocks included, and every
    // work index of a grid-stride loop, the last work index plus the grid size included.
    const auto max_threads = max_source_grid * source_block_size;
    index32_ = nodes <= std::numeric_limits<unsigned int>::max() and
               num_local_dofs_ <= std::numeric_limits<std::uint32_t>::max() - max_threads;

    // Shared memory for one tile: at most the per-block limit without opt-in, and half of the
    // compute unit, so that two work-groups are resident and one loads its tile while the other
    // computes.
    const auto device = caribou::get_current_device();
    warp_ = caribou::get_warp_size();
    tile_bytes_ = std::min(caribou::get_shared_memory_per_block(device),
                           caribou::get_shared_memory_per_compute_unit(device) / 2);
  }

  void
  SetPIFissionBase(DiscreteOrdinatesProblem& problem, std::span<const double> input, double scale)
  {
    DeviceMemoryScope memory_scope(DeviceMemoryCategory::SOURCES);
    const auto groups = problem.GetNumGroups();
    const auto moments = problem.GetNumMoments();
    const auto count = extent_ / moments;
    auto& q = problem.GetQMomentsLocal();
    OpenSnLogicalErrorIf(input.size() != num_local_dofs_ or q.Size() != num_local_dofs_,
                         "PI fission source extent mismatch.");
    if (count != 0)
    {
      RefreshProduction(groups, UseDelayedNeutronProduction(problem), problem.IsAdjoint());
      if (phi_.size() == 0)
        phi_ = caribou::DeviceMemory<double>(num_local_dofs_);
      if (pi_base_.size() == 0)
        pi_base_ = caribou::DeviceMemory<double>(count);
      // The power iteration passes the owned storage of phi_old. Then the device copy of each
      // block is reused when its content token is current; otherwise all of the input is sent.
      const auto& phi_old = std::as_const(problem.GetPhiOldLocal());
      if (not phi_old.IsRedirected() and phi_old.Size() == num_local_dofs_ and
          phi_old.Data().data() == input.data())
        for (std::size_t b = 0; b < phi_old.GetNumBlocks(); ++b)
          AcquireFlux(phi_old, b);
      else
      {
        caribou::copy_h2d(phi_.get(), input.data(), num_local_dofs_);
        CountDeviceSourceUpload(DeviceSourceUpload::FLUX, num_local_dofs_ * sizeof(double));
        std::ranges::fill(flux_tokens_, 0);
      }
      auto stream = caribou::Stream::get_null_stream();
      const auto production = GetProduction();
      const FluxMoments phi{phi_.get(), group_base_.get(), group_stride_.get()};
      const auto nodes = count / groups;
      if (has_factored_)
        LaunchProductionSums(production, phi, nodes, groups, 0, groups, false, true, stream);
      caribou::KernelLauncher<AssemblePIFissionBase>(
        SourceGridSize(count), source_block_size, 0, stream)
        .launch_checked(production,
                        material_.get(),
                        phi,
                        production_sum_.get(),
                        pi_base_.get(),
                        groups,
                        moments,
                        count,
                        scale);
      // Acceleration and callers observing host Q see the same forcing as the sweep.
      pi_scalar_.resize(count);
      caribou::copy(pi_scalar_, pi_base_, count);
      const auto& layout = problem.GetFluxMomentLayout();
      problem.ZeroQMoments();
      const auto values = q.Data();
      for (std::size_t node = 0; node < count / groups; ++node)
        for (unsigned int g = 0; g < groups; ++g)
          values[layout.MapDOF(node, 0, g)] = pi_scalar_[node * groups + g];
    }
    pi_base_active_ = true;
  }

  void ClearPIFissionBase() { pi_base_active_ = false; }

  const double* ActivePIFissionBase() const { return pi_base_active_ ? pi_base_.get() : nullptr; }

  void CheckPIFissionBase(const DiscreteOrdinatesProblem& problem)
  {
    if (not pi_base_active_ or extent_ == 0)
      return;

    const auto& q = problem.GetQMomentsLocal();
    if (q.Size() != num_local_dofs_)
    {
      ClearPIFissionBase();
      return;
    }
    // Read each block in its current storage. The P0 moments hold the base and the others zero.
    const auto groups = problem.GetNumGroups();
    const auto moments = problem.GetNumMoments();
    const auto& layout = problem.GetFluxMomentLayout();
    const auto nodes = extent_ / moments / groups;
    for (unsigned int g = 0; g < groups; ++g)
    {
      const auto values = q.Block(layout.GetGroupBlock(g));
      for (std::size_t node = 0; node < nodes; ++node)
        for (unsigned int m = 0; m < moments; ++m)
          if (values[layout.MapBlockDOF(node, m, g)] !=
              (m == 0 ? pi_scalar_[node * groups + g] : 0.0))
          {
            ClearPIFissionBase();
            return;
          }
    }
  }

  void Assemble(DiscreteOrdinatesProblem& problem,
                const LBSGroupset& groupset,
                SourceFlags flags,
                const FixedSource* fixed,
                const DiscreteOrdinatesProblem::SweepPreparation& prepare,
                const double* pi_base,
                bool host_base,
                double fission_scale)
  {
    DeviceMemoryScope memory_scope(DeviceMemoryCategory::SOURCES);
    const auto groups = problem.GetNumGroups();
    const auto moments = problem.GetNumMoments();
    const auto& layout = problem.GetFluxMomentLayout();
    const auto block = problem.GetFluxBlock(groupset);
    const auto block_offset = layout.GetBlockOffset(block);
    const auto block_size = layout.GetBlockSize(block);
    const auto fixed_count = problem.GetOptions().use_src_moments
                               ? block_size
                               : extent_ / groups / moments * groupset.GetNumGroups();
    const auto& phi = problem.GetPhiOldLocal();
    auto* q = problem.GetSourceMomentsPinner();
    OpenSnLogicalErrorIf(phi.Size() != num_local_dofs_ or q->GetSize() != num_local_dofs_ or
                           problem.GetQMomentsLocal().Size() != num_local_dofs_ or
                           (fixed and fixed->values.size() != fixed_count) or
                           groupset.first_group > groupset.last_group or
                           groupset.last_group >= groups or
                           block_size != extent_ / groups * groupset.GetNumGroups(),
                         "Device source view extent mismatch.");
    if (extent_ == 0)
    {
      // No owned source nodes or boundary faces. Still prepare the local scheduler.
      OpenSnLogicalErrorIf(prepare(true).outflow.count != 0,
                           "A rank with no owned source nodes has device outflow storage.");
      return;
    }

    const bool across = (flags & APPLY_AGS_SCATTER_SOURCES) and groupset.GetNumGroups() != groups;
    const bool within = flags & APPLY_WGS_SCATTER_SOURCES;
    const bool fission_across =
      (flags & APPLY_AGS_FISSION_SOURCES) and groupset.GetNumGroups() != groups;
    const bool fission_within = flags & APPLY_WGS_FISSION_SOURCES;
    ProductionTables production{};
    if (fission_across or fission_within)
    {
      RefreshProduction(groups, UseDelayedNeutronProduction(problem), problem.IsAdjoint());
      production = GetProduction();
    }

    const auto groupset_index = static_cast<std::size_t>(
      std::ranges::find(problem.GetGroupsets(), groupset.id, &LBSGroupset::id) -
      problem.GetGroupsets().begin());
    if (across or within)
    {
      RefreshScattering(problem, groups, problem.IsAdjoint());
      RefreshHarmonics(groupset.quadrature->GetMomentToHarmonicsIndexMap(), moments);
    }
    const bool needs_phi = across or within or production.kind;
    // Flux columns that the source reads: the groupset's own block for within-groupset terms and
    // the other blocks for across-groupset terms.
    const bool read_within = within or (production.kind and fission_within);
    const bool read_across = across or (production.kind and fission_across);
    if (needs_phi and phi_.size() == 0)
      phi_ = caribou::DeviceMemory<double>(num_local_dofs_);
    {
      CaliperRegionScope transfer("GPUTransfer", CaliperGPUTransferScopeDepth());
      // Upload only the blocks of phi that the source reads. Read each block through its current
      // storage, because a solver may redirect it.
      if (needs_phi)
        for (std::size_t b = 0; b < phi.GetNumBlocks(); ++b)
          if (b == block ? read_within : read_across)
            AcquireFlux(phi, b);
      if (host_base)
        q->CopyBlockToDevice(block);
      if (fixed)
        AcquireFixed(*fixed);
    }
    const auto width = groupset.GetNumGroups();
    const auto count = extent_ / groups * width;
    const SourceArguments args{material_.get(),
                               offsets_.get(),
                               columns_.get(),
                               scattering_.get(),
                               ranges_.get(),
                               ell_.get(),
                               group_base_.get(),
                               group_stride_.get(),
                               phi_.get(),
                               fixed ? fixed_.get() : nullptr,
                               production,
                               nullptr,
                               pi_base,
                               q->GetDevicePtr(),
                               count,
                               moments,
                               groups,
                               orders_,
                               block_offset,
                               groupset.first_group,
                               groupset.last_group,
                               across,
                               within,
                               flags & SUPPRESS_WG_SCATTER,
                               problem.GetOptions().use_src_moments,
                               fission_across,
                               fission_within,
                               host_base,
                               fission_scale,
                               prepare(true)};
    const auto work = std::max(count, args.destination.outflow.count);
    const bool index32 =
      index32_ and args.destination.outflow.count <= std::numeric_limits<std::uint32_t>::max() -
                                                       max_source_grid * source_block_size;
    auto stream = caribou::Stream::get_null_stream();

    // The tiled kernel needs 32-bit indices and flux columns to share.
    const auto choice = GetDeviceSourceKernel();
    if (index32 and choice != DeviceSourceKernel::ROWS and (read_within or read_across))
    {
      const auto columns = read_across ? groups : width;
      // An odd row pitch puts the threads of a warp that read one column of consecutive nodes in
      // different banks. Each node also holds its production sum.
      const auto pitch = columns | 1U;
      const auto tile_nodes =
        DeviceSourceTileNodes(tile_bytes_, pitch + 1, warp_, source_block_size);
      if (tile_nodes != 0)
      {
        const auto tile_count = CountTiles(tile_nodes);
        const auto nodes = extent_ / groups / moments;
        const double lanes =
          std::min({static_cast<double>(warp_),
                    static_cast<double>(tile_nodes),
                    static_cast<double>(nodes) / static_cast<double>(tile_count)});
        if (choice == DeviceSourceKernel::TILES or
            UseDeviceSourceTiles(
              EntriesPerOutput(production.kind != nullptr,
                               groupset_index,
                               width,
                               groups,
                               moments,
                               across,
                               within,
                               fission_across,
                               fission_within),
              AccessesPerOutput(
                host_base, fixed != nullptr, args.nodal_fixed, pi_base != nullptr, moments),
              lanes))
        {
          const auto& tiles = GetTiles(tile_nodes);
          const TileArguments tile_args{tile_order_.get(),
                                        tiles.start.get(),
                                        tiles.size.get(),
                                        tiles.material.get(),
                                        static_cast<unsigned int>(tiles.count),
                                        tile_nodes,
                                        pitch,
                                        read_within,
                                        read_across};
          const auto shared = (std::size_t{pitch} + 1) * tile_nodes * sizeof(double);
          const auto groups_of_items =
            std::max<std::size_t>(tiles.count * moments, SourceGridSize(work));
          caribou::KernelLauncher<AssembleTiles>(
            static_cast<unsigned int>(std::min(groups_of_items, max_source_grid)),
            source_block_size,
            shared,
            stream)
            .launch_checked(args, tile_args);
          SetLastDeviceSourceKernel(DeviceSourceKernel::TILES);
          OrderSourceBeforeSweep(stream);
          return;
        }
      }
    }

    auto row_args = args;
    if (has_factored_ and production.kind)
    {
      const FluxMoments flux{phi_.get(), group_base_.get(), group_stride_.get()};
      LaunchProductionSums(production,
                           flux,
                           extent_ / groups / moments,
                           groups,
                           groupset.first_group,
                           groupset.last_group + 1,
                           fission_across,
                           fission_within,
                           stream);
      row_args.production_sum = production_sum_.get();
    }
    if (index32)
      caribou::KernelLauncher<AssembleRows<std::uint32_t>>(
        SourceGridSize(work), source_block_size, 0, stream)
        .launch_checked(row_args);
    else
      caribou::KernelLauncher<AssembleRows<std::size_t>>(
        SourceGridSize(work), source_block_size, 0, stream)
        .launch_checked(row_args);
    SetLastDeviceSourceKernel(DeviceSourceKernel::ROWS);
    OrderSourceBeforeSweep(stream);
  }

  std::vector<double>& ProjectedFixedSource()
  {
    projected_fixed_.assign(num_local_dofs_, 0.0);
    return projected_fixed_;
  }

  /**
   * Copies the swept flux of block `block` from the device flux of the sweep to the device copy of
   * phi_old, with the content token of the host phi_new block that the sweep result was just
   * downloaded to. A solver that then copies phi_new to phi_old with CopyBlockFrom gives phi_old
   * the same token, and the next source evaluation sends nothing. A redirected phi_new block has no
   * token, and the device copy is kept.
   */
  void CaptureFlux(DiscreteOrdinatesProblem& problem, std::size_t block)
  {
    const auto& phi_new = std::as_const(problem.GetPhiNewLocal());
    const auto token = phi_new.GetBlockRevision(block);
    if (phi_.size() == 0 or token == 0 or block >= flux_tokens_.size())
      return;
    const auto offset = phi_new.GetBlockOffset(block);
    const auto size = phi_new.GetBlockSize(block);
    OpenSnLogicalErrorIf(offset + size > num_local_dofs_ or
                           problem.GetPhiPinner()->GetSize() != num_local_dofs_,
                         "Device source flux capture extent mismatch.");
    auto stream = caribou::Stream::get_null_stream();
    caribou::copy_d2d(
      phi_.get() + offset, problem.GetPhiPinner()->GetDevicePtr() + offset, size, stream);
    flux_tokens_[block] = token;
  }

  /// Device copy of phi_old in the flux-moment layout, allocated on first use.
  double* DevicePhiOld()
  {
    if (phi_.size() == 0 and num_local_dofs_ != 0)
      phi_ = caribou::DeviceMemory<double>(num_local_dofs_);
    return phi_.get();
  }

  /**
   * Makes the work submitted to `stream` after this call start after the last source evaluation.
   * Does nothing when `waited` is that evaluation or there is none. See OrderSourceBeforeSweep.
   */
  void WaitBeforeSweep(caribou::Stream& stream, std::uint64_t& waited)
  {
    if (evaluation_ == 0 or waited == evaluation_)
      return;
    // OrderSourceBeforeSweep creates the event before it sets a nonzero evaluation.
    // NOLINTNEXTLINE(bugprone-unchecked-optional-access)
    stream.wait_event(*source_event_);
    waited = evaluation_;
    CountDeviceSourceWait(DeviceSourceWait::STREAM);
  }

  std::uint64_t GetFluxToken(std::size_t block) const { return flux_tokens_.at(block); }

  void SetFluxToken(std::size_t block, std::uint64_t token) { flux_tokens_.at(block) = token; }

private:
  /**
   * Orders the source kernels on `stream` before the sweep kernels, without a wait of the host.
   *
   * The source records an event on its stream after its last kernel. Each sweep stream waits for
   * the event before its first launch after the source (WaitBeforeSweep), so one record and one
   * wait per sweep stream replace a host wait. The PI fission base runs on the same stream before
   * the source kernels, so the event also covers it. Host reads of the source moments use copies on
   * the same stream, which run after the source.
   */
  void OrderSourceBeforeSweep(caribou::Stream& stream)
  {
    if (not source_event_)
      source_event_.emplace();
    stream.record_event(*source_event_);
    evaluation_ = ++source_evaluations;
    CountDeviceSourceWait(DeviceSourceWait::RECORD);
  }

  void AcquireFixed(const FixedSource& fixed)
  {
    if (fixed_transfer_.IsCurrent(fixed, fixed_.get()))
      return;
    const auto values = fixed.values;
    if (fixed_.size() < values.size())
      fixed_ = caribou::DeviceMemory<double>(values.size());
    caribou::copy_h2d(fixed_.get(), values.data(), values.size());
    CountDeviceSourceUpload(DeviceSourceUpload::FIXED, values.size() * sizeof(double));
    fixed_transfer_.Record(fixed);
  }

  /**
   * Makes block `block` of the device copy of phi_old equal to the current storage of the block.
   * Sends the block only when its content token differs from the token of the device copy or is
   * zero. Builds without NDEBUG compare the device copy with the host block when they skip the
   * send.
   */
  void AcquireFlux(const GroupsetBlockedVector& phi, std::size_t block)
  {
    const auto token = phi.GetBlockRevision(block);
    const auto values = phi.Block(block);
    if (token != 0 and token == flux_tokens_[block])
    {
#ifndef NDEBUG
      std::vector<double> device(values.size());
      if (not values.empty())
        caribou::copy_d2h(device.data(), phi_.get() + phi.GetBlockOffset(block), values.size());
      OpenSnLogicalErrorIf(not std::ranges::equal(device, values),
                           "The device copy of flux block " + std::to_string(block) +
                             " has the content token of the host block, but other values. A "
                             "mutable span was used after a later token read.");
#endif
      return;
    }
    if (not values.empty())
      caribou::copy_h2d(phi_.get() + phi.GetBlockOffset(block), values.data(), values.size());
    CountDeviceSourceUpload(DeviceSourceUpload::FLUX, values.size() * sizeof(double));
    flux_tokens_[block] = token;
  }

  ProductionTables GetProduction() const
  {
    if (production_kind_.size() == 0)
      return {};
    return {production_kind_.get(),
            production_.get(),
            production_offsets_.get(),
            production_factors_.get()};
  }

  /// Tiles of at most `tile_nodes` nodes of one material, built once for each tile size.
  struct Tiles
  {
    std::size_t count = 0;
    caribou::DeviceMemory<unsigned int> start, size, material;
  };

  std::size_t CountTiles(unsigned int tile_nodes) const
  {
    if (const auto cached = tiles_.find(tile_nodes); cached != tiles_.end())
      if (cached->second.count != 0)
        return cached->second.count;
    std::size_t count = 0;
    for (std::size_t m = 0; m < materials_.size(); ++m)
    {
      const auto nodes = material_nodes_[m + 1] - material_nodes_[m];
      count += nodes / tile_nodes + (nodes % tile_nodes != 0);
    }
    return count;
  }

  const Tiles& GetTiles(unsigned int tile_nodes)
  {
    auto& tiles = tiles_[tile_nodes];
    if (tiles.count != 0)
      return tiles;
    std::vector<unsigned int> start, size, material;
    for (std::size_t m = 0; m < materials_.size(); ++m)
      for (auto first = material_nodes_[m]; first < material_nodes_[m + 1]; first += tile_nodes)
      {
        start.push_back(static_cast<unsigned int>(first));
        size.push_back(static_cast<unsigned int>(
          std::min<std::size_t>(tile_nodes, material_nodes_[m + 1] - first)));
        material.push_back(static_cast<unsigned int>(m));
      }
    OpenSnLogicalErrorIf(start.empty(), "Device source tiles of a rank without nodes.");
    tiles.start = Upload(start);
    tiles.size = Upload(size);
    tiles.material = Upload(material);
    tiles.count = start.size();
    return tiles;
  }

  /**
   * Mean transfer and production entries that one output of the groupset reads: the scattering
   * row entries in the read ranges, weighted by the nodes of each material and the order of each
   * moment, and the production entries of the P0 outputs. A production entry has no column, so it
   * counts as 8/12 of a transfer entry.
   */
  double EntriesPerOutput(bool fission,
                          std::size_t groupset,
                          unsigned int width,
                          unsigned int groups,
                          unsigned int moments,
                          bool across,
                          bool within,
                          bool fission_across,
                          bool fission_within) const
  {
    const auto groupsets = packed_groupsets_.size();
    const auto fission_columns =
      (fission_within ? width : 0U) + (fission_across ? groups - width : 0U);
    double entries = 0.0;
    for (std::size_t m = 0; m < materials_.size(); ++m)
    {
      const auto nodes = static_cast<double>(material_nodes_[m + 1] - material_nodes_[m]);
      double row_entries = 0.0;
      if (across or within)
        for (unsigned int moment = 0; moment < moments; ++moment)
        {
          const auto index = (m * orders_ + moment_orders_[moment]) * groupsets + groupset;
          row_entries += (within ? static_cast<double>(row_within_[index]) : 0.0) +
                         (across ? static_cast<double>(row_across_[index]) : 0.0);
        }
      if (fission)
      {
        if (material_kind_[m] == dense_fission)
          row_entries += 8.0 / 12.0 * width * fission_columns;
        else if (material_kind_[m] == factored_fission)
          row_entries += 8.0 / 12.0 * (fission_columns + width);
      }
      entries += nodes * row_entries;
    }
    const auto nodes = static_cast<double>(material_nodes_.back());
    return entries / (nodes * moments * width);
  }

  /// Mean global accesses of one output other than the flux and transfer reads.
  static double AccessesPerOutput(
    bool host_base, bool fixed, bool nodal_fixed, bool pi_base, unsigned int moments)
  {
    double accesses = 1.0;
    if (host_base)
      accesses += 1.0;
    else if (pi_base)
      accesses += 1.0 / moments;
    if (fixed)
      accesses += nodal_fixed ? 1.0 : 1.0 / moments;
    return accesses;
  }

  void LaunchProductionSums(const ProductionTables& production,
                            const FluxMoments& phi,
                            std::size_t nodes,
                            unsigned int groups,
                            unsigned int first,
                            unsigned int end,
                            bool across,
                            bool within,
                            caribou::Stream& stream)
  {
    if (production_sum_.size() < nodes)
      production_sum_ = caribou::DeviceMemory<double>(nodes);
    const auto moments = static_cast<unsigned int>(extent_ / nodes / groups);
    if (index32_)
      caribou::KernelLauncher<ProductionSums<std::uint32_t>>(
        SourceGridSize(nodes), source_block_size, 0, stream)
        .launch_checked(production,
                        material_.get(),
                        phi,
                        production_sum_.get(),
                        static_cast<std::uint32_t>(nodes),
                        groups,
                        moments,
                        first,
                        end,
                        across,
                        within);
    else
      caribou::KernelLauncher<ProductionSums<std::size_t>>(
        SourceGridSize(nodes), source_block_size, 0, stream)
        .launch_checked(production,
                        material_.get(),
                        phi,
                        production_sum_.get(),
                        nodes,
                        std::size_t{groups},
                        std::size_t{moments},
                        std::size_t{first},
                        std::size_t{end},
                        across,
                        within);
  }

  void RefreshProduction(unsigned int groups, bool delayed, bool adjoint)
  {
    if (packed_production_adjoint_ == adjoint and packed_delayed_ == delayed and
        std::ranges::equal(
          materials_, production_revisions_, {}, &MultiGroupXS::GetTransferRevision))
      return;

    std::vector<std::size_t> offsets{0};
    std::vector<double> values;
    std::vector<double> spectrum(groups);
    std::vector<unsigned char> kind(materials_.size(), no_fission);
    const auto factors_per_material = std::size_t{2} * groups;
    std::vector<double> factors(materials_.size() * factors_per_material, 0.0);
    std::vector<double> matrix;
    for (std::size_t m = 0; m < materials_.size(); ++m)
    {
      const auto* xs = materials_[m];
      if (xs->IsFissionable())
      {
        const auto& prompt = xs->GetProductionMatrix(adjoint);
        const auto& nu_delayed = xs->GetNuDelayedSigmaF();
        const bool include_delayed = delayed and not xs->GetPrecursors().empty();
        OpenSnInvalidArgumentIf(prompt.size() < groups or
                                  (include_delayed and nu_delayed.size() < groups),
                                "Device fission cross sections have too few groups.");
        OpenSnLogicalErrorIf(groups > (values.max_size() - values.size()) / groups,
                             "Device fission table extent overflow.");

        if (include_delayed)
        {
          std::fill(spectrum.begin(), spectrum.end(), 0.0);
          for (const auto& family : xs->GetPrecursors())
          {
            OpenSnInvalidArgumentIf(family.emission_spectrum.size() < groups,
                                    "Device precursor spectrum has too few groups.");
            for (unsigned int g = 0; g < groups; ++g)
              spectrum[g] += family.fractional_yield * family.emission_spectrum[g];
          }
        }
        matrix.clear();
        for (unsigned int g = 0; g < groups; ++g)
        {
          OpenSnInvalidArgumentIf(prompt[g].size() < groups,
                                  "Device fission production row has too few groups.");
          for (unsigned int gp = 0; gp < groups; ++gp)
          {
            const double delayed_value =
              include_delayed ? spectrum[adjoint ? gp : g] * nu_delayed[adjoint ? g : gp] : 0.0;
            matrix.push_back(prompt[g][gp] + delayed_value);
          }
        }
        // A rank-one production matrix F = a b^T gives the fission source of a node in O(G):
        // one weighted sum b . phi, then a[g] times the sum.
        const std::span<double> material_factors(factors.data() + m * factors_per_material,
                                                 factors_per_material);
        if (FactorProductionMatrix(
              matrix, groups, material_factors.first(groups), material_factors.last(groups)))
          kind[m] = factored_fission;
        else
        {
          kind[m] = dense_fission;
          values.insert(values.end(), matrix.begin(), matrix.end());
        }
      }
      offsets.push_back(values.size());
    }
    const bool fission = std::ranges::any_of(kind, [](auto k) { return k != no_fission; });
    auto production = Upload(values);
    auto device_offsets = values.empty() ? caribou::DeviceMemory<std::size_t>{} : Upload(offsets);
    auto device_kind = fission ? Upload(kind) : caribou::DeviceMemory<unsigned char>{};
    has_factored_ = std::ranges::find(kind, factored_fission) != kind.end();
    auto device_factors = has_factored_ ? Upload(factors) : caribou::DeviceMemory<double>{};
    production_ = std::move(production);
    production_offsets_ = std::move(device_offsets);
    production_kind_ = std::move(device_kind);
    production_factors_ = std::move(device_factors);
    material_kind_ = std::move(kind);
    for (std::size_t i = 0; i < materials_.size(); ++i)
      production_revisions_[i] = materials_[i]->GetTransferRevision();
    packed_delayed_ = delayed;
    packed_production_adjoint_ = adjoint;
  }

  void RefreshScattering(const DiscreteOrdinatesProblem& problem, unsigned int groups, bool adjoint)
  {
    std::vector<std::pair<unsigned int, unsigned int>> groupsets;
    for (const auto& groupset : problem.GetGroupsets())
      groupsets.emplace_back(groupset.first_group, groupset.last_group);
    if (packed_adjoint_ == adjoint and groupsets == packed_groupsets_ and
        std::ranges::equal(materials_, revisions_, {}, &MultiGroupXS::GetTransferRevision))
      return;

    auto rows = PackDeviceSourceTransferRows(materials_, orders_, groups, groupsets, adjoint);
    auto offsets = Upload(rows.offsets);
    auto columns = Upload(rows.columns);
    auto values = Upload(rows.values);
    auto ranges = Upload(rows.ranges);
    offsets_ = std::move(offsets);
    columns_ = std::move(columns);
    scattering_ = std::move(values);
    ranges_ = std::move(ranges);
    row_within_ = std::move(rows.within_entries);
    row_across_ = std::move(rows.across_entries);
    packed_groupsets_ = std::move(groupsets);
    for (std::size_t i = 0; i < materials_.size(); ++i)
      revisions_[i] = materials_[i]->GetTransferRevision();
    packed_adjoint_ = adjoint;
  }

  void RefreshHarmonics(const std::vector<AngularQuadrature::HarmonicIndices>& map,
                        unsigned int moments)
  {
    OpenSnLogicalErrorIf(map.size() != moments, "Device source harmonic map extent mismatch.");
    if (harmonics_current_ and
        std::ranges::equal(map, moment_orders_, {}, &AngularQuadrature::HarmonicIndices::ell))
      return;

    harmonics_current_ = false;
    moment_orders_.resize(moments);
    for (std::size_t m = 0; m < moments; ++m)
    {
      OpenSnLogicalErrorIf(map[m].ell >= orders_, "Device source harmonic order out of range.");
      moment_orders_[m] = map[m].ell;
    }
    if (ell_.size() == 0)
      ell_ = caribou::DeviceMemory<unsigned int>(moments);
    caribou::copy(ell_, moment_orders_, moments);
    harmonics_current_ = true;
  }

  /// Local flux-moment unknowns, nodes x moments x groups.
  std::size_t extent_ = 0;
  std::size_t orders_ = 0;
  std::vector<const MultiGroupXS*> materials_;
  /// Entries of a whole flux-moment vector, the unknowns and the pad entries between blocks.
  std::size_t num_local_dofs_ = 0;
  std::vector<std::uint64_t> revisions_;
  std::vector<double> projected_fixed_;
  FixedSourceTransfer fixed_transfer_;
  std::vector<unsigned int> moment_orders_;
  caribou::DeviceMemory<std::size_t> material_, offsets_, group_base_, group_stride_;
  caribou::DeviceMemory<unsigned int> columns_, ell_;
  caribou::DeviceMemory<double> scattering_, phi_, fixed_;
  std::vector<std::uint64_t> production_revisions_;
  caribou::DeviceMemory<std::size_t> production_offsets_;
  caribou::DeviceMemory<double> production_, pi_base_;
  std::vector<double> pi_scalar_;

  // Transfer row ranges and entry counts of the packed groupsets.
  std::vector<std::pair<unsigned int, unsigned int>> packed_groupsets_;
  caribou::DeviceMemory<DeviceSourceRowRanges> ranges_;
  std::vector<std::uint64_t> row_within_, row_across_;
  // Production kind of each material, rank-one factors, and per-node production sums.
  std::vector<unsigned char> material_kind_;
  caribou::DeviceMemory<unsigned char> production_kind_;
  caribou::DeviceMemory<double> production_factors_, production_sum_;
  // Tiles: start of each material in the node order, the node order, and tiles by size.
  std::vector<std::size_t> material_nodes_;
  caribou::DeviceMemory<unsigned int> tile_order_;
  std::map<unsigned int, Tiles> tiles_;
  /// Content token of each block of the device copy of phi_old; 0 when unknown.
  std::vector<std::uint64_t> flux_tokens_;
  /// Event after the last source evaluation, and the number of that evaluation (0 before any).
  std::optional<caribou::Event> source_event_;
  std::uint64_t evaluation_ = 0;
  std::size_t tile_bytes_ = 0;
  unsigned int warp_ = 0;
  std::optional<bool> packed_adjoint_, packed_delayed_, packed_production_adjoint_;
  bool harmonics_current_ = false;
  bool pi_base_active_ = false;
  bool has_factored_ = false;
  bool index32_ = false;
};

ScopedRestore
DiscreteOrdinatesProblem::BeginDevicePIFissionSource(std::span<const double> phi, double scale)
{
  ScopedRestore scope(
    [this]
    {
      if (device_source_)
        device_source_->ClearPIFissionBase();
    });
  RunWithCollectiveErrors(
    [&]
    {
      if (not device_source_)
        device_source_ = std::make_shared<DeviceSource>(*this);
      device_source_->SetPIFissionBase(*this, phi, scale);
    });
  return scope;
}

void
DiscreteOrdinatesProblem::CaptureDeviceSweptFlux(const LBSGroupset& groupset)
{
  if (device_source_)
    device_source_->CaptureFlux(*this, GetFluxBlock(groupset));
}

double*
DiscreteOrdinatesProblem::GetDevicePhiOld()
{
  if (not device_source_)
    device_source_ = std::make_shared<DeviceSource>(*this);
  return device_source_->DevicePhiOld();
}

void
DiscreteOrdinatesProblem::WaitForDeviceSource(caribou::Stream& stream, std::uint64_t& waited)
{
  if (device_source_)
    device_source_->WaitBeforeSweep(stream, waited);
}

std::uint64_t
DiscreteOrdinatesProblem::GetDevicePhiOldRevision(std::size_t block) const
{
  return device_source_ ? device_source_->GetFluxToken(block) : 0;
}

void
DiscreteOrdinatesProblem::SetDevicePhiOldRevision(std::size_t block, std::uint64_t revision)
{
  if (not device_source_)
    device_source_ = std::make_shared<DeviceSource>(*this);
  device_source_->SetFluxToken(block, revision);
}

void
DiscreteOrdinatesProblem::CheckPIFissionSource()
{
  if (device_source_)
    device_source_->CheckPIFissionBase(*this);
}

bool
DiscreteOrdinatesProblem::TryDeviceSource(const LBSGroupset& groupset,
                                          SourceFlags flags,
                                          SourceFunction& source,
                                          const SweepPreparation& prepare,
                                          bool zero_base,
                                          double fission_scale)
{
  for (const auto& [block, xs] : GetBlockID2XSMap())
    OpenSnInvalidArgumentIf(xs->GetNumGroups() < num_groups_,
                            "Device source cross sections for block " + std::to_string(block) +
                              " have too few groups.");

  auto unsupported = flags;
  for (const auto flag : {APPLY_FIXED_SOURCES,
                          APPLY_WGS_SCATTER_SOURCES,
                          APPLY_AGS_SCATTER_SOURCES,
                          APPLY_WGS_FISSION_SOURCES,
                          APPLY_AGS_FISSION_SOURCES,
                          SUPPRESS_WG_SCATTER,
                          ZERO_INCOMING_DELAYED_PSI})
    unsupported.Unset(flag);
  if (not unsupported.Empty())
    return false;
  OpenSnLogicalErrorIf(num_groups_ == 0 or groupset.first_group > groupset.last_group or
                         groupset.last_group >= num_groups_,
                       "Device source groupset range mismatch.");
  // The sweep reads only the groupset's block of the source moments, in its current storage.
  const auto block = GetFluxBlock(groupset);
  const auto* pi_base =
    not zero_base and device_source_ ? device_source_->ActivePIFissionBase() : nullptr;
  const auto q = std::as_const(q_moments_local_).Block(block);
  const bool host_base = not zero_base and not pi_base and
                         std::ranges::any_of(q, [](double value) { return value != 0.0; });

  FixedSource fixed_source;
  const FixedSource* fixed = nullptr;
  if (flags & APPLY_FIXED_SOURCES)
  {
    if (options_.use_src_moments)
    {
      // The groupset's block of the external source moments, in the flux-moment layout. Its
      // revision tells the device source whether the device copy is current.
      const auto& layout = GetFluxMomentLayout();
      const auto& ext_src_moments = ext_src_moments_local_.Get();
      OpenSnLogicalErrorIf(ext_src_moments.size() != layout.GetNumLocalDOFs(),
                           "Device source external source moment extent mismatch.");
      fixed_source = {std::span<const double>(ext_src_moments)
                        .subspan(layout.GetBlockOffset(block), layout.GetBlockSize(block)),
                      ext_src_moments_local_.GetRevision(),
                      block};
      fixed = &fixed_source;
    }
    else if (not GetPointSources().empty() or not GetVolumetricSources().empty())
    {
      const auto has_function = [](const auto& object) { return object->HasFunction(); };
      if (std::ranges::any_of(GetPointSources(), has_function) or
          std::ranges::any_of(GetVolumetricSources(), has_function))
        return false;
      if (not device_source_)
        device_source_ = std::make_shared<DeviceSource>(*this);
      auto& projected = device_source_->ProjectedFixedSource();
      const auto& layout = GetFluxMomentLayout();
      source.AddAdditionalSources(groupset,
                                  GroupsetBlockedSpan<double>(std::span<double>(projected), layout),
                                  phi_old_local_.ConstBlocks(),
                                  flags);
      // Point and volumetric sources project only into the groupset's P0 moments. Compact them
      // to [node][group in groupset]. A destination never passes its source, so memmove in
      // increasing node order keeps every value.
      const auto width = groupset.GetNumGroups();
      const auto nodes = static_cast<std::size_t>(layout.GetNumLocalNodes());
      for (std::size_t node = 0; node < nodes; ++node)
      {
        const auto source_index = layout.MapDOF(node, 0, groupset.first_group);
        if (source_index != node * width)
          std::memmove(projected.data() + node * width,
                       projected.data() + source_index,
                       width * sizeof(double));
      }
      projected.resize(nodes * width);
      if (std::ranges::any_of(projected, [](double value) { return not std::isfinite(value); }))
        return false;
      // The projection has no revision; the device source compares it with the last values sent.
      fixed_source = {projected, 0, 0};
      fixed = &fixed_source;
    }
  }

  if (not device_source_)
    device_source_ = std::make_shared<DeviceSource>(*this);
  device_source_->Assemble(
    *this, groupset, flags, fixed, prepare, pi_base, host_base, fission_scale);
  return true;
}
} // namespace opensn
