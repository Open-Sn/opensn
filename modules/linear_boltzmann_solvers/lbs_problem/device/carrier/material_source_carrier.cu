// SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#include "modules/linear_boltzmann_solvers/lbs_problem/device/carrier/material_source_carrier.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/discrete_ordinates_problem.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/source_functions/gpu_kernel/device_source_kernels.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/source_functions/source_function.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/source_functions/transient_source_function.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/iterative_methods/wgs_context.h"
#include "modules/linear_boltzmann_solvers/lbs_problem/compute/lbs_compute.h"
#include "modules/linear_boltzmann_solvers/lbs_problem/device/device_vector_mirror.h"
#include "modules/linear_boltzmann_solvers/lbs_problem/outflow/outflow_launch_geometry.h"
#include "framework/utils/caliper_scopes.h"
#include "framework/utils/error.h"
#include "caribou/device.hpp"
#include "caribou/kernel.hpp"
#include <algorithm>
#include <atomic>
#include <cstdint>
#include <map>
#include <limits>
#include <optional>
#include <span>
#include <stdexcept>
#include <string>
#include <utility>

namespace opensn
{

using gpu_kernel::AssembleRows;
using gpu_kernel::dense_fission;
using gpu_kernel::EvaluateProduction;
using gpu_kernel::factored_fission;
using gpu_kernel::FissionSource;
using gpu_kernel::FluxMoments;
using gpu_kernel::no_fission;
using gpu_kernel::PreviousPrecursorSource;
using gpu_kernel::ProductionFactorStride;
using gpu_kernel::ProductionSums;
using gpu_kernel::ProductionTables;
using gpu_kernel::ScatterSum;
using gpu_kernel::SourceArguments;
using gpu_kernel::StoreSource;
using gpu_kernel::TileArguments;
using gpu_kernel::WeightedSum;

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

std::atomic<std::uint64_t> source_evaluations{0};

/// Write the scaled fission source of group g at a node to base[node * groups + g].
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
    const auto node_moment = node * moments;
    const auto Read = [&](std::size_t gp)
    { return phi.values[phi.group_base[gp] + node_moment * phi.group_stride[gp]]; };
    const double value = EvaluateProduction<std::size_t>(production,
                                                         kind,
                                                         material,
                                                         g,
                                                         sums ? sums + node : nullptr,
                                                         groups,
                                                         0,
                                                         groups,
                                                         false,
                                                         true,
                                                         Read,
                                                         Read);
    base[i] = scale * value;
  }
}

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
        flux[local * t.pitch + column] = a.phi[static_cast<I>(a.group_base[gp] - a.phi_offset) +
                                               node_moment * static_cast<I>(a.group_stride[gp])];
      }
    }
    index.sync_block();

    const auto kind = moment == 0 and a.production.kind ? a.production.kind[material] : no_fission;
    if (kind == factored_fission)
    {
      const auto* weights = a.production.factors +
                            static_cast<std::size_t>(material) * ProductionFactorStride(groups) +
                            groups;
      for (auto local = thread; local < size; local += threads)
      {
        const auto Read = [&](I gp) { return flux[local * t.pitch + gp - shift]; };
        sums[local] = WeightedSum<I>(
          weights, groups, a.first, a.last + I{1}, a.fission_across, a.fission_within, Read, Read);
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
      const auto Read = [&](I gp) { return flux[local * t.pitch + gp - shift]; };
      double fission = 0.0;
      if (kind != no_fission)
        fission = FissionSource<I>(a, material, g, sums + local, Read, Read);
      double scatter = 0.0;
      if (a.across or a.within)
        scatter = ScatterSum<I>(a, (material * a.orders + a.ell[moment]) * groups + g, Read, Read);
      StoreSource<I>(
        a, block_offset + block_index, block_index, node, moment, g, material, scatter, fission);
    }
    index.sync_block();
  }
}

} // namespace

MaterialSourceCarrier::MaterialSourceCarrier(LBSProblem& problem) : owner_(problem)
{
  const auto nodes = problem.GetLocalNodeCount();
  const auto groups = problem.GetNumGroups();
  const auto moments = problem.GetNumMoments();
  OpenSnLogicalErrorIf(
    groups == 0 or moments == 0 or
      nodes > std::numeric_limits<std::size_t>::max() / sizeof(double) / groups / moments,
    "Device source: " + std::to_string(nodes) + " nodes, " + std::to_string(moments) +
      " moments, and " + std::to_string(groups) + " groups are not a valid source size.");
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
                           "Device source: node " + std::to_string(node) + " of local cell " +
                             std::to_string(cell->local_id) +
                             " is out of range or belongs to two cells.");
      node_material[node] = material;
    }
  }
  OpenSnLogicalErrorIf(std::ranges::find(node_material, materials_.size()) != node_material.end(),
                       "Device source: a local node belongs to no cell.");
  material_ = Upload(node_material);
  revisions_.resize(materials_.size());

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

  // index(node, moment, g) = MapDOF(0, 0, g) + (node * moments + moment) * GetMomentStride(g).
  const auto& layout = problem.GetFluxMomentLayout();
  OpenSnLogicalErrorIf(layout.GetNumLocalDOFs() != extent_ or layout.GetNumLocalNodes() != nodes or
                         layout.GetNumMoments() != moments or layout.GetNumGroups() != groups,
                       "Device source: the flux-moment layout has " +
                         std::to_string(layout.GetNumLocalDOFs()) + " values, but the source has " +
                         std::to_string(extent_) + ".");
  num_local_dofs_ = layout.GetStorageSize();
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
  OpenSnLogicalErrorIf(orders_ == 0,
                       "Device source: the quadratures of the groupsets have no harmonic moments.");

  // The 32-bit bound includes padding and the final grid-stride increment.
  warp_ = caribou::get_warp_size();
  max_grid_blocks_ = outflow_launch::MaxBlocks();
  const auto max_threads = std::size_t{Blocks(num_local_dofs_)} * outflow_launch::block_threads;
  index32_ = nodes <= std::numeric_limits<unsigned int>::max() and
             num_local_dofs_ <= std::numeric_limits<std::uint32_t>::max() - max_threads;

  const auto device = caribou::get_current_device();
  // AssembleTiles waits at a barrier after each tile load. Reserve enough shared memory
  // for a second work-group to run during that wait. Two groups give each tile the largest
  // share of memory that still permits overlap.
  constexpr auto target_resident_work_groups = 2;
  tile_bytes_ =
    std::min(caribou::get_shared_memory_per_block(device),
             caribou::get_shared_memory_per_compute_unit(device) / target_resident_work_groups);
}

void
MaterialSourceCarrier::SetPIFissionBase(DiscreteOrdinatesProblem& problem,
                                        std::span<const double> input,
                                        double scale)
{
  const auto groups = problem.GetNumGroups();
  const auto moments = problem.GetNumMoments();
  const auto count = extent_ / moments;
  auto& q = problem.GetQMomentsLocal();
  OpenSnLogicalErrorIf(input.size() != num_local_dofs_ or q.Size() != num_local_dofs_,
                       "Device fission source: the flux has " + std::to_string(input.size()) +
                         " values and the source " + std::to_string(q.Size()) + ", but " +
                         std::to_string(num_local_dofs_) + " are expected.");
  if (count != 0)
  {
    RefreshProduction(groups, UseDelayedNeutronProduction(problem), problem.IsAdjoint());
    if (phi_.size() == 0)
      phi_ = caribou::DeviceMemory<double>(num_local_dofs_);
    if (pi_base_.size() == 0)
      pi_base_ = caribou::DeviceMemory<double>(count);
    const auto& phi_old = std::as_const(problem.GetPhiOldLocal());
    if (not phi_old.IsRedirected() and phi_old.Size() == num_local_dofs_ and
        phi_old.Data().data() == input.data())
      for (std::size_t b = 0; b < phi_old.GetNumBlocks(); ++b)
        AcquireFlux(phi_old, b);
    else
    {
      caribou::copy(phi_.get(), input);
      std::ranges::fill(flux_tokens_, 0);
    }
    auto stream = caribou::Stream::get_null_stream();
    const auto production = GetProduction();
    const FluxMoments phi{phi_.get(), group_base_.get(), group_stride_.get()};
    const auto nodes = count / groups;
    if (has_factored_)
      LaunchProductionSums(production, phi, nodes, groups, 0, groups, false, true, stream);
    caribou::KernelLauncher<AssemblePIFissionBase>(
      Blocks(count), outflow_launch::block_threads, 0, stream)
      .launch_checked(production,
                      material_.get(),
                      phi,
                      production_sum_.get(),
                      pi_base_.get(),
                      groups,
                      moments,
                      count,
                      scale);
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

void
MaterialSourceCarrier::CheckPIFissionBase(const LBSProblem& problem)
{
  if (not pi_base_active_ or extent_ == 0)
    return;

  const auto& q = problem.GetQMomentsLocal();
  if (q.Size() != num_local_dofs_)
  {
    ClearPIFissionBase();
    return;
  }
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

unsigned int
MaterialSourceCarrier::Blocks(std::size_t count) const
{
  return outflow_launch::Blocks(count, max_grid_blocks_);
}

bool
MaterialSourceCarrier::Supports(const LBSProblem& problem, SourceFlags terms) const
{
  const bool previous = problem.IsTimeDependent() and (terms & APPLY_PREVIOUS_PRECURSOR_SOURCES);
  if (previous)
    terms.Unset(APPLY_PREVIOUS_PRECURSOR_SOURCES);
  const bool material = (terms & APPLY_WGS_SCATTER_SOURCES) or
                        (terms & APPLY_AGS_SCATTER_SOURCES) or
                        (terms & APPLY_WGS_FISSION_SOURCES) or (terms & APPLY_AGS_FISSION_SOURCES);
  if (not material and not previous)
    return false;
  for (const auto type : {APPLY_WGS_SCATTER_SOURCES,
                          APPLY_AGS_SCATTER_SOURCES,
                          APPLY_WGS_FISSION_SOURCES,
                          APPLY_AGS_FISSION_SOURCES,
                          SUPPRESS_WG_SCATTER})
    terms.Unset(type);
  return terms.Empty();
}

void
MaterialSourceCarrier::Apply(const LBSGroupset& groupset,
                             const GroupsetBlockedSpan<const double>& phi,
                             SourceFlags terms,
                             const double* own_block_device,
                             std::span<const double> initial_block,
                             const double* initial_block_device)
{
  const auto effective_dt = owner_.IsTimeDependent()
                              ? std::optional<double>{owner_.GetTheta() * owner_.GetTimeStep()}
                              : std::nullopt;
  Assemble({groupset,
            terms,
            effective_dt,
            nullptr,
            nullptr,
            not initial_block.empty() or initial_block_device,
            1.0,
            &phi,
            own_block_device,
            initial_block,
            initial_block_device});
}

struct MaterialSourceCarrier::PreparedSource
{
  SourceArguments arguments;
  std::size_t groupset_index;
  unsigned int width;
  bool read_within;
  bool read_across;
  bool has_fixed;
};

struct MaterialSourceCarrier::KernelSelection
{
  bool index32 = false;
  unsigned int tile_nodes = 0;
  unsigned int pitch = 0;
};

void
MaterialSourceCarrier::Assemble(const AssemblyRequest& request)
{
  const auto prepared = RefreshTables(request);
  if (not prepared)
    return;

  auto stream = caribou::Stream::get_null_stream();
  Launch(*prepared, SelectKernel(*prepared), stream);
}

PreviousPrecursorSource
MaterialSourceCarrier::RefreshPreviousPrecursors()
{
  if (precursor_coefficients_.size() == 0)
    return {};
  const auto& problem = owner_;
  const auto stride = problem.GetMaxPrecursorsPerMaterial();
  const auto& old = problem.GetPrecursorsOldLocal();
  const auto nodes = problem.GetFluxMomentLayout().GetNumLocalNodes();
  OpenSnLogicalErrorIf(stride == 0 or old.size() % stride != 0 or old.size() / stride != nodes,
                       "Device source: " + std::to_string(old.size()) +
                         " precursor values do not match " + std::to_string(nodes) +
                         " nodes with " + std::to_string(stride) + " precursors each.");
  if (not std::ranges::equal(old, precursor_snapshot_))
  {
    // Invalidate the snapshot before writing to the device, so a retry uploads again.
    precursor_snapshot_.clear();
    if (precursor_old_.size() != old.size())
      precursor_old_ = caribou::DeviceMemory<double>(old.size());
    caribou::copy(precursor_old_, old, old.size());
    precursor_snapshot_ = old;
  }
  return {precursor_old_.get(), precursor_coefficients_.get(), precursor_offsets_.get(), stride};
}

std::optional<MaterialSourceCarrier::PreparedSource>
MaterialSourceCarrier::RefreshTables(const AssemblyRequest& request)
{
  auto& problem = owner_;
  const auto& [groupset,
               flags,
               effective_dt,
               fixed,
               pi_base,
               host_base,
               fission_scale,
               flux,
               own_device,
               initial,
               initial_device] = request;
  const auto groups = problem.GetNumGroups();
  const auto moments = problem.GetNumMoments();
  const auto& layout = problem.GetFluxMomentLayout();
  OpenSnInvalidArgumentIf(
    groupset.first_group > groupset.last_group or groupset.last_group >= groups,
    "Groupset " + std::to_string(groupset.id) + " has a group range outside the problem.");
  // Flux blocks follow the order of the problem's groupsets.
  const auto block = problem.GetFluxBlock(groupset);
  const auto& groupsets = problem.GetGroupsets();
  OpenSnInvalidArgumentIf(block >= groupsets.size() or groupsets[block].id != groupset.id or
                            groupsets[block].first_group != groupset.first_group or
                            groupsets[block].last_group != groupset.last_group,
                          "Groupset " + std::to_string(groupset.id) +
                            " is not a groupset of the problem.");
  const auto block_offset = layout.GetBlockOffset(block);
  const auto block_size = layout.GetBlockSize(block);
  const auto fixed_count = problem.GetOptions().use_src_moments
                             ? block_size
                             : extent_ / groups / moments * groupset.GetNumGroups();
  const auto& phi = std::as_const(problem).GetPhiOldLocal();
  OpenSnInvalidArgumentIf(
    (flux and flux->GetNumBlocks() != layout.GetNumBlocks()) or
      (not initial.empty() and (initial.size() != block_size or initial_device)),
    "Invalid material source flux or initial block.");
  auto* q = problem.GetSourceMomentsPinner();
  OpenSnLogicalErrorIf(phi.Size() != num_local_dofs_ or q->GetSize() != num_local_dofs_ or
                         problem.GetQMomentsLocal().Size() != num_local_dofs_ or
                         (fixed and fixed->values.size() != fixed_count) or
                         block_size != extent_ / groups * groupset.GetNumGroups(),
                       "Device source of groupset " + std::to_string(groupset.id) +
                         ": the flux, source, or fixed-source sizes do not match " +
                         std::to_string(num_local_dofs_) + " local flux moments.");
  if (extent_ == 0)
    return std::nullopt;

  const bool across = (flags & APPLY_AGS_SCATTER_SOURCES) and groupset.GetNumGroups() != groups;
  const bool within = flags & APPLY_WGS_SCATTER_SOURCES;
  const bool fission_across =
    (flags & APPLY_AGS_FISSION_SOURCES) and groupset.GetNumGroups() != groups;
  const bool fission_within = flags & APPLY_WGS_FISSION_SOURCES;
  const bool delayed = UseDelayedNeutronProduction(problem);
  const bool previous =
    effective_dt.has_value() and delayed and (flags & APPLY_PREVIOUS_PRECURSOR_SOURCES);
  ProductionTables production{};
  if (fission_across or fission_within or previous)
    RefreshProduction(groups, delayed, problem.IsAdjoint(), effective_dt);
  if (fission_across or fission_within)
    production = GetProduction();
  const auto previous_source = previous ? RefreshPreviousPrecursors() : PreviousPrecursorSource{};

  const auto groupset_index = block;
  if (across or within)
  {
    RefreshScattering(problem, groups, problem.IsAdjoint());
    RefreshHarmonics(groupset.quadrature->GetMomentToHarmonicsIndexMap(), moments);
  }
  const bool needs_phi = across or within or production.kind;
  const bool read_within = within or (production.kind and fission_within);
  const bool read_across = across or (production.kind and fission_across);
  // Within-group operators can read the compact PETSc block directly.
  const bool compact = own_device and not read_across;
  if (needs_phi and not compact and phi_.size() == 0)
    phi_ = caribou::DeviceMemory<double>(num_local_dofs_);
  {
    CaliperRegionScope transfer("GPUTransfer", CaliperGPUTransferScopeDepth());
    const auto Acquire = [&](std::size_t b)
    {
      const auto offset = layout.GetBlockOffset(b);
      const auto count = layout.GetBlockSize(b);
      if (b == block and own_device)
      {
        auto stream = caribou::Stream::get_null_stream();
        caribou::copy(phi_.get() + offset, own_device, count, stream);
        flux_tokens_[b] = 0;
      }
      else if (flux and
               (flux->Block(b).size() != count or flux->Block(b).data() != phi.Block(b).data()))
      {
        OpenSnInvalidArgumentIf(flux->Block(b).size() != count,
                                "Invalid material source flux block.");
        caribou::copy(phi_.get() + offset, flux->Block(b));
        flux_tokens_[b] = 0;
      }
      else
        AcquireFlux(phi, b);
    };
    if (needs_phi and not compact)
    {
      // Production can read every group in its scope. Scatter reads only packed columns.
      const bool all_across = production.kind and fission_across;
      const bool all_within = production.kind and fission_within;
      if (all_within)
        Acquire(block);
      if (all_across)
        for (std::size_t b = 0; b < phi.GetNumBlocks(); ++b)
          if (b != block)
            Acquire(b);
      if ((within and not all_within) or (across and not all_across))
        for (const auto input : scatter_inputs_[groupset_index])
        {
          const auto b = layout.GetGroupBlock(packed_groupsets_[input].first);
          if (b == block ? within and not all_within : across and not all_across)
            Acquire(b);
        }
    }
    if (initial_device)
    {
      if (initial_device != q->GetBlockDevicePtr(block))
      {
        auto stream = caribou::Stream::get_null_stream();
        caribou::copy(q->GetBlockDevicePtr(block), initial_device, block_size, stream);
      }
    }
    else if (not initial.empty())
      caribou::copy(q->GetBlockDevicePtr(block), initial);
    else if (host_base)
      q->CopyBlockToDevice(block);
    if (fixed)
      AcquireFixed(*fixed);
  }
  const auto width = groupset.GetNumGroups();
  const auto count = extent_ / groups * width;
  const SourceArguments arguments{material_.get(),
                                  offsets_.get(),
                                  columns_.get(),
                                  scattering_.get(),
                                  ranges_.get(),
                                  ell_.get(),
                                  group_base_.get(),
                                  group_stride_.get(),
                                  compact ? own_device : phi_.get(),
                                  fixed ? fixed_.get() : nullptr,
                                  production,
                                  previous_source,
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
                                  compact ? block_offset : 0};
  return PreparedSource{
    arguments, groupset_index, width, read_within, read_across, fixed != nullptr};
}

MaterialSourceCarrier::KernelSelection
MaterialSourceCarrier::SelectKernel(const PreparedSource& prepared) const
{
  const auto& arguments = prepared.arguments;
  const auto work = arguments.count;
  const auto row_blocks = Blocks(work);
  const auto FitsIndex = [work](std::size_t blocks)
  {
    return work <=
           std::numeric_limits<std::uint32_t>::max() - blocks * outflow_launch::block_threads;
  };
  const bool index32 = index32_ and FitsIndex(row_blocks);

  if (index32 and (prepared.read_within or prepared.read_across))
  {
    const auto columns =
      prepared.read_across ? static_cast<unsigned int>(arguments.groups) : prepared.width;
    // An odd pitch keeps adjacent nodes in different shared memory banks.
    const auto pitch = columns | 1U;
    const auto tile_nodes =
      DeviceSourceTileNodes(tile_bytes_, pitch + 1, warp_, outflow_launch::block_threads);
    if (tile_nodes != 0)
    {
      const auto tile_count = CountTiles(tile_nodes);
      const auto nodes = extent_ / arguments.groups / arguments.moments;
      const double lanes = std::min({static_cast<double>(warp_),
                                     static_cast<double>(tile_nodes),
                                     static_cast<double>(nodes) / static_cast<double>(tile_count)});
      const auto tile_blocks =
        std::min<std::size_t>(tile_count * arguments.moments, max_grid_blocks_);
      if (FitsIndex(tile_blocks) and
          UseDeviceSourceTiles(EntriesPerOutput(prepared), AccessesPerOutput(prepared), lanes))
        return {true, tile_nodes, pitch};
    }
  }
  return {index32};
}

void
MaterialSourceCarrier::Launch(const PreparedSource& prepared,
                              const KernelSelection& kernel,
                              caribou::Stream& stream)
{
  const auto& arguments = prepared.arguments;
  if (kernel.tile_nodes != 0)
  {
    const auto& tiles = GetTiles(kernel.tile_nodes);
    const TileArguments tile_args{tile_order_.get(),
                                  tiles.start.get(),
                                  tiles.size.get(),
                                  tiles.material.get(),
                                  static_cast<unsigned int>(tiles.count),
                                  kernel.tile_nodes,
                                  kernel.pitch,
                                  prepared.read_within,
                                  prepared.read_across};
    const auto shared = (std::size_t{kernel.pitch} + 1) * kernel.tile_nodes * sizeof(double);
    caribou::KernelLauncher<AssembleTiles>(static_cast<unsigned int>(std::min<std::size_t>(
                                             tiles.count * arguments.moments, max_grid_blocks_)),
                                           outflow_launch::block_threads,
                                           shared,
                                           stream)
      .launch_checked(arguments, tile_args);
    return;
  }

  auto row_args = arguments;
  if (has_factored_ and arguments.production.kind)
  {
    const FluxMoments flux{
      arguments.phi, group_base_.get(), group_stride_.get(), arguments.phi_offset};
    LaunchProductionSums(arguments.production,
                         flux,
                         extent_ / arguments.groups / arguments.moments,
                         arguments.groups,
                         arguments.first,
                         arguments.last + 1,
                         arguments.fission_across,
                         arguments.fission_within,
                         stream);
    row_args.production_sum = production_sum_.get();
  }
  if (kernel.index32)
    caribou::KernelLauncher<AssembleRows<std::uint32_t>>(
      Blocks(arguments.count), outflow_launch::block_threads, 0, stream)
      .launch_checked(row_args);
  else
    caribou::KernelLauncher<AssembleRows<std::size_t>>(
      Blocks(arguments.count), outflow_launch::block_threads, 0, stream)
      .launch_checked(row_args);
}

std::vector<double>&
MaterialSourceCarrier::ProjectedFixedSource()
{
  projected_fixed_.assign(num_local_dofs_, 0.0);
  return projected_fixed_;
}

void
MaterialSourceCarrier::CaptureFlux(DiscreteOrdinatesProblem& problem, std::size_t block)
{
  const auto& phi_new = std::as_const(problem.GetPhiNewLocal());
  const auto token = phi_new.GetBlockRevision(block);
  if (phi_.size() == 0 or token == 0 or block >= flux_tokens_.size())
    return;
  const auto offset = phi_new.GetBlockOffset(block);
  const auto size = phi_new.GetBlockSize(block);
  OpenSnLogicalErrorIf(
    offset + size > num_local_dofs_ or problem.GetPhiPinner()->GetSize() != num_local_dofs_,
    "Device source: flux block " + std::to_string(block) + " ends at value " +
      std::to_string(offset + size) + ", but there are " + std::to_string(num_local_dofs_) + ".");
  auto stream = caribou::Stream::get_null_stream();
  caribou::copy(phi_.get() + offset, problem.GetPhiPinner()->GetDevicePtr() + offset, size, stream);
  flux_tokens_[block] = token;
}

void
MaterialSourceCarrier::WaitBeforeSweep(caribou::Stream& stream, std::uint64_t& waited)
{
  if (evaluation_ == 0 or waited == evaluation_)
    return;
  // NOLINTNEXTLINE(bugprone-unchecked-optional-access)
  stream.wait_event(*source_event_);
  waited = evaluation_;
}

void
MaterialSourceCarrier::OrderSourceBeforeSweep()
{
  auto stream = caribou::Stream::get_null_stream();
  if (not source_event_)
    source_event_.emplace();
  stream.record_event(*source_event_);
  evaluation_ = ++source_evaluations;
}

void
MaterialSourceCarrier::AcquireFixed(const FixedSource& fixed)
{
  fixed_transfer_.UploadIfNeeded(fixed,
                                 fixed_.get(),
                                 [this, &fixed]
                                 {
                                   const auto values = fixed.values;
                                   if (fixed_.size() < values.size())
                                     fixed_ = caribou::DeviceMemory<double>(values.size());
                                   caribou::copy(fixed_.get(), values);
                                 });
}

void
MaterialSourceCarrier::AcquireFlux(const GroupsetBlockedVector& phi, std::size_t block)
{
  const auto token = phi.GetBlockRevision(block);
  const auto values = phi.Block(block);
  if (token != 0 and token == flux_tokens_[block])
  {
#ifndef NDEBUG
    std::vector<double> device(values.size());
    if (not values.empty())
      caribou::copy(device, phi_.get() + phi.GetBlockOffset(block));
    OpenSnLogicalErrorIf(not std::ranges::equal(device, values),
                         "The device copy of flux block " + std::to_string(block) +
                           " has the content token of the host block, but other values. A "
                           "mutable span was used after a later token read.");
#endif
    return;
  }
  if (not values.empty())
    caribou::copy(phi_.get() + phi.GetBlockOffset(block), values);
  flux_tokens_[block] = token;
}

ProductionTables
MaterialSourceCarrier::GetProduction() const
{
  if (production_kind_.size() == 0)
    return {};
  return {production_kind_.get(),
          production_.get(),
          production_offsets_.get(),
          production_factors_.get()};
}

std::size_t
MaterialSourceCarrier::CountTiles(unsigned int tile_nodes) const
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

const MaterialSourceCarrier::Tiles&
MaterialSourceCarrier::GetTiles(unsigned int tile_nodes)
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
  OpenSnLogicalErrorIf(start.empty(),
                       "Device source: tiles were requested on a rank without nodes.");
  tiles.start = Upload(start);
  tiles.size = Upload(size);
  tiles.material = Upload(material);
  tiles.count = start.size();
  return tiles;
}

double
MaterialSourceCarrier::EntriesPerOutput(const PreparedSource& source) const
{
  const auto& args = source.arguments;
  const auto groupsets = packed_groupsets_.size();
  const auto width = source.width;
  const auto fission_columns =
    (args.fission_within ? width : 0U) + (args.fission_across ? args.groups - width : 0U);
  double entries = 0.0;
  for (std::size_t m = 0; m < materials_.size(); ++m)
  {
    const auto nodes = static_cast<double>(material_nodes_[m + 1] - material_nodes_[m]);
    double row_entries = 0.0;
    if (args.across or args.within)
      for (unsigned int moment = 0; moment < args.moments; ++moment)
      {
        const auto index =
          (m * orders_ + moment_orders_[moment]) * groupsets + source.groupset_index;
        row_entries += (args.within ? static_cast<double>(row_within_[index]) : 0.0) +
                       (args.across ? static_cast<double>(row_across_[index]) : 0.0);
      }
    if (args.production.kind != nullptr)
    {
      if (material_kind_[m] == dense_fission)
        row_entries +=
          8.0 / 12.0 * static_cast<double>(width) * static_cast<double>(fission_columns);
      else if (material_kind_[m] == factored_fission)
        row_entries += 8.0 / 12.0 * static_cast<double>(fission_columns + width);
    }
    entries += nodes * row_entries;
  }
  const auto nodes = static_cast<double>(material_nodes_.back());
  return entries / (nodes * static_cast<double>(args.moments) * static_cast<double>(width));
}

double
MaterialSourceCarrier::AccessesPerOutput(const PreparedSource& source)
{
  const auto& args = source.arguments;
  double accesses = 1.0;
  if (args.host_base)
    accesses += 1.0;
  else if (args.pi_base != nullptr)
    accesses += 1.0 / static_cast<double>(args.moments);
  if (source.has_fixed)
    accesses += args.nodal_fixed ? 1.0 : 1.0 / static_cast<double>(args.moments);
  return accesses;
}

void
MaterialSourceCarrier::LaunchProductionSums(const ProductionTables& production,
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
      Blocks(nodes), outflow_launch::block_threads, 0, stream)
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
      Blocks(nodes), outflow_launch::block_threads, 0, stream)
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

void
MaterialSourceCarrier::RefreshProduction(unsigned int groups,
                                         bool delayed,
                                         bool adjoint,
                                         std::optional<double> effective_dt)
{
  if (packed_production_adjoint_ == adjoint and packed_delayed_ == delayed and
      packed_effective_dt_ == effective_dt and
      std::ranges::equal(materials_, production_revisions_, {}, &MultiGroupXS::GetRevision))
    return;

  std::vector<std::size_t> offsets{0};
  std::vector<double> values;
  std::vector<double> spectrum(groups);
  std::vector<unsigned char> kind(materials_.size(), no_fission);
  const auto factors_per_material = groups + groups;
  std::vector<double> factors(materials_.size() * factors_per_material, 0.0);
  std::vector<double> matrix;
  std::vector<std::size_t> precursor_offsets{0};
  std::vector<double> precursor_coefficients;
  for (std::size_t m = 0; m < materials_.size(); ++m)
  {
    const auto* xs = materials_[m];
    if (xs->IsFissionable())
    {
      const bool include_delayed = delayed and not xs->GetPrecursors().empty();
      if (include_delayed)
      {
        std::fill(spectrum.begin(), spectrum.end(), 0.0);
        for (const auto& family : xs->GetPrecursors())
        {
          OpenSnInvalidArgumentIf(family.emission_spectrum.size() < groups,
                                  "Device precursor spectrum has too few groups.");
          for (unsigned int g = 0; g < groups; ++g)
          {
            if (effective_dt)
            {
              const auto coeff =
                TransientSourceFunction::EmissionCoefficient(family, g, *effective_dt);
              precursor_coefficients.push_back(coeff);
              spectrum[g] += coeff * *effective_dt * family.fractional_yield;
            }
            else
              spectrum[g] += family.fractional_yield * family.emission_spectrum[g];
          }
        }
      }
      PackDeviceProductionMatrix(*xs,
                                 groups,
                                 adjoint,
                                 include_delayed ? std::span<const double>(spectrum)
                                                 : std::span<const double>{},
                                 matrix);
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
    precursor_offsets.push_back(precursor_coefficients.size());
  }
  const bool fission = std::ranges::any_of(kind, [](auto k) { return k != no_fission; });
  auto production = Upload(values);
  auto device_offsets = values.empty() ? caribou::DeviceMemory<std::size_t>{} : Upload(offsets);
  auto device_kind = fission ? Upload(kind) : caribou::DeviceMemory<unsigned char>{};
  const bool has_factored = std::ranges::find(kind, factored_fission) != kind.end();
  auto device_factors = has_factored ? Upload(factors) : caribou::DeviceMemory<double>{};
  auto device_precursor_coefficients = Upload(precursor_coefficients);
  auto device_precursor_offsets = precursor_coefficients.empty()
                                    ? caribou::DeviceMemory<std::size_t>{}
                                    : Upload(precursor_offsets);
  production_ = std::move(production);
  production_offsets_ = std::move(device_offsets);
  production_kind_ = std::move(device_kind);
  production_factors_ = std::move(device_factors);
  precursor_coefficients_ = std::move(device_precursor_coefficients);
  precursor_offsets_ = std::move(device_precursor_offsets);
  material_kind_ = std::move(kind);
  has_factored_ = has_factored;
  for (std::size_t i = 0; i < materials_.size(); ++i)
    production_revisions_[i] = materials_[i]->GetRevision();
  packed_delayed_ = delayed;
  packed_production_adjoint_ = adjoint;
  packed_effective_dt_ = effective_dt;
}

void
MaterialSourceCarrier::RefreshScattering(const LBSProblem& problem,
                                         unsigned int groups,
                                         bool adjoint)
{
  const auto GroupRange = [](const LBSGroupset& gs)
  { return std::pair{gs.first_group, gs.last_group}; };
  if (packed_adjoint_ == adjoint and
      std::ranges::equal(problem.GetGroupsets(), packed_groupsets_, {}, GroupRange) and
      std::ranges::equal(materials_, revisions_, {}, &MultiGroupXS::GetRevision))
    return;
  for (const auto& [block_id, xs] : problem.GetBlockID2XSMap())
    if (xs->GetNumGroups() < groups)
      throw std::runtime_error("GPU material sources: too few groups for block " +
                               std::to_string(block_id) + ".");

  std::vector<std::pair<unsigned int, unsigned int>> groupsets;
  groupsets.reserve(problem.GetGroupsets().size());
  for (const auto& groupset : problem.GetGroupsets())
    groupsets.push_back(GroupRange(groupset));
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
  scatter_inputs_ = std::move(rows.scatter_inputs);
  packed_groupsets_ = std::move(groupsets);
  for (std::size_t i = 0; i < materials_.size(); ++i)
    revisions_[i] = materials_[i]->GetRevision();
  packed_adjoint_ = adjoint;
}

void
MaterialSourceCarrier::RefreshHarmonics(const std::vector<AngularQuadrature::HarmonicIndices>& map,
                                        unsigned int moments)
{
  OpenSnLogicalErrorIf(map.size() != moments,
                       "Device source: the harmonic map has " + std::to_string(map.size()) +
                         " moments, but the problem has " + std::to_string(moments) + ".");
  if (harmonics_current_ and
      std::ranges::equal(map, moment_orders_, {}, &AngularQuadrature::HarmonicIndices::ell))
    return;

  harmonics_current_ = false;
  moment_orders_.resize(moments);
  for (std::size_t m = 0; m < moments; ++m)
  {
    OpenSnLogicalErrorIf(map[m].ell >= orders_,
                         "Device source: moment " + std::to_string(m) + " has the harmonic order " +
                           std::to_string(map[m].ell) + ", but only " + std::to_string(orders_) +
                           " orders are stored.");
    moment_orders_[m] = map[m].ell;
  }
  if (ell_.size() == 0)
    ell_ = caribou::DeviceMemory<unsigned int>(moments);
  caribou::copy(ell_, moment_orders_, moments);
  harmonics_current_ = true;
}

} // namespace opensn
