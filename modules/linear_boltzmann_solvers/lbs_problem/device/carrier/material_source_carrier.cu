// SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#include "modules/linear_boltzmann_solvers/lbs_problem/device/carrier/material_source_carrier.h"
#include "modules/linear_boltzmann_solvers/lbs_problem/groupset/lbs_groupset.h"
#include "modules/linear_boltzmann_solvers/lbs_problem/lbs_problem.h"
#include "framework/materials/multi_group_xs/multi_group_xs.h"
#include "framework/utils/caliper_scopes.h"
#include <algorithm>
#include <limits>
#include <map>
#include <stdexcept>
#include <string>

namespace opensn
{

namespace
{

// Most (node, moment) outputs one material-source thread accumulates at a time.
constexpr std::uint32_t max_outputs_per_thread = 8;
// production_index of a material that is not fissionable.
constexpr std::uint32_t not_fissionable = std::numeric_limits<std::uint32_t>::max();

struct MaterialSourceArguments
{
  const std::uint32_t* cell_materials;
  const std::uint32_t* cell_node_offsets;
  const std::uint64_t* group_base;
  const std::uint32_t* group_stride;
  const std::uint64_t* scatter_row_offsets;
  const std::uint32_t* scatter_columns;
  const double* scatter_values;
  const double* production;
  const std::uint32_t* production_index;
  const std::uint32_t* ell_values;
  const std::uint32_t* ell_moment_offsets;
  const std::uint32_t* ell_moments;
  const double* phi;
  double* q;
  std::uint64_t num_work_items;
  std::uint32_t num_ells;
  std::uint32_t num_groups;
  std::uint32_t num_moments;
  std::uint32_t groupset_first;
  std::uint32_t groupset_size;
  bool apply_wgs_scatter;
  bool apply_ags_scatter;
  bool apply_wgs_fission;
  bool apply_ags_fission;
  bool suppress_wg_scatter;
  bool accumulate;
};

// Flux-moment index of local node-moment pair `node_moment` (node x moments + moment) in `group`.
__CRB_DEVICE_FUNC__ std::uint64_t
MapDOF(const MaterialSourceArguments& args, std::uint64_t node_moment, std::uint32_t group)
{
  return args.group_base[group] + node_moment * args.group_stride[group];
}

// One thread per (cell, harmonic degree, group of the groupset) computes the source of that group
// for every node of the cell and every moment of that degree, so each matrix entry it loads serves
// several outputs. Every entry of the groupset's block is written exactly once, replacing its value
// or adding to it.
__CRB_GLOBAL_FUNC__ void
MaterialSourceKernel(MaterialSourceArguments args)
{
#if defined(__NVCC__) || defined(__HIPCC__)
  const std::uint64_t work_item = static_cast<std::uint64_t>(blockIdx.x) * blockDim.x + threadIdx.x;
#elif defined(SYCL_LANGUAGE_VERSION) && defined(__INTEL_LLVM_COMPILER)
  const auto work_index = ::sycl::ext::oneapi::this_work_item::get_nd_item<3>();
  const std::uint64_t work_item = work_index.get_global_id(2);
#endif
  if (work_item >= args.num_work_items)
    return;

  const std::uint32_t group = args.groupset_first + work_item % args.groupset_size;
  const std::uint64_t cell_ell = work_item / args.groupset_size;
  const std::uint32_t ell_index = cell_ell % args.num_ells;
  const std::uint64_t cell = cell_ell / args.num_ells;
  const std::uint32_t ell = args.ell_values[ell_index];
  const std::uint32_t node_begin = args.cell_node_offsets[cell];
  const std::uint32_t num_cell_nodes = args.cell_node_offsets[cell + 1] - node_begin;
  const std::uint32_t moment_begin = args.ell_moment_offsets[ell_index];
  const std::uint32_t num_ell_moments = args.ell_moment_offsets[ell_index + 1] - moment_begin;
  const std::uint32_t material = args.cell_materials[cell];

  // Fission contributes only to the isotropic moment.
  const std::uint32_t production_index = args.production_index[material];
  const bool fission = ell == 0 and production_index != not_fissionable and
                       (args.apply_wgs_fission or args.apply_ags_fission);

  const std::uint32_t groupset_end = args.groupset_first + args.groupset_size;
  const std::uint64_t row =
    (static_cast<std::uint64_t>(material) * args.num_moments + ell) * (args.num_groups + 1) + group;
  const std::uint64_t production_row =
    fission
      ? (static_cast<std::uint64_t>(production_index) * args.num_groups + group) * args.num_groups
      : 0;
  const std::uint32_t num_outputs = num_cell_nodes * num_ell_moments;

  for (std::uint32_t first_output = 0; first_output < num_outputs;
       first_output += max_outputs_per_thread)
  {
    const std::uint32_t count = num_outputs - first_output < max_outputs_per_thread
                                  ? num_outputs - first_output
                                  : max_outputs_per_thread;
    std::uint64_t node_moment[max_outputs_per_thread];
    double rhs[max_outputs_per_thread];
#pragma unroll
    for (std::uint32_t k = 0; k < max_outputs_per_thread; ++k)
    {
      rhs[k] = 0.0;
      node_moment[k] = 0;
      if (k < count)
      {
        const std::uint32_t output = first_output + k;
        const std::uint64_t node = node_begin + output / num_ell_moments;
        const std::uint32_t moment = args.ell_moments[moment_begin + output % num_ell_moments];
        node_moment[k] = node * args.num_moments + moment;
      }
    }

    for (std::uint64_t entry = args.scatter_row_offsets[row];
         entry < args.scatter_row_offsets[row + 1];
         ++entry)
    {
      const std::uint32_t source_group = args.scatter_columns[entry];
      const bool within = source_group >= args.groupset_first and source_group < groupset_end;
      const bool use =
        within ? args.apply_wgs_scatter and (not args.suppress_wg_scatter or source_group != group)
               : args.apply_ags_scatter;
      if (use)
      {
        const double value = args.scatter_values[entry];
#pragma unroll
        for (std::uint32_t k = 0; k < max_outputs_per_thread; ++k)
          if (k < count)
            rhs[k] += value * args.phi[MapDOF(args, node_moment[k], source_group)];
      }
    }

    if (fission)
      for (std::uint32_t source_group = 0; source_group < args.num_groups; ++source_group)
      {
        const bool within = source_group >= args.groupset_first and source_group < groupset_end;
        if (within ? args.apply_wgs_fission : args.apply_ags_fission)
        {
          const double value = args.production[production_row + source_group];
#pragma unroll
          for (std::uint32_t k = 0; k < max_outputs_per_thread; ++k)
            if (k < count)
              rhs[k] += value * args.phi[MapDOF(args, node_moment[k], source_group)];
        }
      }

#pragma unroll
    for (std::uint32_t k = 0; k < max_outputs_per_thread; ++k)
      if (k < count)
      {
        double& q = args.q[MapDOF(args, node_moment[k], group)];
        q = args.accumulate ? q + rhs[k] : rhs[k];
      }
  }
}

// Returns a one-dimensional grid with one thread per work item. The threads of a launch dimension
// must fit in 32 bits: HIP limits them so, and so does the Dim3 product that forms SYCL ranges.
crb::Dim3
LaunchGrid(const std::uint64_t num_work_items,
           const std::uint32_t block_size,
           const std::string& operation)
{
  const std::uint64_t num_blocks = (num_work_items + block_size - 1) / block_size;
  if (num_blocks * block_size > std::numeric_limits<std::uint32_t>::max())
    throw std::overflow_error(operation + " launch grid is too large.");
  return {static_cast<std::uint32_t>(num_blocks)};
}

// Copies `n` doubles within device memory. caribou copies within device memory only on a stream, so
// the copy runs on the null stream and the host waits for it.
void
CopyWithinDevice(double* dst, const double* src, const std::size_t n)
{
  auto stream = crb::Stream::get_null_stream();
  crb::impl::copy_d2d(dst, src, n, stream);
  stream.synchronize();
}

template <typename T>
crb::DeviceMemory<T>
MakeDeviceCopy(const std::vector<T>& values)
{
  crb::DeviceMemory<T> device(std::max<std::size_t>(values.size(), 1));
  if (not values.empty())
    crb::copy(device, values, values.size());
  return device;
}

} // namespace

MaterialSourceCarrier::MaterialSourceCarrier(const LBSProblem& lbs_problem)
  : num_groups_(lbs_problem.GetNumGroups()),
    num_moments_(lbs_problem.GetNumMoments()),
    adjoint_(lbs_problem.GetOptions().adjoint)
{
  const auto& layout = lbs_problem.GetFluxMomentLayout();
  const auto& xs_map = lbs_problem.GetBlockID2XSMap();
  if (num_groups_ > std::numeric_limits<std::uint32_t>::max() or
      num_moments_ > std::numeric_limits<std::uint32_t>::max() or
      xs_map.size() > std::numeric_limits<std::uint32_t>::max() or
      layout.GetNumLocalNodes() > std::numeric_limits<std::uint32_t>::max())
    throw std::overflow_error(
      "Too many groups, moments, materials, or nodes for GPU material sources.");

  for (std::size_t b = 0; b <= layout.GetNumBlocks(); ++b)
    block_offsets_.push_back(b < layout.GetNumBlocks() ? layout.GetBlockOffset(b)
                                                       : layout.GetNumLocalDOFs());
  std::vector<std::uint64_t> group_base(num_groups_);
  std::vector<std::uint32_t> group_stride(num_groups_);
  group_block_.resize(num_groups_);
  for (std::size_t g = 0; g < num_groups_; ++g)
  {
    group_base[g] = layout.GetNumLocalNodes() > 0 ? layout.MapDOF(0, 0, g) : 0;
    group_stride[g] = static_cast<std::uint32_t>(layout.GetMomentStride(g));
    group_block_[g] = layout.GetGroupBlock(g);
  }

  std::map<unsigned int, std::uint32_t> block_to_material;
  std::uint32_t material_index = 0;
  for (const auto& [block_id, unused] : xs_map)
  {
    static_cast<void>(unused);
    block_to_material.emplace(block_id, material_index++);
  }

  // The kernel numbers nodes cell by cell, which must be the layout's local node order.
  std::vector<std::uint32_t> cell_materials;
  std::vector<std::uint32_t> cell_node_offsets(1, 0);
  const auto& transport_views = lbs_problem.GetCellTransportViews();
  std::uint64_t node = 0;
  for (const auto& cell : lbs_problem.GetGrid()->GetLocalCells())
  {
    cell_materials.push_back(block_to_material.at(cell->block_id));
    const auto& transport_view = transport_views[cell->local_id];
    for (int n = 0; n < transport_view.GetNumNodes(); ++n, ++node)
      if (transport_view.MapDOF(n, 0, 0) != layout.MapDOF(node, 0, 0))
        throw std::logic_error("GPU material sources: local nodes are not numbered cell by cell.");
    cell_node_offsets.push_back(static_cast<std::uint32_t>(node));
  }
  num_cells_ = cell_materials.size();

  cell_materials_ = MakeDeviceCopy(cell_materials);
  cell_node_offsets_ = MakeDeviceCopy(cell_node_offsets);
  group_base_ = MakeDeviceCopy(group_base);
  group_stride_ = MakeDeviceCopy(group_stride);
  ell_values_ = crb::DeviceMemory<std::uint32_t>(std::max<std::size_t>(num_moments_, 1));
  ell_moment_offsets_ = crb::DeviceMemory<std::uint32_t>(num_moments_ + 1);
  ell_moments_ = crb::DeviceMemory<std::uint32_t>(std::max<std::size_t>(num_moments_, 1));
  phi_ = crb::DeviceMemory<double>(std::max<std::size_t>(layout.GetNumLocalDOFs(), 1));
  materials_ = BuildMaterialData(lbs_problem);
}

MaterialSourceCarrier::MaterialData
MaterialSourceCarrier::BuildMaterialData(const LBSProblem& lbs_problem) const
{
  MaterialData data;
  const auto& layout = lbs_problem.GetFluxMomentLayout();
  const auto& xs_map = lbs_problem.GetBlockID2XSMap();
  const std::size_t rows_per_material = num_moments_ * (num_groups_ + 1);
  std::vector<std::uint64_t> scatter_row_offsets(xs_map.size() * rows_per_material, 0);
  std::vector<std::uint32_t> scatter_columns;
  std::vector<double> scatter_values;
  std::vector<double> production;
  std::vector<std::uint32_t> production_index(xs_map.size(), not_fissionable);
  std::uint32_t num_fissionable = 0;

  const auto num_blocks = layout.GetNumBlocks();
  data.scatter_couples_blocks.assign(num_blocks * num_blocks, 0);
  std::uint32_t material_index = 0;
  for (const auto& [block_id, xs] : xs_map)
  {
    if (xs->GetNumGroups() < num_groups_)
      throw std::runtime_error("GPU material sources: too few groups for block " +
                               std::to_string(block_id) + ".");
    data.xs_revisions.emplace_back(xs.get(), xs->GetRevision());
    const auto& transfer_matrices = xs->GetTransferMatrices(adjoint_);
    for (std::size_t ell = 0; ell < num_moments_; ++ell)
    {
      const std::size_t row_base =
        (static_cast<std::size_t>(material_index) * num_moments_ + ell) * (num_groups_ + 1);
      for (std::size_t group = 0; group < num_groups_; ++group)
      {
        scatter_row_offsets[row_base + group] = scatter_values.size();
        if (ell < transfer_matrices.size())
          for (const auto& [unused_row, source_group, value] : transfer_matrices[ell].Row(group))
          {
            static_cast<void>(unused_row);
            // A stored zero adds nothing to the source of a finite flux. Dropping it keeps the
            // kernel from reading, and Apply from uploading, a flux block that does not scatter
            // into the groupset. The cross sections may have more groups than the problem, whose
            // flux has none of the extra groups.
            if (value == 0.0 or source_group >= num_groups_)
              continue;
            scatter_columns.push_back(static_cast<std::uint32_t>(source_group));
            scatter_values.push_back(value);
            data.scatter_couples_blocks[group_block_[group] * num_blocks +
                                        group_block_[source_group]] = 1;
          }
      }
      scatter_row_offsets[row_base + num_groups_] = scatter_values.size();
    }

    if (xs->IsFissionable())
    {
      // Only fissionable materials have a production matrix on the device. Only the columns of the
      // problem's groups are kept, as for the scattering rows.
      production_index[material_index] = num_fissionable++;
      const auto& matrix = xs->GetProductionMatrix(adjoint_);
      for (std::size_t group = 0; group < num_groups_; ++group)
      {
        const auto& row = matrix.at(group);
        for (std::size_t source_group = 0; source_group < num_groups_; ++source_group)
          production.push_back(row.at(source_group));
      }
    }
    ++material_index;
  }

  data.scatter_row_offsets = MakeDeviceCopy(scatter_row_offsets);
  data.scatter_columns = MakeDeviceCopy(scatter_columns);
  data.scatter_values = MakeDeviceCopy(scatter_values);
  data.production = MakeDeviceCopy(production);
  data.production_index = MakeDeviceCopy(production_index);
  data.any_fissionable = num_fissionable != 0;
  return data;
}

bool
MaterialSourceCarrier::Supports(const LBSProblem& lbs_problem, SourceFlags terms) const
{
  if (lbs_problem.GetOptions().adjoint != adjoint_ or lbs_problem.IsTimeDependent())
    return false;
  const auto& xs_map = lbs_problem.GetBlockID2XSMap();
  if (xs_map.size() != materials_.xs_revisions.size())
    return false;
  auto copied = materials_.xs_revisions.begin();
  for (const auto& [block_id, xs] : xs_map)
  {
    static_cast<void>(block_id);
    if (xs.get() != copied->first or xs->GetRevision() != copied->second)
    {
      materials_ = BuildMaterialData(lbs_problem);
      break;
    }
    ++copied;
  }
  const bool scatter = (terms & APPLY_WGS_SCATTER_SOURCES) or (terms & APPLY_AGS_SCATTER_SOURCES);
  const bool fission = (terms & APPLY_WGS_FISSION_SOURCES) or (terms & APPLY_AGS_FISSION_SOURCES);
  // Delayed fission needs the precursors, which only the host computes. Without fissionable
  // materials the fission terms are zero, whatever the precursor setting.
  if (not scatter or
      (fission and materials_.any_fissionable and lbs_problem.GetOptions().use_precursors))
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
                             double* q_device,
                             SourceFlags terms,
                             const double* own_block_device,
                             std::span<const double> initial_block,
                             const double* initial_block_device)
{
  const bool apply_wgs_scatter = terms & APPLY_WGS_SCATTER_SOURCES;
  const bool apply_ags_scatter = terms & APPLY_AGS_SCATTER_SOURCES;
  const bool apply_wgs_fission = terms & APPLY_WGS_FISSION_SOURCES;
  const bool apply_ags_fission = terms & APPLY_AGS_FISSION_SOURCES;
  const bool suppress_wg_scatter = terms & SUPPRESS_WG_SCATTER;
  if (q_device == nullptr)
    throw std::invalid_argument("GPU material sources: the destination pointer is null.");
  if (phi.GetNumBlocks() + 1 != block_offsets_.size())
    throw std::invalid_argument("GPU material sources: the flux has the wrong number of blocks.");

  const auto& moment_map = groupset.quadrature->GetMomentToHarmonicsIndexMap();
  if (moment_map.size() != num_moments_)
    throw std::invalid_argument("GPU material sources: the quadrature moment count does not match "
                                "the problem.");
  std::map<std::uint32_t, std::vector<std::uint32_t>> moments_by_ell;
  for (std::uint32_t moment = 0; moment < num_moments_; ++moment)
  {
    const auto ell = static_cast<std::uint32_t>(moment_map[moment].ell);
    if (ell >= num_moments_)
      throw std::invalid_argument("GPU material sources: harmonic degree out of range.");
    moments_by_ell[ell].push_back(moment);
  }
  std::vector<std::uint32_t> ell_values;
  std::vector<std::uint32_t> ell_moment_offsets(1, 0);
  std::vector<std::uint32_t> ell_moments;
  for (const auto& [ell, moments] : moments_by_ell)
  {
    ell_values.push_back(ell);
    ell_moments.insert(ell_moments.end(), moments.begin(), moments.end());
    ell_moment_offsets.push_back(static_cast<std::uint32_t>(ell_moments.size()));
  }
  num_ells_ = ell_values.size();

  // Upload the blocks the terms read: the groupset's own block for within-groupset terms, and the
  // other blocks for across-groupset terms. The kernel reads a block for scattering only through
  // stored transfer entries, and for fission at every group of a fissionable material.
  const auto own_block = group_block_[groupset.first_group];
  const auto num_blocks = phi.GetNumBlocks();
  const auto reads_block = [&](std::size_t b)
  {
    const bool scatter = b == own_block ? apply_wgs_scatter : apply_ags_scatter;
    const bool fission = b == own_block ? apply_wgs_fission : apply_ags_fission;
    return (scatter and materials_.scatter_couples_blocks[own_block * num_blocks + b] != 0) or
           (fission and materials_.any_fissionable);
  };
  const auto own_offset = block_offsets_[own_block];
  const auto own_size = block_offsets_[own_block + 1] - own_offset;
  if (not initial_block.empty() and initial_block.size() != own_size)
    throw std::invalid_argument("GPU material sources: the initial block has the wrong size.");
  if (not initial_block.empty() and initial_block_device != nullptr)
    throw std::invalid_argument("GPU material sources: both host and device initial values.");
  const bool accumulate = not initial_block.empty() or initial_block_device != nullptr;
  {
    CaliperRegionScope transfer_scope("GPUTransfer", CaliperGPUTransferScopeDepth());
    crb::copy(ell_values_, ell_values, ell_values.size());
    crb::copy(ell_moment_offsets_, ell_moment_offsets, ell_moment_offsets.size());
    crb::copy(ell_moments_, ell_moments, ell_moments.size());
    if (not initial_block.empty())
      crb::impl::copy_h2d(q_device + own_offset, initial_block.data(), initial_block.size());
    if (initial_block_device != nullptr and initial_block_device != q_device + own_offset and
        own_size > 0)
      CopyWithinDevice(q_device + own_offset, initial_block_device, own_size);
    for (std::size_t b = 0; b < num_blocks; ++b)
      if (reads_block(b))
      {
        const auto size = block_offsets_[b + 1] - block_offsets_[b];
        if (size == 0)
          continue;
        if (b == own_block and own_block_device != nullptr)
        {
          CopyWithinDevice(phi_.get() + block_offsets_[b], own_block_device, size);
          continue;
        }
        const auto block = phi.Block(b);
        if (block.size() != size)
          throw std::invalid_argument("GPU material sources: a flux block has the wrong size.");
        crb::impl::copy_h2d(phi_.get() + block_offsets_[b], block.data(), block.size());
      }
  }

  const std::uint64_t num_work_items = static_cast<std::uint64_t>(num_cells_) * num_ells_ *
                                       static_cast<std::uint64_t>(groupset.GetNumGroups());
  if (num_work_items == 0)
    return;

  constexpr std::uint32_t block_size = 256;
  crb::Dim3 block(block_size);
  crb::Dim3 grid = LaunchGrid(num_work_items, block_size, "GPU material source");
  const MaterialSourceArguments args{cell_materials_.get(),
                                     cell_node_offsets_.get(),
                                     group_base_.get(),
                                     group_stride_.get(),
                                     materials_.scatter_row_offsets.get(),
                                     materials_.scatter_columns.get(),
                                     materials_.scatter_values.get(),
                                     materials_.production.get(),
                                     materials_.production_index.get(),
                                     ell_values_.get(),
                                     ell_moment_offsets_.get(),
                                     ell_moments_.get(),
                                     phi_.get(),
                                     q_device,
                                     num_work_items,
                                     static_cast<std::uint32_t>(num_ells_),
                                     static_cast<std::uint32_t>(num_groups_),
                                     static_cast<std::uint32_t>(num_moments_),
                                     groupset.first_group,
                                     groupset.GetNumGroups(),
                                     apply_wgs_scatter,
                                     apply_ags_scatter,
                                     apply_wgs_fission,
                                     apply_ags_fission,
                                     suppress_wg_scatter,
                                     accumulate};
  auto stream = crb::Stream::get_null_stream();
#if defined(__NVCC__) || defined(__HIPCC__)
  MaterialSourceKernel<<<grid, block>>>(args);
  // A launch that fails is reported only by the last error, not by the synchronization below.
  crb::impl::check_error(::GPU_API(GetLastError)());
#elif defined(SYCL_LANGUAGE_VERSION) && defined(__INTEL_LLVM_COMPILER)
  stream.parallel_for(sycl::nd_range<3>(grid * block, block),
                      [=](sycl::nd_item<3> work_index)
                      {
                        static_cast<void>(work_index);
                        MaterialSourceKernel(args);
                      });
#endif
  // The sweep reads the sources on non-blocking streams, which do not wait for the null stream.
  stream.synchronize();
}

} // namespace opensn
