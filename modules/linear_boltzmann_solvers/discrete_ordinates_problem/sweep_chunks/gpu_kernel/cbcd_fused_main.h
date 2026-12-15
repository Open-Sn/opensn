// SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#pragma once

#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep_chunks/gpu_kernel/arguments.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep_chunks/gpu_kernel/cbcd_row_launch.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep_chunks/gpu_kernel/main.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep_chunks/gpu_kernel/round_up.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep_chunks/gpu_kernel/row_tile.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep_chunks/gpu_kernel/sweep_rows.h"
#include "caribou/index.hpp"
#include "caribou/main.hpp"
#include <algorithm>
#include <cassert>
#include <cstdint>
#include <tuple>
#include <type_traits>

namespace crb = caribou;

namespace opensn::gpu_kernel
{

#if defined(SYCL_LANGUAGE_VERSION) && defined(__INTEL_LLVM_COMPILER)
/** Visit each logical block assigned to a work-group, including a partial last stride. */
template <typename Function>
inline void
CBCDGridStride(caribou::Index index, std::uint64_t num_blocks, Function function)
{
  const auto stride = index.get_group_range<0>();
  const auto thread = index.get_local_id<0>();
  for (std::uint64_t block = index.get_group<0>(); block < num_blocks; block += stride)
    function(block, thread);
}
#endif

/// Sentinel selecting runtime dispatch over a range of cell DOF counts.
inline constexpr std::uint32_t CBCD_ALL_CELL_DOFS = 0;

/**
 * Request a minimum number of resident waves per execution unit for run-time dispatch.
 * The kernel compiles every cell size up to its cap. Without this request the compiler sizes its
 * registers for the largest cell, and the occupancy of every cell size falls.
 */
inline constexpr unsigned int CBCD_ALL_COUNTS_MIN_WAVES_PER_EU = 4;

/// Minimum resident waves per execution unit. A value of one keeps the compiler default
/// for kernels that handle a single cell size.
template <std::uint32_t fixed_ndofs>
inline constexpr unsigned int CBCD_MIN_WAVES_PER_EU =
  fixed_ndofs == CBCD_ALL_CELL_DOFS ? CBCD_ALL_COUNTS_MIN_WAVES_PER_EU : 1;

/// Dynamic shared memory requested by the fused sweep in bytes.
inline constexpr unsigned int CBCD_DYNAMIC_SHARED_BYTES = 0;

/**
 * Check the offsets and size allowance for by-value kernel arguments.
 * \tparam Launch Launch metadata type.
 * \return True if the argument layout satisfies the backend contract.
 */
template <typename Launch>
constexpr bool
IsCBCDExplicitArgumentLayoutValid()
{
  using Explicit = CBCD_ExplicitArguments<Launch>;
#if defined(__NVCC__) || defined(__HIPCC__)
  constexpr auto launch_offset = alignof(Launch);
#else
  constexpr std::size_t launch_offset = 0;
#endif
  return std::is_standard_layout_v<Explicit> and std::is_trivially_copyable_v<Explicit> and
         offsetof(Explicit, launch) == launch_offset and
         offsetof(Explicit, arguments) == launch_offset + sizeof(Explicit::launch) and
         sizeof(Explicit) - sizeof(Explicit::launch) == CBCD_OTHER_PARAMETER_ALLOWANCE;
}

static_assert(IsCBCDExplicitArgumentLayoutValid<CBCD_LaunchClass<0>>() and
                IsCBCDExplicitArgumentLayoutValid<CBCD_LaunchClass<1>>(),
              "Device CBC's explicit kernel arguments do not match their allowance.");

/**
 * Borrow launch metadata for this kernel invocation.
 * The metadata can follow the execution index in the kernel arguments.
 */
template <typename Launch>
__CRB_DEVICE_FUNC__ const Launch*
GetKernelLaunch(const Launch* launch)
{
  static_assert(std::is_trivially_copyable_v<Launch> and std::is_standard_layout_v<Launch>);
#if defined(__NVCC__) || defined(__HIPCC__)
  return crb::get_kernel_argument_base(launch);
#else
  return launch;
#endif
}

/// Sweep one logical block of a fused launch using its read-only metadata.
template <typename Launch,
          std::uint32_t fixed_ndofs,
          bool row_streamed = false,
          bool packed_rows = false,
          bool quad = false,
          std::uint32_t max_ndofs = LBSProblem::max_dofs_gpu,
          bool time_dependent = false>
/**
 * Sweep the work assigned to one block of the fused batch.
 * \param index Backend-provided launch index.
 * \param launch Metadata for the fused launch.
 * \param arguments Device arguments indexed by angle set.
 * \param block_idx Block index of the work to sweep.
 * \param thread_idx Thread index within that block.
 */
__CRB_DEVICE_FUNC__ void
CBCDSweepBlock(const crb::Index& index,
               const Launch& launch,
               const Arguments<SweepKind::CBC>* __restrict__ arguments,
               const std::uint64_t block_idx,
               const unsigned int thread_idx)
{
  const auto [slot_idx, local_block_idx] = GetCBCDSlotBlock(launch, block_idx);
  const auto slot = launch.GetSlot(slot_idx);
  auto args = arguments[slot.angle_set_id];
  std::uint64_t cell_idx;
  unsigned int angle_idx;
  unsigned int group_idx;
  unsigned int angle_group_idx;
  if constexpr (packed_rows)
  {
    const auto group_count = args.groupset_size;
    RowTileLane lane =
      GetRowTileLane(static_cast<unsigned int>(local_block_idx),
                     thread_idx,
                     slot.block_size_x,
                     group_count,
                     static_cast<unsigned int>(args.flud_data.stride_size / group_count));
    if (not lane.SelectCell(slot.num_cells, group_count, /*keep_padding=*/true))
      return;
    cell_idx = lane.cell;
    group_idx = lane.group;
    angle_idx = lane.angle;
    angle_group_idx = angle_idx * group_count + group_idx;
  }
  else if (not row_streamed and slot.block_size_x == 0)
  {
    const auto work = GetCBCDShortStrideThread(static_cast<unsigned int>(local_block_idx),
                                               thread_idx,
                                               threshold,
                                               args.flud_data.stride_size);
    cell_idx = work.cell;
    if (cell_idx >= slot.num_cells)
      return;
    angle_group_idx = work.angle_group;
    angle_idx = angle_group_idx / args.groupset_size;
    group_idx = angle_group_idx - angle_idx * args.groupset_size;
  }
  else
  {
    const std::uint32_t block_size_x = slot.block_size_x;
    const std::uint32_t num_stride_blocks = slot.num_stride_blocks;
    if (thread_idx >= block_size_x * (threshold / block_size_x))
      return;
    const auto work =
      GetCBCDPaddedThread(local_block_idx, thread_idx, threshold, block_size_x, num_stride_blocks);
    cell_idx = work.cell;
    angle_group_idx = work.angle_group;
    if (cell_idx >= slot.num_cells or angle_group_idx >= args.flud_data.stride_size)
      return;
    angle_idx = angle_group_idx / args.groupset_size;
    group_idx = angle_group_idx - angle_idx * args.groupset_size;
  }
  const bool has_remote_faces = slot.num_incoming_faces != CBCD_LOCAL_ONLY;
  const auto* entries = &launch.words[slot.first_entry];
  const auto cell_data = entries[has_remote_faces ? cell_idx : cell_idx / 2];
  const auto cell_local_idx = DecodeCBCDCellID(cell_data, cell_idx, has_remote_faces);
  const auto offsets = GetCBCDCellOffsets(entries, slot, cell_data);
  args.flud_data.incoming_payload_offsets = offsets.incoming;
  args.flud_data.outgoing_payload_offsets = offsets.outgoing;
  CellView cell;
  MeshView mesh(args.mesh_data);
  mesh.GetCellView(cell, cell_local_idx);
  if constexpr (fixed_ndofs == CBCD_ALL_CELL_DOFS)
  {
    if (cell.num_nodes == 0)
      return;
  }
  else if (cell.num_nodes != fixed_ndofs)
    return;
  // Row kernels require a uniform shape. Fixed DOF counts alone do not imply equal face counts.
  auto& fluds = args.flud_data;
  std::uint32_t first_face;
  if constexpr (row_streamed)
  {
    constexpr auto faces = GetRowKernelTraits<fixed_ndofs, quad>().faces;
    first_face = cell_local_idx * faces;
  }
  else if (fluds.faces_per_cell != 0)
    first_face = cell_local_idx * fluds.faces_per_cell;
  else
  {
    first_face = static_cast<std::uint32_t>(fluds.permutations[cell_local_idx]);
    fluds.permutations += mesh.num_cells;
  }
  fluds.permutations += first_face;
  const auto* cell_edge_data = args.flud_index + first_face;
  QuadratureView quadrature(args.quad_data);
  auto num_moments = quadrature.num_moments;
  DirectionView direction;
  quadrature.GetDirectionView(direction, args.directions[angle_idx]);
  if constexpr (fixed_ndofs == CBCD_ALL_CELL_DOFS)
  {
    auto stride_idx = angle_group_idx;
    SweepDispatch<SweepKind::CBC, max_ndofs, time_dependent>(
      cell.num_nodes, args, cell, direction, cell_edge_data, stride_idx, group_idx, num_moments);
  }
  else if constexpr (row_streamed)
  {
    SweepRows<fixed_ndofs, SweepKind::CBC, packed_rows, quad, time_dependent>(index,
                                                                              args,
                                                                              cell,
                                                                              direction,
                                                                              cell_edge_data,
                                                                              angle_group_idx,
                                                                              group_idx,
                                                                              num_moments,
                                                                              slot.block_size_x);
  }
  else
    Sweep<fixed_ndofs, SweepKind::CBC, time_dependent, true>(
      args, cell, direction, cell_edge_data, angle_group_idx, group_idx, num_moments);
}

/**
 * Sweep ready cells.
 * Each logical block belongs to one slot and covers cells and a tile of angle/group pairs.
 * A work-group handles one logical block or strides over several.
 *
 * The argument table holds the groupset angular-flux pointer for each angle set.
 * fixed_ndofs selects a register-resident system for that cell size. Zero dispatches per cell
 * through max_ndofs with the occupancy request CBCD_ALL_COUNTS_MIN_WAVES_PER_EU.
 * The selected kernel must cover all cells on the rank.
 */
#if defined(__NVCC__) || defined(__HIPCC__)
/**
 * Sweep one logical block per work-group.
 * \tparam Launch Launch metadata type.
 * \tparam fixed_ndofs Fixed cell node count or the value for variable node counts.
 * \tparam row_streamed Enable the row sweep.
 * \tparam packed_rows Enable packed row storage.
 * \tparam quad Enable the specialized quadrilateral solve.
 * \tparam max_ndofs Maximum cell node count for the kernel.
 * \tparam time_dependent Enable the transient sweep.
 * \param index Work-group and thread indices.
 * \param launch_parameter Launch metadata passed by value.
 * \param arguments Rank-local sweep arguments in device memory.
 * \param num_blocks Logical block count, retained for the shared argument layout.
 */
template <typename Launch,
          std::uint32_t fixed_ndofs,
          bool row_streamed = false,
          bool packed_rows = false,
          bool quad = false,
          std::uint32_t max_ndofs = LBSProblem::max_dofs_gpu,
          bool time_dependent = false>
__CRB_GLOBAL_FUNC__ void
CRB_MIN_WAVES_PER_EU(CBCD_MIN_WAVES_PER_EU<fixed_ndofs>) CRB_LAUNCH_BOUNDS(threshold)
  CBCDFusedSweepKernel(crb::Index index,
                       const CRB_GRID_CONSTANT Launch launch_parameter,
                       const Arguments<SweepKind::CBC>* __restrict__ arguments,
                       std::uint64_t /*num_blocks*/)
{
  const Launch& launch = *GetKernelLaunch(&launch_parameter);
  CBCDSweepBlock<Launch, fixed_ndofs, row_streamed, packed_rows, quad, max_ndofs, time_dependent>(
    index, launch, arguments, index.get_group<0>(), index.get_local_id<0>());
}
#else
/**
 * Sweep logical blocks in a grid-stride loop using device-resident metadata.
 * \tparam Launch Launch metadata type.
 * \tparam fixed_ndofs Fixed cell node count or the value for variable node counts.
 * \tparam row_streamed Enable the row sweep.
 * \tparam packed_rows Enable packed row storage.
 * \tparam quad Enable the specialized quadrilateral solve.
 * \tparam max_ndofs Maximum cell node count for the kernel.
 * \tparam time_dependent Enable the transient sweep.
 * \param index Work-group and thread indices.
 * \param launch Launch metadata in device memory.
 * \param arguments Rank-local sweep arguments in device memory.
 * \param num_blocks Number of logical blocks in the launch.
 */
template <typename Launch,
          std::uint32_t fixed_ndofs,
          bool row_streamed = false,
          bool packed_rows = false,
          bool quad = false,
          std::uint32_t max_ndofs = LBSProblem::max_dofs_gpu,
          bool time_dependent = false>
__CRB_GLOBAL_FUNC__ void
CBCDFusedSweepKernel(crb::Index index,
                     const Launch* launch,
                     const Arguments<SweepKind::CBC>* arguments,
                     std::uint64_t num_blocks)
{
  CBCDGridStride(index,
                 num_blocks,
                 [=](std::uint64_t block_idx, unsigned int thread_idx)
                 {
                   CBCDSweepBlock<Launch,
                                  fixed_ndofs,
                                  row_streamed,
                                  packed_rows,
                                  quad,
                                  max_ndofs,
                                  time_dependent>(index, *launch, arguments, block_idx, thread_idx);
                   if constexpr (row_streamed)
                     if (num_blocks - block_idx > index.get_group_range<0>())
                       index.sync_sub_group();
                 });
}
#endif

#if defined(__NVCC__) || defined(__HIPCC__)
/// Parameter types of a kernel, after the compiler drops top-level qualifiers.
template <typename Kernel>
struct CBCDKernelParameters;

template <typename... Parameters>
struct CBCDKernelParameters<void (*)(Parameters...)>
{
  using Type = std::tuple<Parameters...>;
};

/**
 * The mirror CBCD_ExplicitArguments must list the real kernel parameters in order.
 * The layout checks above and the kernarg read of GetKernelLaunch depend on it.
 */
template <typename Launch>
constexpr bool
IsCBCDKernelSignatureMirrored()
{
  using Actual = CBCDKernelParameters<decltype(&CBCDFusedSweepKernel<Launch, 0>)>::Type;
  using Mirror = std::tuple<crb::Index, Launch, const Arguments<SweepKind::CBC>*, std::uint64_t>;
  return std::is_same_v<Actual, Mirror>;
}

static_assert(IsCBCDKernelSignatureMirrored<CBCD_LaunchClass<0>>() and
                IsCBCDKernelSignatureMirrored<CBCD_LaunchClass<1>>(),
              "Update CBCD_ExplicitArguments when the device CBC kernel parameters change.");
#endif

#if defined(__NVCC__) || defined(__HIPCC__)
/**
 * Query the occupancy of a by-value CBCD sweep kernel.
 * \tparam launch_class Launch metadata class index.
 * \tparam fixed_ndofs Fixed cell node count or the value for variable node counts.
 * \tparam max_ndofs Maximum cell node count for the kernel.
 * \tparam time_dependent Enable the transient sweep.
 * \return Resident blocks per compute unit, or zero for an unused launch class.
 */
template <std::size_t launch_class,
          std::uint32_t fixed_ndofs,
          std::uint32_t max_ndofs = LBSProblem::max_dofs_gpu,
          bool time_dependent = false>
unsigned int
GetCBCDResidentBlocksAs()
{
  if constexpr (IsCBCDLaunchClassUsed(launch_class))
  {
    return crb::get_resident_blocks<&CBCDFusedSweepKernel<CBCD_LaunchClass<launch_class>,
                                                          fixed_ndofs,
                                                          false,
                                                          false,
                                                          false,
                                                          max_ndofs,
                                                          time_dependent>>(
      threshold, CBCD_DYNAMIC_SHARED_BYTES);
  }
  else
    return 0;
}

#endif

/**
 * Enqueue on the owning worker's stream.
 * Launch metadata passed by value is copied on submission. For a device pointer, the lane
 * retains the metadata until completion. Keep the argument and pointer tables and the buffers
 * they reference alive until the stream finishes in either case.
 */
template <typename Launch,
          std::uint32_t fixed_ndofs,
          bool row_streamed = false,
          bool packed_rows = false,
          bool quad = false,
          std::uint32_t max_ndofs = LBSProblem::max_dofs_gpu,
          bool time_dependent = false>
/**
 * Submit a fused CBCD sweep kernel on the given stream.
 * \param launch Batch metadata for the kernel.
 * \param arguments Device arguments indexed by angle set.
 * \param stream Lane stream and launch configuration.
 */
void
LaunchCBCDFusedSweep(const Launch& launch,
                     const Arguments<SweepKind::CBC>* arguments,
                     CBCD_LaunchStream& stream)
{
  assert(launch.num_slots != 0);
  const std::uint64_t num_blocks = launch.GetSlotBlockEnd(launch.num_slots - 1);
  const crb::Dim3 block_size(threshold);
#if defined(__NVCC__) || defined(__HIPCC__)
  unsigned int shared_bytes = CBCD_DYNAMIC_SHARED_BYTES;
  if constexpr (packed_rows)
    shared_bytes =
      GetRowSharedBytes<fixed_ndofs, packed_rows, quad>(launch.GetSlot(0).block_size_x);
  const crb::Dim3 grid_size(static_cast<unsigned int>(num_blocks));
  crb::KernelLauncher<CBCDFusedSweepKernel<Launch,
                                           fixed_ndofs,
                                           row_streamed,
                                           packed_rows,
                                           quad,
                                           max_ndofs,
                                           time_dependent>>(
    grid_size, block_size, shared_bytes, stream)
    .launch_checked(launch, arguments, num_blocks);
#else
  static_assert(std::is_same_v<Launch, CBCD_Launch>);
  const crb::Dim3 grid_size(
    static_cast<unsigned int>(std::min<std::uint64_t>(num_blocks, stream.grid_blocks)));
  std::size_t shared_bytes = CBCD_DYNAMIC_SHARED_BYTES;
  if constexpr (row_streamed)
    shared_bytes = GetRowSharedBytes<fixed_ndofs, packed_rows, quad>(
      packed_rows ? launch.GetSlot(0).block_size_x : ROW_WAVE_SIZE);
  constexpr std::uint32_t sub_group_size = row_streamed ? ROW_WAVE_SIZE : 0;
  crb::KernelLauncher<CBCDFusedSweepKernel<Launch,
                                           fixed_ndofs,
                                           row_streamed,
                                           packed_rows,
                                           quad,
                                           max_ndofs,
                                           time_dependent>,
                      sub_group_size>(grid_size, block_size, shared_bytes, stream.queue)(
    stream.metadata, arguments, num_blocks);
#endif
}

/**
 * Launch using a size class that fits the metadata.
 * Keep each all-counts kernel in its own translation unit so sweep dispatch can inline its
 * arguments. Compile fixed-DOF kernels separately to isolate register allocation from the
 * all-counts kernels.
 *
 * \param launch Batch metadata for the kernel.
 * \param arguments Device arguments indexed by angle set.
 * \param stream Lane stream and launch configuration.
 */
template <std::size_t launch_class,
          std::uint32_t fixed_ndofs,
          bool row_streamed = false,
          bool packed_rows = false,
          bool quad = false,
          std::uint32_t max_ndofs = LBSProblem::max_dofs_gpu,
          bool time_dependent = false>
void
LaunchCBCDFusedSweepAs(const CBCD_Launch& launch,
                       const Arguments<SweepKind::CBC>* arguments,
                       CBCD_LaunchStream& stream)
{
  const auto Submit = [&](const auto& batch)
  {
    LaunchCBCDFusedSweep<std::remove_cvref_t<decltype(batch)>,
                         fixed_ndofs,
                         row_streamed,
                         packed_rows,
                         quad,
                         max_ndofs,
                         time_dependent>(batch, arguments, stream);
  };
  if constexpr (launch_class + 1 == CBCD_NUM_LAUNCH_CLASSES)
    Submit(launch);
  else if constexpr (IsCBCDLaunchClassUsed(launch_class))
  {
    CBCD_LaunchClass<launch_class> sized;
    sized.CopyUsed(launch);
    Submit(sized);
  }
}

/// Host entry points for the selected runtime DOF range and metadata size.
struct CBCDRangeKernel
{
  CBCD_LaunchFunction launch;
  unsigned int (*resident_blocks)();
};

// One DOF per vertex of a tetrahedron, the smallest supported 3D cell.
inline constexpr std::uint32_t CBCD_MIN_3D_DOFS = 4;

/**
 * Start at four DOFs, the smallest 3D cell count.
 * Double each cap up to the supported limit. This keeps the number of compiled ranges logarithmic
 * in the maximum supported DOF count.
 */
template <std::size_t launch_class,
          bool time_dependent = false,
          std::uint32_t cap = std::min(CBCD_MIN_3D_DOFS, LBSProblem::max_dofs_gpu)>
CBCDRangeKernel
/**
 * Choose the fused kernel for the local cell node count range.
 * \param max_cell_dofs Largest cell node count in the local mesh.
 * \return Kernel functions for the selected range.
 */
SelectCBCDRangeKernel(unsigned int max_cell_dofs)
{
  if constexpr (cap < LBSProblem::max_dofs_gpu)
    if (max_cell_dofs > cap)
    {
      constexpr auto next_cap = cap + std::min(cap, LBSProblem::max_dofs_gpu - cap);
      return SelectCBCDRangeKernel<launch_class, time_dependent, next_cap>(max_cell_dofs);
    }

  return {&LaunchCBCDFusedSweepAs<launch_class,
                                  CBCD_ALL_CELL_DOFS,
                                  false,
                                  false,
                                  false,
                                  cap,
                                  time_dependent>,
#if defined(__NVCC__) || defined(__HIPCC__)
          &GetCBCDResidentBlocksAs<launch_class, CBCD_ALL_CELL_DOFS, cap, time_dependent>
#else
          nullptr
#endif
  };
}

extern template CBCDRangeKernel SelectCBCDRangeKernel<0>(unsigned int);
extern template CBCDRangeKernel SelectCBCDRangeKernel<0, true>(unsigned int);

} // namespace opensn::gpu_kernel
