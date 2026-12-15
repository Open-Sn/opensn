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
/**
 * Visit each logical block assigned to a work-group, including a partial last stride.
 * Only available when `SYCL_LANGUAGE_VERSION` and `__INTEL_LLVM_COMPILER` are defined.
 *
 * \param index Work-group and thread indices.
 * \param num_blocks Number of logical blocks in the launch.
 * \param function Callable object that takes a logical block index and a thread index in the block.
 */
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
 * Minimum number of resident waves per execution unit for run-time dispatch.
 * The kernel compiles every cell size up to its cap. Without this request the compiler sizes its
 * registers for the largest cell, and the occupancy of every cell size falls.
 * On MI300A, that size leaves room for one wave per unit. Four waves allow 128 of the 512 vector
 * registers for each, which the kernel meets with a small spill to scratch memory. Eight waves
 * would halve the registers again and spill more.
 */
inline constexpr unsigned int CBCD_ALL_COUNTS_MIN_WAVES_PER_EU = 4;

/**
 * Minimum resident waves per execution unit. A value of one keeps the compiler default
 * for kernels that handle a single cell size.
 *
 * \tparam fixed_ndofs Fixed cell node count, or CBCD_ALL_CELL_DOFS for variable node counts.
 */
template <std::uint32_t fixed_ndofs>
inline constexpr unsigned int CBCD_MIN_WAVES_PER_EU =
  fixed_ndofs == CBCD_ALL_CELL_DOFS ? CBCD_ALL_COUNTS_MIN_WAVES_PER_EU : 1;

/// Dynamic shared memory requested by the fused sweep in bytes.
inline constexpr unsigned int CBCD_DYNAMIC_SHARED_BYTES = 0;

/**
 * Check the offsets and size allowance for by-value kernel arguments.
 * - If `__NVCC__` or `__HIPCC__` is defined, the launch metadata follows the execution index.
 * - Otherwise, the launch metadata pointer comes first.
 *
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
 * - If `__HIP_DEVICE_COMPILE__` and `__AMDGCN__` are defined, the result points to the kernel
 *   argument segment.
 * - Otherwise, the result is the given pointer.
 *
 * \tparam Launch Launch metadata type.
 * \param launch Address of the launch parameter of the kernel.
 * \return Launch metadata, valid during the kernel invocation.
 */
template <typename Launch>
__CRB_DEVICE_FUNC__ const Launch*
GetKernelLaunch(const Launch* launch)
{
  static_assert(std::is_trivially_copyable_v<Launch> and std::is_standard_layout_v<Launch>);
#if defined(__HIP_DEVICE_COMPILE__) && defined(__AMDGCN__)
  // Read the kernel arguments in place, without a copy per thread.
  constexpr auto offset = offsetof(CBCD_ExplicitArguments<Launch>, launch);
  return reinterpret_cast<const Launch*>(
    reinterpret_cast<const unsigned char*>(__builtin_amdgcn_kernarg_segment_ptr()) + offset);
#else
  return launch;
#endif
}

/**
 * Sweep the work assigned to one block of the fused batch.
 *
 * \tparam Launch Launch metadata type.
 * \tparam fixed_ndofs Fixed cell node count, or CBCD_ALL_CELL_DOFS for variable node counts.
 * \tparam row_shape Cell shape of the row sweep, or GHOST for no row sweep.
 * \tparam packed_rows See SweepRows.
 * \tparam max_ndofs Maximum cell node count for the kernel.
 * \tparam time_dependent Whether to solve a theta stage of a time step.
 * \param index Backend-provided launch index.
 * \param launch Read-only metadata for the fused launch.
 * \param arguments Device arguments indexed by angle set.
 * \param block_idx Block index of the work to sweep.
 * \param thread_idx Thread index within that block.
 */
template <typename Launch,
          std::uint32_t fixed_ndofs,
          CellType row_shape = CellType::GHOST,
          bool packed_rows = false,
          std::uint32_t max_ndofs = LBSProblem::max_dofs_gpu,
          bool time_dependent = false>
__CRB_DEVICE_FUNC__ void
CBCDSweepBlock(const crb::Index& index,
               const Launch& launch,
               const Arguments<SweepKind::CBC>* __restrict__ arguments,
               const std::uint64_t block_idx,
               const unsigned int thread_idx)
{
  constexpr bool row_streamed = row_shape != CellType::GHOST;
  const auto [slot_idx, block] = GetCBCDSlotBlock(launch, block_idx);
  const auto slot = launch.GetSlot(slot_idx);
  auto args = arguments[slot.angle_set_id];
  // A row tile holds groups of one direction. The other kernels treat all directions and groups of
  // a cell as one range.
  const auto stride = static_cast<unsigned int>(args.flud_data.stride_size);
  const auto tile_range = row_streamed ? args.groupset_size : stride;
  RowTileLane lane =
    GetRowTileLane(static_cast<unsigned int>(block),
                   thread_idx,
                   row_streamed and not packed_rows ? ROW_WAVE_SIZE : slot.tile_width,
                   tile_range,
                   row_streamed ? stride / args.groupset_size : 1);
  if (not lane.SelectCell(slot.num_cells, tile_range, packed_rows))
    return;
  if constexpr (not row_streamed)
  {
    if (lane.group >= stride)
      return;
    lane.angle = lane.group / args.groupset_size;
    lane.group -= lane.angle * args.groupset_size;
  }
  const auto cell_idx = lane.cell;
  const auto angle_group_idx = lane.angle * args.groupset_size + lane.group;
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
    static_assert(fixed_ndofs == GetRowShapeTraits<row_shape>().nodes);
    constexpr auto faces = GetRowShapeTraits<row_shape>().faces;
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
  quadrature.GetDirectionView(direction, args.directions[lane.angle]);
  if constexpr (fixed_ndofs == CBCD_ALL_CELL_DOFS)
  {
    SweepDispatch<SweepKind::CBC, max_ndofs, time_dependent>(cell.num_nodes,
                                                             args,
                                                             cell,
                                                             direction,
                                                             cell_edge_data,
                                                             angle_group_idx,
                                                             lane.group,
                                                             num_moments);
  }
  else if constexpr (row_streamed)
  {
    SweepRows<row_shape, SweepKind::CBC, packed_rows, time_dependent>(index,
                                                                      args,
                                                                      cell,
                                                                      direction,
                                                                      cell_edge_data,
                                                                      angle_group_idx,
                                                                      lane.group,
                                                                      num_moments,
                                                                      slot.tile_width);
  }
  else
    Sweep<fixed_ndofs, SweepKind::CBC, time_dependent, true>(
      args, cell, direction, cell_edge_data, angle_group_idx, lane.group, num_moments);
}

#if defined(__NVCC__) || defined(__HIPCC__)
/**
 * Sweep ready cells.
 * Each logical block belongs to one slot and covers cells and a tile of angle/group pairs.
 * Only available when `__NVCC__` or `__HIPCC__` is defined. A work-group handles one logical block.
 *
 * The argument table holds the groupset angular-flux pointer for each angle set.
 * fixed_ndofs selects a register-resident system for that cell size. Zero dispatches per cell
 * through max_ndofs with the occupancy request CBCD_ALL_COUNTS_MIN_WAVES_PER_EU.
 * The selected kernel must cover all cells on the rank.
 *
 * \tparam Launch Launch metadata type.
 * \tparam fixed_ndofs Fixed cell node count, or CBCD_ALL_CELL_DOFS for variable node counts.
 * \tparam row_shape Cell shape of the row sweep, or GHOST for no row sweep.
 * \tparam packed_rows See SweepRows.
 * \tparam max_ndofs Maximum cell node count for the kernel.
 * \tparam time_dependent Whether to solve a theta stage of a time step.
 * \param index Work-group and thread indices.
 * \param launch_parameter Launch metadata passed by value.
 * \param arguments Rank-local sweep arguments in device memory.
 */
template <typename Launch,
          std::uint32_t fixed_ndofs,
          CellType row_shape = CellType::GHOST,
          bool packed_rows = false,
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
  CBCDSweepBlock<Launch, fixed_ndofs, row_shape, packed_rows, max_ndofs, time_dependent>(
    index, launch, arguments, index.get_group<0>(), index.get_local_id<0>());
}
#else
/**
 * Sweep ready cells.
 * Each logical block belongs to one slot and covers cells and a tile of angle/group pairs.
 * Only available when neither `__NVCC__` nor `__HIPCC__` is defined. A work-group strides over
 * logical blocks and reads the launch metadata from device memory.
 *
 * The argument table holds the groupset angular-flux pointer for each angle set.
 * fixed_ndofs selects a register-resident system for that cell size. Zero dispatches per cell
 * through max_ndofs.
 * The selected kernel must cover all cells on the rank.
 *
 * \tparam Launch Launch metadata type.
 * \tparam fixed_ndofs Fixed cell node count, or CBCD_ALL_CELL_DOFS for variable node counts.
 * \tparam row_shape Cell shape of the row sweep, or GHOST for no row sweep.
 * \tparam packed_rows See SweepRows.
 * \tparam max_ndofs Maximum cell node count for the kernel.
 * \tparam time_dependent Whether to solve a theta stage of a time step.
 * \param index Work-group and thread indices.
 * \param launch Launch metadata in device memory.
 * \param arguments Rank-local sweep arguments in device memory.
 * \param num_blocks Number of logical blocks in the launch.
 */
template <typename Launch,
          std::uint32_t fixed_ndofs,
          CellType row_shape = CellType::GHOST,
          bool packed_rows = false,
          std::uint32_t max_ndofs = LBSProblem::max_dofs_gpu,
          bool time_dependent = false>
__CRB_GLOBAL_FUNC__ void
CBCDFusedSweepKernel(crb::Index index,
                     const Launch* launch,
                     const Arguments<SweepKind::CBC>* arguments,
                     std::uint64_t num_blocks)
{
  CBCDGridStride(
    index,
    num_blocks,
    [=](std::uint64_t block_idx, unsigned int thread_idx)
    {
      CBCDSweepBlock<Launch, fixed_ndofs, row_shape, packed_rows, max_ndofs, time_dependent>(
        index, *launch, arguments, block_idx, thread_idx);
      if constexpr (row_shape != CellType::GHOST)
        if (num_blocks - block_idx > index.get_group_range<0>())
          index.sync_sub_group();
    });
}
#endif

#if defined(__NVCC__) || defined(__HIPCC__)
/**
 * Parameter types of a kernel, after the compiler drops top-level qualifiers.
 * Only available when `__NVCC__` or `__HIPCC__` is defined.
 *
 * \tparam Kernel Kernel function pointer type.
 */
template <typename Kernel>
struct CBCDKernelParameters;

/**
 * Parameter types of a kernel function pointer.
 * Only available when `__NVCC__` or `__HIPCC__` is defined.
 *
 * \tparam Parameters Kernel parameter types.
 */
template <typename... Parameters>
struct CBCDKernelParameters<void (*)(Parameters...)>
{
  using Type = std::tuple<Parameters...>;
};

/**
 * Check that CBCD_ExplicitArguments mirrors the kernel parameters.
 * The mirror must list the real kernel parameters in order.
 * The layout checks above and the kernarg read of GetKernelLaunch depend on it.
 * Only available when `__NVCC__` or `__HIPCC__` is defined.
 *
 * \tparam Launch Launch metadata type.
 * \return True if the kernel parameters have the expected types and order.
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

/**
 * Query the occupancy of a by-value CBCD sweep kernel.
 * - If `__NVCC__` or `__HIPCC__` is defined, query the compiled kernel.
 * - Otherwise, return zero.
 *
 * \tparam launch_class Launch metadata class index.
 * \tparam fixed_ndofs Fixed cell node count, or CBCD_ALL_CELL_DOFS for variable node counts.
 * \tparam max_ndofs Maximum cell node count for the kernel.
 * \tparam time_dependent Whether to solve a theta stage of a time step.
 * \tparam row_shape Cell shape of the packed row sweep, or GHOST for no row sweep.
 * \param shared_bytes Dynamic shared memory of one block, in bytes.
 * \return Resident blocks per compute unit. Zero for an unused launch class, and on SYCL, which
 *         has no query for them.
 */
template <std::size_t launch_class,
          std::uint32_t fixed_ndofs,
          std::uint32_t max_ndofs = LBSProblem::max_dofs_gpu,
          bool time_dependent = false,
          CellType row_shape = CellType::GHOST>
unsigned int
GetCBCDResidentBlocksAs([[maybe_unused]] std::size_t shared_bytes)
{
#if defined(__NVCC__) || defined(__HIPCC__)
  if constexpr (IsCBCDLaunchClassUsed(launch_class))
  {
    return crb::get_resident_blocks<&CBCDFusedSweepKernel<CBCD_LaunchClass<launch_class>,
                                                          fixed_ndofs,
                                                          row_shape,
                                                          row_shape != CellType::GHOST,
                                                          max_ndofs,
                                                          time_dependent>>(threshold, shared_bytes);
  }
#endif
  return 0;
}

/**
 * Submit a fused CBCD sweep kernel on the stream of the owning worker.
 * Launch metadata passed by value is copied on submission. For a device pointer, the lane
 * retains the metadata until completion. Keep the argument and pointer tables and the buffers
 * they reference alive until the stream finishes in either case.
 *
 * \tparam Launch Launch metadata type.
 * \tparam fixed_ndofs Fixed cell node count, or CBCD_ALL_CELL_DOFS for variable node counts.
 * \tparam row_shape Cell shape of the row sweep, or GHOST for no row sweep.
 * \tparam packed_rows See SweepRows.
 * \tparam max_ndofs Maximum cell node count for the kernel.
 * \tparam time_dependent Whether to solve a theta stage of a time step.
 * \param launch Batch metadata for the kernel.
 * \param arguments Device arguments indexed by angle set.
 * \param stream Lane stream and launch configuration.
 */
template <typename Launch,
          std::uint32_t fixed_ndofs,
          CellType row_shape = CellType::GHOST,
          bool packed_rows = false,
          std::uint32_t max_ndofs = LBSProblem::max_dofs_gpu,
          bool time_dependent = false>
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
    shared_bytes = GetRowSharedBytes<row_shape, packed_rows>(launch.GetSlot(0).tile_width);
  const crb::Dim3 grid_size(static_cast<unsigned int>(num_blocks));
  crb::KernelLauncher<
    CBCDFusedSweepKernel<Launch, fixed_ndofs, row_shape, packed_rows, max_ndofs, time_dependent>>(
    grid_size, block_size, shared_bytes, stream)
    .launch_checked(launch, arguments, num_blocks);
#else
  static_assert(std::is_same_v<Launch, CBCD_Launch>);
  const crb::Dim3 grid_size(
    static_cast<unsigned int>(std::min<std::uint64_t>(num_blocks, stream.grid_blocks)));
  std::size_t shared_bytes = CBCD_DYNAMIC_SHARED_BYTES;
  if constexpr (row_shape != CellType::GHOST)
    shared_bytes = GetRowSharedBytes<row_shape, packed_rows>(
      packed_rows ? launch.GetSlot(0).tile_width : ROW_WAVE_SIZE);
  constexpr std::uint32_t sub_group_size = row_shape == CellType::GHOST ? 0 : ROW_WAVE_SIZE;
  crb::KernelLauncher<
    CBCDFusedSweepKernel<Launch, fixed_ndofs, row_shape, packed_rows, max_ndofs, time_dependent>,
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
 * \tparam launch_class Launch metadata class index.
 * \tparam fixed_ndofs Fixed cell node count, or CBCD_ALL_CELL_DOFS for variable node counts.
 * \tparam row_shape Cell shape of the row sweep, or GHOST for no row sweep.
 * \tparam packed_rows See SweepRows.
 * \tparam max_ndofs Maximum cell node count for the kernel.
 * \tparam time_dependent Whether to solve a theta stage of a time step.
 * \param launch Batch metadata for the kernel.
 * \param arguments Device arguments indexed by angle set.
 * \param stream Lane stream and launch configuration.
 */
template <std::size_t launch_class,
          std::uint32_t fixed_ndofs,
          CellType row_shape = CellType::GHOST,
          bool packed_rows = false,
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
                         row_shape,
                         packed_rows,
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
  /// Launch function of the kernel.
  CBCD_LaunchFunction launch;
  /// Query for the resident blocks per compute unit (see GetCBCDResidentBlocksAs).
  unsigned int (*resident_blocks)(std::size_t shared_bytes);
};

/// DOF count of a tetrahedron, the smallest supported 3D cell.
inline constexpr std::uint32_t CBCD_MIN_3D_DOFS = 4;

/**
 * Choose the fused kernel for the local cell node count range.
 * Start at four DOFs, the smallest 3D cell count.
 * Double each cap up to the supported limit. This keeps the number of compiled ranges logarithmic
 * in the maximum supported DOF count.
 *
 * \tparam launch_class Launch metadata class index.
 * \tparam time_dependent Whether to solve a theta stage of a time step.
 * \tparam cap Largest DOF count of the first range to try.
 * \param max_cell_dofs Largest cell node count in the local mesh.
 * \return Kernel functions for the selected range.
 */
template <std::size_t launch_class,
          bool time_dependent = false,
          std::uint32_t cap = std::min(CBCD_MIN_3D_DOFS, LBSProblem::max_dofs_gpu)>
CBCDRangeKernel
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
                                  CellType::GHOST,
                                  false,
                                  cap,
                                  time_dependent>,
          &GetCBCDResidentBlocksAs<launch_class, CBCD_ALL_CELL_DOFS, cap, time_dependent>};
}

extern template CBCDRangeKernel SelectCBCDRangeKernel<0>(unsigned int);
extern template CBCDRangeKernel SelectCBCDRangeKernel<0, true>(unsigned int);

} // namespace opensn::gpu_kernel
