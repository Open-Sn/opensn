// SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#pragma once

#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep_chunks/gpu_kernel/arguments.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep_chunks/gpu_kernel/cbcd_sweep_launch.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep_chunks/gpu_kernel/cbcd_grid_stride.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep_chunks/gpu_kernel/main.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep_chunks/gpu_kernel/round_up.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep_chunks/gpu_kernel/row_tile.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep_chunks/gpu_kernel/cbcd_sweep_rows.h"
#include "caribou/main.hpp"
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <limits>
#include <tuple>
#include <type_traits>

namespace crb = caribou;

namespace opensn::gpu_kernel
{

/// Sentinel selecting the kernel that dispatches every supported cell DOF count.
inline constexpr std::uint32_t CBCD_ALL_CELL_DOFS = 0;

/// HIP: smallest number of waves of the all-counts kernel on each execution unit (SIMD). The
/// all-counts kernel compiles every cell DOF count up to LBSProblem::max_dofs_gpu, and the largest
/// count sets its register count, also for blocks of smaller cells. Four waves is the budget that
/// HIP Clang gives a kernel without a launch bound (1024 threads: 16 waves of 64 threads on the
/// four execution units of a compute unit), which is 128 VGPRs per thread. The larger cell sizes
/// then spill to scratch memory. On gfx942 with mixed tetrahedral and prismatic cells, this budget
/// sweeps about twice as fast as the one wave that the full register count allows. Fixed-DOF
/// kernels set no limit.
inline constexpr unsigned int CBCD_ALL_COUNTS_MIN_WAVES_PER_EU = 4;

/// HIP: smallest number of waves on each execution unit for the kernel of fixed_ndofs.
template <std::uint32_t fixed_ndofs>
inline constexpr unsigned int CBCD_MIN_WAVES_PER_EU =
  fixed_ndofs == CBCD_ALL_CELL_DOFS ? CBCD_ALL_COUNTS_MIN_WAVES_PER_EU : 1U;

inline constexpr unsigned int CBCD_DYNAMIC_SHARED_BYTES = 0;

/// Explicit kernel argument layout for size and alignment checks.
/// CUDA and HIP pass metadata by value. SYCL passes a device pointer.
template <typename Launch>
struct CBCD_ExplicitArguments
{
#ifdef __NVCC__
  crb::Index index;
#endif
#if defined(__NVCC__) || defined(__HIPCC__)
  Launch launch;
#else
  const Launch* launch;
#endif
  const Arguments<SweepKind::CBC>* arguments;
  double* const* saved_psi;
  std::uint64_t num_blocks;
};

template <typename Launch>
constexpr bool
IsCBCDExplicitArgumentLayoutValid()
{
  using Explicit = CBCD_ExplicitArguments<Launch>;
#ifdef __NVCC__
  constexpr auto launch_offset = alignof(Launch);
#else
  constexpr std::size_t launch_offset = 0;
#endif
  return std::is_standard_layout_v<Explicit> and std::is_trivially_copyable_v<Explicit> and
         offsetof(Explicit, launch) == launch_offset and
         offsetof(Explicit, arguments) == launch_offset + sizeof(Explicit::launch) and
         sizeof(Explicit) - sizeof(Explicit::launch) <= CBCD_OTHER_PARAMETER_ALLOWANCE;
}

static_assert(IsCBCDExplicitArgumentLayoutValid<CBCD_LaunchClass<0>>() and
                IsCBCDExplicitArgumentLayoutValid<CBCD_LaunchClass<1>>() and
                IsCBCDExplicitArgumentLayoutValid<CBCD_LaunchClass<2>>(),
              "Device CBC's explicit kernel arguments exceed their selected allowance.");

/// Borrow launch metadata for this kernel invocation. The HIP kernel places it first so AMD
/// GPUs can read it at offset zero in the kernarg segment.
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
          bool quad = false>
__CRB_DEVICE_FUNC__ void
CBCDSweepBlock(const crb::Index& index,
               const Launch& launch,
               const Arguments<SweepKind::CBC>* __restrict__ arguments,
               double* const* __restrict__ saved_psi,
               const std::uint64_t block_idx,
               const unsigned int thread_idx)
{
  const auto [slot_idx, local_block_idx] = GetCBCDSlotBlock(launch, block_idx);
  const auto& slot = launch.slots[slot_idx];
  auto args = arguments[slot.angle_set_id];
  std::uint64_t cell_idx;
  unsigned int angle_idx;
  unsigned int group_idx;
  unsigned int angle_group_idx;
  if constexpr (packed_rows)
  {
    const auto group_count = args.groupset_size;
    const auto lane =
      GetRowTileLane(static_cast<unsigned int>(local_block_idx),
                     thread_idx,
                     slot.block_size_x,
                     group_count,
                     static_cast<unsigned int>(args.flud_data.stride_size / group_count));
    cell_idx = lane.cell;
    group_idx = lane.group;
    if (cell_idx >= slot.num_cells)
    {
      if constexpr (not crb::sync_lanes_needs_sub_group)
        return;
      // Every lane of a SYCL sub-group must reach the tile barriers of SweepRows. A tile past the
      // last cell sweeps the last cell as padding lanes.
      cell_idx = slot.num_cells - 1;
      group_idx = group_count;
    }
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
    // A block width that does not divide the block can leave unused threads.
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
  const auto* entries = &launch.entries[slot.first_entry];
  const auto cell_data = entries[has_remote_faces ? cell_idx : cell_idx / 2];
  const auto cell_local_idx = DecodeCBCDCellID(cell_data, cell_idx, has_remote_faces);
  const auto offsets = GetCBCDCellOffsets(entries, slot, cell_data);
  args.flud_data.incoming_payload_offsets = offsets.incoming;
  args.flud_data.outgoing_payload_offsets = offsets.outgoing;
  CellView cell;
  MeshView(args.mesh_data).GetCellView(cell, cell_local_idx);
  if constexpr (fixed_ndofs == CBCD_ALL_CELL_DOFS)
  {
    if (cell.num_nodes == 0)
      return;
  }
  else if (cell.num_nodes != fixed_ndofs)
    return;
  const auto* cell_edge_data = cbcd_rows::Cell(args.flud_index, cell_local_idx);
  QuadratureView quadrature(args.quad_data);
  auto num_moments = quadrature.num_moments;
  DirectionView direction;
  quadrature.GetDirectionView(direction, args.directions[angle_idx]);
  auto* slot_saved_psi = saved_psi[slot.angle_set_id];
  if constexpr (fixed_ndofs == CBCD_ALL_CELL_DOFS)
  {
    auto stride_idx = angle_group_idx;
    SweepDispatch<SweepKind::CBC>(cell.num_nodes,
                                  args,
                                  cell,
                                  direction,
                                  cell_edge_data,
                                  stride_idx,
                                  group_idx,
                                  num_moments,
                                  slot_saved_psi);
  }
  else if constexpr (row_streamed)
  {
    SweepRows<fixed_ndofs, SweepKind::CBC, packed_rows, quad>(index,
                                                              args,
                                                              cell,
                                                              direction,
                                                              cell_edge_data,
                                                              angle_group_idx,
                                                              group_idx,
                                                              num_moments,
                                                              slot_saved_psi,
                                                              slot.block_size_x);
  }
  else
    Sweep<fixed_ndofs, SweepKind::CBC, true>(args,
                                             cell,
                                             direction,
                                             cell_edge_data,
                                             angle_group_idx,
                                             group_idx,
                                             num_moments,
                                             slot_saved_psi);
}

/// Sweep ready cells. Each logical block belongs to one slot and covers cells and a tile of
/// angle/group pairs. SYCL strides over logical blocks. CUDA and HIP handle one per grid block,
/// letting compilers load unmodified sweep arguments before any stores.
///
/// The argument table and the saved-flux pointer table are separate read-only allocations.
/// fixed_ndofs selects a register-resident system for that cell size. Zero dispatches per cell
/// and keeps CBCD_ALL_COUNTS_MIN_WAVES_PER_EU waves per execution unit on HIP. Only dispatch a
/// fixed count on a matching local mesh.
#if defined(__NVCC__) || defined(__HIPCC__)
template <typename Launch,
          std::uint32_t fixed_ndofs,
          bool row_streamed = false,
          bool packed_rows = false,
          bool quad = false>
__CRB_GLOBAL_FUNC__ void
CRB_MIN_WAVES_PER_EU(CBCD_MIN_WAVES_PER_EU<fixed_ndofs>) CRB_LAUNCH_BOUNDS(threshold)
  CBCDFusedSweepKernel(
#ifdef __NVCC__
    crb::Index index,
#endif
    const CRB_GRID_CONSTANT Launch launch_parameter,
    const Arguments<SweepKind::CBC>* __restrict__ arguments,
    double* const* __restrict__ saved_psi,
    // The kernel does not read num_blocks, because the grid has one block for each logical block.
    // The parameter keeps the parameter list the same as CBCD_ExplicitArguments and the SYCL
    // kernel. IsCBCDKernelSignatureMirrored and IsCBCDExplicitArgumentLayoutValid check this
    // layout.
    std::uint64_t /*num_blocks*/)
{
#ifdef __HIPCC__
  const crb::Index index{};
#endif
  const Launch& launch = *GetKernelLaunch(&launch_parameter);
  CBCDSweepBlock<Launch, fixed_ndofs, row_streamed, packed_rows, quad>(
    index, launch, arguments, saved_psi, index.get_group<0>(), index.get_local_id<0>());
}
#else
template <typename Launch,
          std::uint32_t fixed_ndofs,
          bool row_streamed = false,
          bool packed_rows = false,
          bool quad = false>
__CRB_GLOBAL_FUNC__ void
CBCDFusedSweepKernel(crb::Index index,
                     const Launch* launch,
                     const Arguments<SweepKind::CBC>* arguments,
                     double* const* saved_psi,
                     std::uint64_t num_blocks)
{
  CBCDGridStride(index,
                 num_blocks,
                 [=](std::uint64_t block_idx, unsigned int thread_idx)
                 {
                   CBCDSweepBlock<Launch, fixed_ndofs, row_streamed, packed_rows, quad>(
                     index, *launch, arguments, saved_psi, block_idx, thread_idx);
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

/// The mirror CBCD_ExplicitArguments must list the real kernel parameters in order. The layout
/// checks above and the kernarg read of GetKernelLaunch depend on it.
template <typename Launch>
constexpr bool
IsCBCDKernelSignatureMirrored()
{
  using Actual = CBCDKernelParameters<decltype(&CBCDFusedSweepKernel<Launch, 0>)>::Type;
  using Mirror = std::tuple<
#ifdef __NVCC__
    crb::Index,
#endif
    Launch,
    const Arguments<SweepKind::CBC>*,
    double* const*,
    std::uint64_t>;
  return std::is_same_v<Actual, Mirror>;
}

static_assert(IsCBCDKernelSignatureMirrored<CBCD_LaunchClass<0>>() and
                IsCBCDKernelSignatureMirrored<CBCD_LaunchClass<1>>() and
                IsCBCDKernelSignatureMirrored<CBCD_LaunchClass<2>>(),
              "Update CBCD_ExplicitArguments when the device CBC kernel parameters change.");
#endif

#if defined(__NVCC__) || defined(__HIPCC__)
template <std::size_t launch_class, std::uint32_t fixed_ndofs>
unsigned int
GetCBCDResidentBlocksAs()
{
  if constexpr (IsCBCDLaunchClassUsed(launch_class))
  {
    return crb::get_resident_blocks<
      &CBCDFusedSweepKernel<CBCD_LaunchClass<launch_class>, fixed_ndofs>>(
      threshold, CBCD_DYNAMIC_SHARED_BYTES);
  }
  else
    return 0;
}

// Each all-counts kernel has its own translation unit. cbcd_fused_sweep_small.cu instantiates
// launch class 0 and cbcd_fused_sweep_medium.cu instantiates launch class 1. Class 2
// (CBCD_Launch) has no extern declaration because cbcd_sweep_chunk.cu, which selects the
// all-counts kernels, instantiates it implicitly. This also applies to LaunchCBCDFusedSweepAs.
extern template unsigned int GetCBCDResidentBlocksAs<0, CBCD_ALL_CELL_DOFS>();
extern template unsigned int GetCBCDResidentBlocksAs<1, CBCD_ALL_CELL_DOFS>();
#endif

/// Enqueue on the owning worker's stream. CUDA and HIP copy launch metadata on submission.
/// On SYCL the lane retains device metadata through queue completion. Keep the device argument
/// and pointer tables and the buffers they reference alive through completion on every backend.
template <typename Launch,
          std::uint32_t fixed_ndofs,
          bool row_streamed = false,
          bool packed_rows = false,
          bool quad = false>
void
LaunchCBCDFusedSweep(const Launch& launch,
                     const Arguments<SweepKind::CBC>* arguments,
                     double* const* saved_psi,
                     CBCD_LaunchStream& stream)
{
  assert(launch.num_slots != 0);
  const std::uint64_t num_blocks = launch.slots[launch.num_slots - 1].block_end;
  const crb::Dim3 block_size(threshold);
#if defined(__NVCC__) || defined(__HIPCC__)
  unsigned int shared_bytes = CBCD_DYNAMIC_SHARED_BYTES;
  if constexpr (packed_rows)
    shared_bytes =
      sizeof(WaveMatrices<fixed_ndofs, quad>) * (threshold / launch.slots[0].block_size_x);
  const crb::Dim3 grid_size(static_cast<unsigned int>(num_blocks));
#ifdef __HIPCC__
  // The AMD kernarg layout requires the by-value metadata to be the first kernel argument.
  crb::RawKernelLauncher<
    CBCDFusedSweepKernel<Launch, fixed_ndofs, row_streamed, packed_rows, quad>>(
    grid_size, block_size, shared_bytes, stream)
    .launch_checked(launch, arguments, saved_psi, num_blocks);
#else
  crb::KernelLauncher<CBCDFusedSweepKernel<Launch, fixed_ndofs, row_streamed, packed_rows, quad>>(
    grid_size, block_size, shared_bytes, stream)
    .launch_checked(launch, arguments, saved_psi, num_blocks);
#endif
#else
  static_assert(std::is_same_v<Launch, CBCD_Launch>);
  const crb::Dim3 grid_size(
    static_cast<unsigned int>(std::min<std::uint64_t>(num_blocks, stream.grid_blocks)));
  std::size_t shared_bytes = CBCD_DYNAMIC_SHARED_BYTES;
  if constexpr (row_streamed)
    shared_bytes = GetRowSharedBytes<fixed_ndofs, packed_rows, quad>(
      packed_rows ? launch.slots[0].block_size_x : ROW_WAVE_SIZE);
  // The row kernels synchronize the lanes of a tile in one sub-group of ROW_WAVE_SIZE work-items.
  constexpr std::uint32_t sub_group_size = row_streamed ? ROW_WAVE_SIZE : 0;
  crb::KernelLauncher<CBCDFusedSweepKernel<Launch, fixed_ndofs, row_streamed, packed_rows, quad>,
                      sub_group_size>(grid_size, block_size, shared_bytes, stream.queue)(
    stream.metadata, arguments, saved_psi, num_blocks);
#endif
}

/// Launch using a size class that fits the metadata. Keep each all-counts kernel in its own
/// translation unit so sweep dispatch can inline its arguments. Compile fixed-DOF kernels
/// separately to isolate register allocation from the all-counts kernels.
template <std::size_t launch_class,
          std::uint32_t fixed_ndofs,
          bool row_streamed = false,
          bool packed_rows = false,
          bool quad = false>
void
LaunchCBCDFusedSweepAs(const CBCD_Launch& launch,
                       const Arguments<SweepKind::CBC>* arguments,
                       double* const* saved_psi,
                       CBCD_LaunchStream& stream)
{
  if constexpr (launch_class + 1 == CBCD_NUM_LAUNCH_CLASSES)
    LaunchCBCDFusedSweep<CBCD_Launch, fixed_ndofs, row_streamed, packed_rows, quad>(
      launch, arguments, saved_psi, stream);
  else if constexpr (IsCBCDLaunchClassUsed(launch_class))
  {
    CBCD_LaunchClass<launch_class> sized;
    sized.CopyUsed(launch);
    LaunchCBCDFusedSweep<CBCD_LaunchClass<launch_class>,
                         fixed_ndofs,
                         row_streamed,
                         packed_rows,
                         quad>(sized, arguments, saved_psi, stream);
  }
}

// Class 2 has no extern declaration (see GetCBCDResidentBlocksAs).
extern template void LaunchCBCDFusedSweepAs<0, CBCD_ALL_CELL_DOFS>(const CBCD_Launch&,
                                                                   const Arguments<SweepKind::CBC>*,
                                                                   double* const*,
                                                                   CBCD_LaunchStream&);
extern template void LaunchCBCDFusedSweepAs<1, CBCD_ALL_CELL_DOFS>(const CBCD_Launch&,
                                                                   const Arguments<SweepKind::CBC>*,
                                                                   double* const*,
                                                                   CBCD_LaunchStream&);

} // namespace opensn::gpu_kernel
