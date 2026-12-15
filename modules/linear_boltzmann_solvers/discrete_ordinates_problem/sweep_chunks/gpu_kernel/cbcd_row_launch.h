// SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#pragma once

#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep_chunks/gpu_kernel/arguments.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep_chunks/gpu_kernel/cbcd_batch_slot.h"
#include "framework/mesh/mesh/cell.h"
#include "caribou/main.hpp"
#include <algorithm>
#include <array>
#include <cstdint>

namespace crb = caribou;

namespace opensn::gpu_kernel
{

/**
 * Budget for kernel launch metadata in bytes.
 * Reserve the other arguments when passing by value. A device pointer uses the small class.
 * - If `__NVCC__` and `__CUDA_ARCH_LIST__` are defined, see CBCDCUDALaunchBudget.
 * - If `__HIPCC__` is defined, the budget comes from CBCD_HIP_PARAMETER_BYTES.
 * - Otherwise, the budget is CBCD_SMALL_LAUNCH_BYTES.
 */
inline constexpr std::size_t CBCD_LAUNCH_BYTES =
#if defined(__NVCC__) && defined(__CUDA_ARCH_LIST__)
  CBCDCUDALaunchBudget(__CUDACC_VER_MAJOR__, __CUDACC_VER_MINOR__, std::min({__CUDA_ARCH_LIST__}));
#elif defined(__HIPCC__)
  CBCD_HIP_PARAMETER_BYTES - CBCD_OTHER_PARAMETER_ALLOWANCE;
#else
  CBCD_SMALL_LAUNCH_BYTES;
#endif

/**
 * Metadata size classes in bytes, smallest first.
 * Dispatch uses the smallest distinct class that fits.
 */
inline constexpr std::array CBCD_LAUNCH_CLASS_BYTES{CBCD_SMALL_LAUNCH_BYTES, CBCD_LAUNCH_BYTES};

/// Number of positions in the launch-function table, including duplicate size classes.
inline constexpr std::size_t CBCD_NUM_LAUNCH_CLASSES = CBCD_LAUNCH_CLASS_BYTES.size();

template <std::size_t launch_class>
using CBCD_LaunchClass = CBCD_LaunchOf<CBCD_LAUNCH_CLASS_BYTES[launch_class]>;

using CBCD_Launch = CBCD_LaunchClass<CBCD_NUM_LAUNCH_CLASSES - 1>;

/**
 * Check whether a launch class differs in size from the next class.
 * The full-budget class is always used.
 *
 * \param launch_class Launch class index.
 * \return True if launches use the class.
 */
constexpr bool
IsCBCDLaunchClassUsed(std::size_t launch_class)
{
  return launch_class + 1 == CBCD_NUM_LAUNCH_CLASSES or
         CBCD_LAUNCH_CLASS_BYTES[launch_class] < CBCD_LAUNCH_CLASS_BYTES[launch_class + 1];
}

// NOLINTNEXTLINE(misc-redundant-expression)
static_assert(IsCBCDLaunchLayoutValid<CBCD_LAUNCH_CLASS_BYTES[0]>() and
                IsCBCDLaunchLayoutValid<CBCD_LAUNCH_CLASS_BYTES[1]>(),
              "Device CBC launch header, slots, entries or metadata extent changed.");

#if defined(SYCL_LANGUAGE_VERSION) && defined(__INTEL_LLVM_COMPILER)
/**
 * Borrowed submission state, retained by its owning lane until completion.
 * Only available when `SYCL_LANGUAGE_VERSION` and `__INTEL_LLVM_COMPILER` are defined.
 */
struct CBCD_LaunchStream
{
  /// Stream that receives the launch.
  crb::Stream& queue;
  /// Device pointer to the launch metadata.
  const CBCD_Launch* metadata;
  /// Largest number of work-groups in the launch.
  std::uint32_t grid_blocks;
};
#else
using CBCD_LaunchStream = crb::Stream;
#endif

using CBCD_LaunchFunction = void (*)(const CBCD_Launch& launch,
                                     const Arguments<SweepKind::CBC>* arguments,
                                     CBCD_LaunchStream& stream);

/**
 * Return fixed-DOF launch functions by size class, all null if the count is unsupported.
 *
 * \param ndofs DOF count of every local cell.
 * \param time_dependent Select the transient kernel.
 * \return Launch function of each size class.
 */
std::array<CBCD_LaunchFunction, CBCD_NUM_LAUNCH_CLASSES>
CBCDFixedSweepLaunches(std::uint32_t ndofs, bool time_dependent);

/**
 * Return row launch functions by size class for the selected cell shape.
 *
 * \param shape Cell type with a row kernel.
 * \param packed True for packed rows (see SweepRows).
 * \param time_dependent Select the transient kernel.
 * \return Launch function of each size class.
 * \throw std::logic_error If the shape has no row kernel.
 */
std::array<CBCD_LaunchFunction, CBCD_NUM_LAUNCH_CLASSES> CBCDRowSweepLaunches(CellType shape,
                                                                              bool packed);

/**
 * Get the fixed kernel's resident blocks per compute unit by size class (zero on SYCL).
 *
 * \param ndofs DOF count of every local cell.
 * \param time_dependent Select the transient kernel.
 * \return Resident blocks. Zero for an unused size class and for an unsupported count.
 */
std::array<unsigned int, CBCD_NUM_LAUNCH_CLASSES> CBCDFixedResidentBlocks(std::uint32_t ndofs,
                                                                          bool time_dependent);

/**
 * Get the resident blocks per compute unit of a packed CBC row kernel by launch size class.
 *
 * \param shape Cell type with a row kernel.
 * \param tile_width Lanes in one tile.
 * \return Resident blocks. Zero for an unused size class, if the kernel cannot run with this tile
 *         width, and on SYCL, which has no query for them.
 * \throw std::logic_error If the shape has no row kernel.
 */
std::array<unsigned int, CBCD_NUM_LAUNCH_CLASSES> CBCDRowResidentBlocks(CellType shape,
                                                                        unsigned int tile_width);

} // namespace opensn::gpu_kernel
