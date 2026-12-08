// SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#pragma once

#include <cstdint>
#include <string>

namespace opensn
{

/// Owners of GPU memory. The end-of-run memory report shows the memory of each owner.
enum class DeviceMemoryCategory : unsigned int
{
  /// Angular flux banks of the device FLUDS and the saved angular fluxes.
  SWEEP_BANKS = 0,
  /// Face-node tables, face-row tables and boundary maps of the device FLUDS.
  FACE_TABLES = 1,
  /// Data of the device source.
  SOURCES = 2,
  /// Device copies of the scalar flux and of the source moments.
  FLUX_MIRRORS = 3,
  /// Host buffers that hold MPI messages when MPI cannot read device memory.
  COMM_STAGING = 4,
  /// Kernel arguments, batch slots, level lists and angle indices of the device sweeps.
  LAUNCH_METADATA = 5,
  /// Mesh, cross-section and quadrature carriers.
  CARRIERS = 6,
  /// Device outflow tallies.
  OUTFLOW = 7,
  /// Device boundary angular fluxes.
  BOUNDARIES = 8
};

/**
 * Registers the categories of DeviceMemoryCategory with caribou, in the order of their values. The
 * first call registers them and the next calls do nothing. Thus the category identifiers are the
 * same on all ranks, and ranks can combine the values of a category by its identifier. Thread
 * safe. Does nothing without GPU support.
 */
void RegisterDeviceMemoryCategories();

/**
 * Scope in which the GPU memory allocations of the calling thread count under a category.
 *
 * The memory that counts is the device memory, the pinned host memory and the registered host
 * memory that caribou allocates. Each allocation keeps its category until it is freed. Scopes can
 * nest; the innermost scope sets the category. A scope has no effect on other threads: a thread
 * without a scope counts its allocations as "other". Does nothing without GPU support. The cost is
 * one thread-local read and write when the scope starts and ends.
 */
class DeviceMemoryScope
{
public:
  explicit DeviceMemoryScope(DeviceMemoryCategory category);
  // CPU and GPU consumers need the same nontrivial destructor declaration.
  // NOLINTNEXTLINE(performance-trivially-destructible)
  ~DeviceMemoryScope();
  DeviceMemoryScope(const DeviceMemoryScope&) = delete;
  DeviceMemoryScope& operator=(const DeviceMemoryScope&) = delete;

private:
  /// Category that was current before the scope. Without GPU support, it is not used.
  [[maybe_unused]] std::uint16_t previous_ = 0;
};

/**
 * Logs, with the rank prefix, the device memory that OpenSn tracks on this rank and the memory
 * that the GPU runtime reports in use on the current device. The difference is the memory that
 * OpenSn does not track: runtime contexts, kernel code, kernel scratch memory, MPI buffers, other
 * libraries, and other processes on the same GPU.
 *
 * Does nothing at verbosity 0, without GPU support, or when `gpu_in_use` is false and this rank
 * made no device allocation. The query is slow, so call this function at setup points only. Not
 * collective. When the backend does not give the free memory (SYCL without the Intel free-memory
 * query), the line does not show the runtime value. A failed query gives a line that tells the
 * cause and does not stop the run.
 *
 * \param point Name of the point in the run, for example "after problem setup".
 * \param gpu_in_use Whether the caller knows that this rank uses the GPU.
 */
void LogDeviceMemoryCheck(const std::string& point, bool gpu_in_use = false);

} // namespace opensn
