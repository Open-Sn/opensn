// SPDX-FileCopyrightText: 2025 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#pragma once

#include "caribou/main.hpp"
#include "modules/linear_boltzmann_solvers/lbs_problem/outflow/outflow_bank.h"
#include <cstdint>
#include <memory>
#include <vector>

namespace crb = caribou;

namespace opensn
{

class LBSProblem;

/**
 * GPU-side carrier for face outflow tally storage.
 *
 * The carrier mirrors the OutflowBank's contiguous host storage on the device and delegates
 * face offset lookups to the bank.
 */
class OutflowCarrier
{
public:
  /**
   * Construct a device carrier for a problem's outflow bank.
   * \param lbs_problem Problem that owns the host-side outflow bank.
   * \note The referenced outflow bank must outlive this carrier.
   */
  OutflowCarrier(LBSProblem& lbs_problem);
  ~OutflowCarrier();
  OutflowCarrier(const OutflowCarrier&) = delete;
  OutflowCarrier& operator=(const OutflowCarrier&) = delete;

  /// Make inactive groups current on the device and mark the returned active slice incomplete.
  DeviceOutflowSlice
  BeginSweep(unsigned int first_group, unsigned int last_group, unsigned int num_groups);

  /// Clear a prepared slice when there is no device source kernel to do it.
  static void ClearOnDevice(DeviceOutflowSlice slice,
                            unsigned int first_group,
                            unsigned int active_groups,
                            unsigned int num_groups);

  /// Mark the active groups valid after all device writes for their sweep have completed.
  void CompleteSweep(unsigned int first_group, unsigned int last_group);

  /**
   * Return the base pointer to device outflow storage.
   * \return Device pointer to the first outflow value, or null when no device storage exists.
   */
  double* GetDevicePtr() { return device_outflows_.get(); }

  /**
   * Return the first group offset for a face.
   * \param cell_local_idx Cell index local to the current process.
   * \param face_idx Face index local to the cell.
   * \return Offset of the face's first group value in device outflow storage.
   * \throw std::out_of_range If the cell-face pair is not present.
   */
  std::uint64_t GetOffset(const std::uint32_t& cell_local_idx, const std::uint32_t& face_idx);

  /// Return whether a face has device outflow storage.
  bool HasOffset(const std::uint32_t& cell_local_idx, const std::uint32_t& face_idx);

private:
  /**
   * Make the current outflow values available on the host.
   * \param access How the host operation uses the outflow data.
   */
  void ObserveHost(OutflowHostAccess access);
  /// Copy the host outflow values to the device.
  void CopyToDevice();
  /// Copy the device outflow values to the host.
  void CopyFromDevice();

  /// Host-side owner of outflow values and face offsets.
  OutflowBank& bank_;

  // Obtain this before installing the observer to avoid recursive access during copies.
  std::vector<double>& host_outflows_;
  std::shared_ptr<OutflowHostObserver> host_access_;

  /// Storage location of the current outflow values.
  enum class Authority
  {
    HOST,
    BOTH,
    DEVICE
  };
  /// Storage location that holds the current outflow values.
  Authority authority_ = Authority::HOST;

  // A partial clear invalidates the slice until a successful sweep refills it.
  std::vector<bool> incomplete_groups_;

  /// Device mirror of the host outflow value array.
  crb::DeviceMemory<double> device_outflows_;
  unsigned int max_grid_blocks_ = 0;
};

} // namespace opensn
