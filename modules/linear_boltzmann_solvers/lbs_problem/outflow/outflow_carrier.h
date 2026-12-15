// SPDX-FileCopyrightText: 2025 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#pragma once

#include "modules/linear_boltzmann_solvers/lbs_problem/outflow/outflow_bank.h"
#include "caribou/main.hpp"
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

  /**
   * Make inactive groups current on the device, mark the active groups incomplete, and clear them.
   * The clear runs on the null stream without a wait of the host.
   * \param first_group First active group.
   * \param last_group Last active group, inclusive.
   * \param num_groups Number of groups stored for each face.
   * \throw std::invalid_argument If the groups do not match the bank.
   */
  void BeginSweep(unsigned int first_group, unsigned int last_group, unsigned int num_groups);

  /**
   * Mark the active groups valid after all device writes for their sweep have completed.
   * \param first_group First active group.
   * \param last_group Last active group, inclusive.
   */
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
   * \throw std::runtime_error If the operation needs device values of an incomplete group.
   */
  void ObserveHost(OutflowHostAccess access);
  /// Copy the host outflow values to the device.
  void CopyToDevice();
  /**
   * Copy the device outflow values to the host.
   * \throw std::runtime_error If the tallies of any group are incomplete.
   */
  void CopyFromDevice();

  /// Host-side owner of outflow values and face offsets.
  OutflowBank& bank_;

  /// Host values of the bank, borrowed before the hook is set so that copies do not call it.
  std::vector<double>& host_outflows_;
  /// Hook shared with the bank and its views. The destructor clears it.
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

  /// Whether each group was cleared for a sweep that has not completed.
  std::vector<bool> incomplete_groups_;

  /// Device mirror of the host outflow value array.
  crb::DeviceMemory<double> device_outflows_;
  /// Largest block count of one launch.
  unsigned int max_grid_blocks_ = 0;
};

} // namespace opensn
