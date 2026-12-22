// SPDX-FileCopyrightText: 2025 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#pragma once

#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep/fluds/aahd_fluds_common_data.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep/fluds/fluds.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep/angle_set/angle_set.h"
#include "modules/linear_boltzmann_solvers/lbs_problem/groupset/lbs_groupset.h"
#include "framework/mesh/mesh/mesh.h"
#include "caribou/main.hpp"
#include <cstdint>

namespace crb = caribou;

namespace opensn
{

class DiscreteOrdinatesProblem;

/// Host-device bank storage structure for device-transportable FLUDS.
struct AAHD_Bank
{
  AAHD_Bank() = default;
  /// Construct and allocate memory.
  AAHD_Bank(std::size_t size) : host_storage(size, 0.0), device_storage(size) {}

  AAHD_Bank(const AAHD_Bank& other);
  AAHD_Bank& operator=(const AAHD_Bank& other);
  AAHD_Bank(AAHD_Bank&& other) = default;
  AAHD_Bank& operator=(AAHD_Bank&& other) = default;

  /// Clear host and device storage.
  void Clear();
  /// Upload data from host to device.
  void UploadToDevice();
  /// Upload data from host to device asynchronously.
  void UploadToDevice(crb::Stream& stream);
  /// Download data from device to host.
  void DownloadToHost();
  /// Download data from device to host asynchronously.
  void DownloadToHost(crb::Stream& stream);

  /// Check if the bank is not initialized.
  bool IsNotInitialized() const { return device_storage.get() == nullptr; }

  /// Host storage for the bank.
  crb::HostVector<double> host_storage;
  /// Device storage for the bank.
  crb::DeviceMemory<double> device_storage;
};

/// Delayed local bank storage structure.
struct AAHD_DelayedLocalBank : public AAHD_Bank
{
  AAHD_DelayedLocalBank() = default;
  /// Member constructor.
  AAHD_DelayedLocalBank(std::size_t size, std::size_t stride_size);

  /// Update views.
  void UpdateViews(std::span<double>& view, std::span<double>& old_view);
  /// Set new delayed values to old delayed values.
  void SetOldToNew();
  /// Set old delayed values to new delayed values.
  void SetNewToOld();
  /// Upload the old delayed values to the device asynchronously.
  void UploadOldToDevice(crb::Stream& stream);

  /// Get the device storage the sweep reads the old delayed values from.
  double* GetOldDeviceStorage() const;

  /// Host storage for old delayed bank.
  crb::HostVector<double> host_old_storage;
  /// Device storage for old delayed bank. It is always allocated: the sweep reads the old values
  /// from it, with or without integrated memory, while it writes the new values to device_storage.
  crb::DeviceMemory<double> device_old_storage;
};

/// Non-local bank storage structure.
struct AAHD_NonLocalBank : public AAHD_Bank
{
  AAHD_NonLocalBank() = default;
  /// Member constructor.
  AAHD_NonLocalBank(const std::vector<std::size_t>& loc_sizes,
                    const std::vector<std::size_t>& loc_offsets,
                    std::size_t stride);

  /// Update views.
  void UpdateViews(std::vector<std::span<double>>& views);

  /// Reference to the sizes of each location.
  const std::vector<std::size_t>* location_sizes = nullptr;
  /// Reference to the offsets of each location.
  const std::vector<std::size_t>* location_offsets = nullptr;
  /// Stride size.
  std::size_t stride_size = 0;
};

/// Non-local delayed bank storage structure.
struct AAHD_NonLocalDelayedBank : public AAHD_NonLocalBank
{
  AAHD_NonLocalDelayedBank() = default;
  /// Member constructor.
  AAHD_NonLocalDelayedBank(const std::vector<std::size_t>& loc_sizes,
                           const std::vector<std::size_t>& loc_offsets,
                           std::size_t stride);

  /// Update views.
  void UpdateViews(std::vector<std::span<double>>& current_delayed_views,
                   std::vector<std::span<double>>& old_delayed_views);
  /// Set current delayed views to old delayed views.
  void SetNewToOld();
  /// Set old delayed views to current delayed views.
  void SetOldToNew();

  /// Host storage for current delayed bank.
  crb::HostVector<double> host_current_storage;
  /// Device storage for current delayed bank.
  crb::DeviceMemory<double> device_current_storage;
};

/// AAH FLUDS for device.
class AAHD_FLUDS : public FLUDS
{
public:
  /// \name Constructor
  /// \{
  /**
   * Construct and allocate memory for the FLUDS on both the host and device.
   *
   * \param num_groups Number of groups of the groupset.
   * \param num_angles Number of directions of the angle set.
   * \param common_data Data shared by the angle sets of a sweep ordering.
   * \param energy_slope Whether every face node also holds the CSDA energy slope of each
   *        direction and group. The slopes follow the node's angular fluxes in every bank, so the
   *        delayed and non-local views, and the messages between ranks, hold both.
   */
  AAHD_FLUDS(unsigned int num_groups,
             std::size_t num_angles,
             const AAHD_FLUDSCommonData& common_data,
             bool energy_slope);
  /// \}

  /// \name Deallocate banks
  /// \{
  /// Clear local and non-local incoming banks.
  void ClearLocalAndReceivePsi() override {}
  /// Clear non-local outgoing banks.
  void ClearSendPsi() override {}
  /// \}

  /// \name Allocate memory for banks
  /// \{
  /// Allocate internal local psi storage.
  void AllocateInternalLocalPsi() override {}
  /// Allocate delayed local psi storage (both old and new).
  void AllocateDelayedLocalPsi() override;
  /// Allocate non-local incoming psi storage.
  void AllocatePrelocIOutgoingPsi() override {}
  /// Allocate non-local delayed incoming psi storage.
  void AllocateDelayedPrelocIOutgoingPsi() override;
  /// Allocate non-local outgoing psi storage.
  void AllocateOutgoingPsi() override {}
  /// \}

  /// \name Size getters
  /// \{
  /// Get size of non-local incoming bank.
  std::size_t GetNonLocalIncomingNumUnknowns(std::size_t loc) const
  {
    return common_data_.GetNumNonLocalIncomingNodes()[loc] * node_stride_;
  }
  /// Get size of non-local delayed incoming bank
  std::size_t GetNonLocalDelayedIncomingNumUnknowns(std::size_t loc) const
  {
    return common_data_.GetNumNonLocalDelayedIncomingNodes()[loc] * node_stride_;
  }
  /// Get size of non-local outgoing bank
  std::size_t GetNonLocalOutgoingNumUnknowns(std::size_t loc) const
  {
    return common_data_.GetNumNonLocalOutgoingNodes()[loc] * node_stride_;
  }
  /// Get number of groups by number of angles
  std::size_t GetStrideSize() const { return num_groups_and_angles_; }
  /// Get the number of values per face node: GetStrideSize(), or twice that with energy slopes.
  std::size_t GetNodeStride() const { return node_stride_; }
  /// \}

  /// \name Copy delayed fluxes
  /// \{
  /// Set non-local delayed incoming old psi to new psi.
  void SetDelayedOutgoingPsiOldToNew() override;
  /// Set non-local delayed incoming new psi to old psi.
  void SetDelayedOutgoingPsiNewToOld() override;
  /// Set delayed local old psi to new psi.
  void SetDelayedLocalPsiOldToNew() override;
  /// Set delayed local new psi to old psi.
  void SetDelayedLocalPsiNewToOld() override;
  /// Add an isotropic nodal correction to the new delayed local and non-local incoming psi.
  void CorrectNewDelayedAngularFlux(const DelayedFluxCorrection& correction) override;
  /// Add a nodal value to the new delayed local and non-local incoming CSDA energy slopes.
  void AddToNewDelayedAngularSlope(const DelayedFluxCorrection& correction) override;
  /// Tally the inward partial current of the delayed local and non-local incoming psi.
  void TallyDelayedIncomingCurrent(const AngularQuadrature& quadrature,
                                   const std::vector<std::uint32_t>& angle_indices,
                                   bool subtract_old,
                                   const DelayedCurrentTally& tally) const override;
  /// \}

  /// \name Sweep preparation and clean up
  /// \{
  /// Copy delayed local and delayed non-local incoming psi to device.
  void CopyDelayedPsiToDevice();
  /// Copy non-local incoming psi to device.
  void CopyNonLocalIncomingPsiToDevice();
  /// Get device pointers for each bank in FLUDS.
  AAHD_FLUDSPointerSet GetDevicePointerSet();
  /// Copy non-local outgoing and delayed local psi from device to host.
  void CopyPsiFromDevice();
  /// \}

  /// Get reference to the common data
  const AAHD_FLUDSCommonData& GetCommonData() { return common_data_; }
  /// Get reference to stream.
  crb::Stream& GetStream() { return stream_; }

protected:
  /**
   * Calls `fn(cell_local_id, face, face_node, loc, offset)` for every incoming face node of a
   * local cell that reads delayed angular fluxes. `loc` is the index of the delayed predecessor
   * location that sends them, or -1 for a cyclic dependency within this location. The value of
   * direction n and group g is at `offset + n * num_groups + g` of that delayed storage, and its
   * energy slope, if stored, num_groups * num_angles entries later.
   */
  template <typename Fn>
  void ForEachDelayedIncomingNode(const Fn& fn) const;

  /// Add the nodal values to the new delayed values `slot_offset` entries into each node's slot.
  void AddToNewDelayedValues(const DelayedFluxCorrection& correction, std::size_t slot_offset);

  /// Reference to the common data.
  const AAHD_FLUDSCommonData& common_data_;

  /// Values per face node in every bank: the angular fluxes, then the energy slopes if stored.
  const std::size_t node_stride_;

  /// Device storage of local angular fluxes.
  crb::DeviceMemory<double> local_psi_;

  /// Delayed local bank for old and new angular fluxes.
  AAHD_DelayedLocalBank delayed_local_psi_bank_;

  /// Non-local bank for incoming angular fluxes.
  AAHD_NonLocalBank nonlocal_incoming_psi_bank_;
  /// Non-local bank for delayed incoming angular fluxes.
  AAHD_NonLocalDelayedBank nonlocal_delayed_incoming_psi_bank_;
  /// Non-local bank for outgoing angular fluxes.
  AAHD_NonLocalBank nonlocal_outgoing_psi_bank_;

  /// Stream for asynchronous operations.
  crb::Stream stream_ = crb::Stream::get_null_stream();
};

} // namespace opensn
