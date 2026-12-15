// SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#pragma once
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/source_functions/fixed_source_transfer.h"
#include "caribou/main.hpp"
#include <cstdint>
#include <map>
#include <memory>
#include <optional>
#include <vector>

namespace crb = caribou;

namespace opensn
{

class BoundaryBank;
class LBSGroupset;
class SweepBoundary;

/**
 * Object managing boundary flux data on GPU.
 * The carrier allocates device storage that matches the host bank for each groupset.
 */
class BoundaryCarrier
{
public:
  /// Constructor from the list of groupsets.
  BoundaryCarrier(BoundaryBank& bank, const std::vector<LBSGroupset>& groupsets);

  /**
   * Upload the bank.
   * If the host copy of a CBC reflecting range is stale, upload only sources and lagged OLD.
   *
   * \param groupset_id Groupset index.
   */
  void UploadToDevice(int groupset_id);
  /**
   * Copy boundary flux from device to host.
   * With CBC transfer ranges, copy only stale unlagged reflecting flux.
   * The host owns source and lagged fields. Without CBC transfer ranges, copy the full bank.
   *
   * \param groupset_id Groupset index.
   */
  void DownloadToHost(int groupset_id);
  /**
   * Record the CBC transfer ranges for all groupsets on this rank.
   * Call once after the host bank is complete and before any sweep.
   * The recorded offsets remain valid for the lifetime of this carrier.
   *
   * \param boundaries Boundary objects on this rank.
   * \param groupsets Problem groupsets.
   * \param track_sources True if the host can evaluate source rows again.
   * \throw std::logic_error If a non-reflecting boundary has storage outside the source prefix.
   */
  void SetUpCBCDTransfers(const std::map<std::uint64_t, std::shared_ptr<SweepBoundary>>& boundaries,
                          const std::vector<LBSGroupset>& groupsets,
                          bool track_sources);

  /**
   * Check whether this rank has lagged CBC reflecting flux.
   *
   * \param groupset_id Groupset index.
   * \return True if the groupset has a lagged reflecting range.
   */
  bool HasCBCDDelayedFlux(int groupset_id) const;

  /**
   * Check whether this rank has CBC reflecting flux.
   *
   * \param groupset_id Groupset index.
   * \return True if the groupset has a lagged or unlagged reflecting range.
   */
  bool HasCBCDReflectingFlux(int groupset_id) const;

  /**
   * Copy lagged reflecting OLD to the device before the sweep.
   *
   * \param groupset_id Groupset index.
   */
  void UploadCBCDDelayedFlux(int groupset_id);

  /**
   * Mark unlagged reflecting flux as stale on the host and download lagged NEW after a sweep.
   *
   * \param groupset_id Groupset index.
   */
  void CompleteCBCDBoundarySweep(int groupset_id);

  /**
   * Copy the groupset's source prefix to the device after the host evaluates the boundary sources.
   * Call after SetUpCBCDTransfers with no sweep in progress.
   *
   * \param groupset_id Groupset index.
   */
  void UploadCBCDBoundarySources(int groupset_id);

  /**
   * Copy one unlagged reflecting boundary to the host if its values are stale.
   * Call after SetUpCBCDTransfers. The function does nothing if this rank has no such range.
   *
   * \param groupset_id Groupset index.
   * \param boundary_id Boundary ID.
   */
  void DownloadCBCDReflectingFlux(int groupset_id, std::uint64_t boundary_id);

  /// Get device pointer of a given groupset.
  double* GetDevicePtr(int groupset_id) { return device_boundary_flux_[groupset_id].get(); }

protected:
  /// Boundary flux storage indexed by groupset ID.
  std::vector<crb::DeviceMemory<double>> device_boundary_flux_;
  /// Reference to boundary bank.
  BoundaryBank& bank_;

private:
  /// A contiguous range of boundary angular flux.
  struct FluxRange
  {
    /// Offset of the first value in the groupset's boundary bank.
    std::size_t offset;
    /// Number of values.
    std::size_t size;
  };

  /// Flux of one unlagged reflecting boundary.
  struct UnlaggedRange
  {
    /// Boundary ID.
    std::uint64_t boundary_id = 0;
    /// Position of the flux in the boundary bank.
    FluxRange flux{};
    /// True from the end of a sweep until the host copy is updated.
    bool stale = false;
  };

  /// Transfers of adjacent lagged reflecting boundaries before and after a sweep.
  struct LaggedTransfer
  {
    /// Range copied to the device before a sweep. It contains OLD of each boundary.
    FluxRange upload;
    /// Range copied to the host after a sweep. It contains NEW of each boundary.
    FluxRange download;
  };

  /// Boundary flux transfers associated with one groupset.
  struct CBCDTransfers
  {
    /// Number of values before the first reflecting range. They hold the boundary sources.
    std::size_t source_size = 0;
    /// Record of source uploads, or empty if the host cannot evaluate source rows again.
    std::optional<FixedSourceTransfer> source_transfer;
    /// OLD range of each lagged reflecting boundary.
    std::vector<FluxRange> delayed_old;
    /// Transfers of lagged reflecting flux, merged for adjacent boundaries.
    std::vector<LaggedTransfer> lagged_transfers;
    /// Reflecting boundaries without lagged flux.
    std::vector<UnlaggedRange> unlagged;
  };

  /**
   * Copy the range to the host if its host copy is stale.
   *
   * \param groupset_id Groupset index.
   * \param range Range to copy. Its host copy is current on return.
   */
  void DownloadCBCDReflectingRange(int groupset_id, UnlaggedRange& range);

  /// Boundary transfer data indexed by groupset.
  std::vector<CBCDTransfers> cbcd_transfers_;
};

} // namespace opensn
