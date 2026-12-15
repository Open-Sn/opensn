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
   * If any CBC reflecting range is stale, upload only sources and lagged OLD.
   */
  void UploadToDevice(int groupset_id);
  /**
   * Copy boundary flux from device to host.
   * With CBC transfer ranges, copy only stale unlagged reflecting flux.
   * The host owns source and lagged fields. Without CBC transfer ranges, copy the full bank.
   */
  void DownloadToHost(int groupset_id);
  /**
   * Record the CBC transfer ranges for all groupsets on this rank.
   * Call once after the host bank is complete and before any sweep.
   * The recorded offsets remain valid for the lifetime of this carrier.
   * \param boundaries Boundary objects on this rank.
   * \param groupsets Problem groupsets.
   * \param track_sources True if the host can evaluate source rows again.
   */
  void SetUpCBCDTransfers(const std::map<std::uint64_t, std::shared_ptr<SweepBoundary>>& boundaries,
                          const std::vector<LBSGroupset>& groupsets,
                          bool track_sources);

  /// Return true if this rank and groupset have a lagged CBC reflecting range.
  bool HasCBCDDelayedFlux(int groupset_id) const;

  /// Return true if this rank and groupset have any CBC reflecting range.
  bool HasCBCDReflectingFlux(int groupset_id) const;

  /// Copy lagged reflecting OLD to the device before the sweep.
  void UploadCBCDDelayedFlux(int groupset_id);

  /// Mark unlagged reflecting flux as stale on the host and download lagged NEW after a sweep.
  void CompleteCBCDBoundarySweep(int groupset_id);

  /**
   * Copy the groupset's source prefix to the device after the host evaluates the boundary sources.
   * Call after SetUpCBCDTransfers with no sweep in progress.
   */
  void UploadCBCDBoundarySources(int groupset_id);

  /**
   * Copy one unlagged reflecting boundary to the host if its values are stale.
   * Call after SetUpCBCDTransfers. The function does nothing if this rank has no such range.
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
    std::size_t offset;
    std::size_t size;
  };

  /// A boundary flux transfer for the current sweep.
  struct UnlaggedRange
  {
    std::uint64_t boundary_id = 0;
    FluxRange flux{};
    std::uint64_t host_generation = 0;
  };

  /// A boundary flux transfer between sweeps.
  struct LaggedTransfer
  {
    FluxRange upload;
    FluxRange download;
  };

  /// Boundary flux transfers associated with one groupset.
  struct CBCDTransfers
  {
    std::size_t source_size = 0;
    std::optional<FixedSourceTransfer> source_transfer;
    std::vector<FluxRange> delayed_old;
    std::vector<LaggedTransfer> lagged_transfers;
    std::vector<UnlaggedRange> unlagged;
    std::uint64_t sweep_generation = 0;
    std::size_t stale_unlagged_count = 0;
  };

  void DownloadCBCDReflectingRange(int groupset_id, CBCDTransfers& transfers, UnlaggedRange& range);

  /// Boundary transfer data indexed by groupset.
  std::vector<CBCDTransfers> cbcd_transfers_;
};

} // namespace opensn
