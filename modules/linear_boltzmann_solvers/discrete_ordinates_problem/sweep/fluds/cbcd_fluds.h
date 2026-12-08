// SPDX-FileCopyrightText: 2025 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#pragma once

#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep/fluds/cbcd_structs.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep/fluds/cbcd_fluds_common_data.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep/fluds/fluds.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep/fluds/cbcd_mpi_buffer.h"
#include "caribou/main.hpp"
#include <atomic>
#include <cstddef>
#include <cstdint>
#include <memory>
#include <stdexcept>
#include <vector>

namespace crb = caribou;

namespace opensn
{

class AngleSet;
class CBCD_AngleSet;
class DiscreteOrdinatesProblem;
class LBSGroupset;
class SpatialDiscretization;

/// Nonlocal angular-flux storage shared by a groupset's device CBC FLUDS.
/// Each range holds a fixed number of doubles per sweep. Kernels use the device bank.
class CBCD_NonLocalBank
{
public:
  /// Allocate fixed ranges with capacities in doubles.
  explicit CBCD_NonLocalBank(const std::vector<std::size_t>& range_sizes,
                             std::size_t tail_size = 0);

  CBCD_NonLocalBank(const CBCD_NonLocalBank&) = delete;
  CBCD_NonLocalBank& operator=(const CBCD_NonLocalBank&) = delete;

  /// An empty bank returns nullptr.
  double* GetData() const { return device_storage_.get(); }

  /// Only pass this address to MPI. Offsets are relative to the device bank.
  double* GetMPIData() const { return mpi_buffer_.GetData(GetData()); }

  /// Call after the producer completes and before posting any send in the range.
  void PrepareMPISend(std::size_t offset, std::size_t count)
  {
    mpi_buffer_.PrepareSend(GetData(), offset, count);
  }

  /// Call after MPI receives this range and before publishing the data to a worker.
  void FinishMPIReceive(detail::CBCD_MPIBuffer::ReceiveOffset offset, std::size_t count)
  {
    mpi_buffer_.FinishReceive(GetData(), offset, count);
  }

  std::size_t GetNumRanges() const { return range_begin_.size() - 1; }

  /// Reserve a unique contiguous span in the range and return its offset in doubles from GetData().
  /// Any worker may reserve space. Reservation does not publish payload writes.
  std::size_t Reserve(std::size_t range, std::size_t num_values)
  {
    if (range >= GetNumRanges())
      throw std::out_of_range("CBCD nonlocal bank: the range index is invalid.");
    const auto begin = range_begin_[range];
    const auto capacity = range_begin_[range + 1] - begin;
    auto& reserved = reserved_[range];
    auto used = reserved.load(std::memory_order_relaxed);
    while (true)
    {
      if (num_values > capacity - used)
        throw std::length_error(
          "CBCD nonlocal bank: a sweep reserves more values than a range holds");
      if (reserved.compare_exchange_weak(used, used + num_values, std::memory_order_relaxed))
        return begin + used;
    }
  }

  /// Release reservations between sweeps with all workers, GPU streams and MPI requests idle.
  void Reset();

private:
  crb::DeviceMemory<double> device_storage_;
  [[no_unique_address]] detail::CBCD_MPIBuffer mpi_buffer_;
  /// Offsets of the ranges in the bank, with the total at the end.
  std::vector<std::size_t> range_begin_;
  std::unique_ptr<std::atomic<std::size_t>[]> reserved_;
};

/// Remote ranges for the lagged exchange.
/// The outgoing tail holds sends. The incoming tail holds OLD and NEW.
struct CBCD_LaggedRemoteBank
{
  struct Range
  {
    int peer;
    std::size_t begin;
    std::size_t size;
  };

  std::vector<Range> receives;
  std::vector<Range> sends;
  std::shared_ptr<CBCD_NonLocalBank> incoming;
  std::shared_ptr<CBCD_NonLocalBank> outgoing;
  std::size_t incoming_begin = 0;
  std::size_t incoming_size = 0;

  double* GetReceiveValues(bool old) const
  {
    return incoming_size == 0 ? nullptr
                              : incoming->GetData() + incoming_begin + (old ? 0 : incoming_size);
  }
};

/// Device CBC angular-flux storage for one angle set. Local slots use contiguous angle/group
/// values. The common data must outlive this object and all GPU work using it.
class CBCD_FLUDS : public FLUDS
{
public:
  /// \name Construction and common data
  /// \{
  /// Construct storage using immutable common data. Saved flux allocated by SetSaveAngularFlux uses
  /// the device mesh node, angle and group order, with group contiguous.
  CBCD_FLUDS(std::size_t num_groups,
             std::size_t num_angles,
             const CBCD_FLUDSCommonData& common_data,
             const SpatialDiscretization& sdm);

  /// Get reference to the common data.
  const CBCD_FLUDSCommonData& GetCommonData() const { return common_data_; }
  /// \}

  /// \name Shared nonlocal banks
  /// \{
  /// Share banks across every angle set's FLUDS. The outgoing bank has one range per destination
  /// in partition order and the incoming bank has one range. Rebuild banks when the FLUDS are
  /// rebuilt.
  static void BuildNonLocalBanks(const std::vector<CBCD_FLUDS*>& fluds);

  const std::shared_ptr<CBCD_NonLocalBank>& GetNonLocalIncomingPsiBank() const
  {
    return nonlocal_incoming_psi_bank_;
  }

  const std::shared_ptr<CBCD_NonLocalBank>& GetNonLocalOutgoingPsiBank() const
  {
    return nonlocal_outgoing_psi_bank_;
  }

  /// Map a CBCD_FLUDSCommonData destination index to a shared outgoing-bank range.
  std::size_t GetOutgoingBankRange(std::size_t destination_index) const
  {
    return outgoing_bank_ranges_[destination_index];
  }
  /// \}

  /// \name Per-angle-set storage setup
  /// \{
  /// Allocate or release saved flux at chunk construction. The chunk retains the pointer until
  /// rebuilt.
  void SetSaveAngularFlux(bool save);

  /// Build device offsets and flags for the angle set's boundary nodes. Repeat after a boundary
  /// rebuild.
  void BuildBoundaryMaps(AngleSet& angle_set);

  /// Build the maps of one groupset after boundary setup. Vacuum and isotropic nodes can
  /// share one read-only input map across angle sets with the same ordered boundary faces.
  static void BuildGroupsetBoundaryMaps(const std::vector<CBCD_AngleSet*>& angle_sets);
  /// \}

  /// \name Sweep views and saved angular flux
  /// \{
  /// Get the face-node angular-flux stride.
  std::size_t GetStrideSize() const { return num_groups_and_angles_; }

  /// Get host offsets in the incoming bank in CBCD_FLUDSCommonData face order.
  /// The communicator writes each offset before publishing the corresponding downwind cell.
  /// The sweep worker copies offsets for ready cells into launch metadata.
  std::uint64_t* GetIncomingPayloadOffsets() { return incoming_payload_offsets_.data(); }

  /// Get the saved-angular-flux device pointer (nullptr if the angular flux is not saved).
  double* GetSavedAngularFluxDevicePointer() { return device_saved_psi_.get(); }

  /**
   * Copy saved flux synchronously to the groupset's host layout.
   *
   * Call after the worker completes its sweep submission, if the problem saves angular flux.
   *
   * \param problem Problem that owns the destination flux.
   * \param groupset Groupset of the angle set.
   * \param angle_set Angle set that owns this FLUDS.
   * \param stream Idle stream of the sweep worker.
   */
  void CopySaveAngularFluxToDestinationPsi(DiscreteOrdinatesProblem& problem,
                                           const LBSGroupset& groupset,
                                           AngleSet& angle_set,
                                           crb::Stream& stream);

  /**
   * Get a non-owning device view. The fused kernel supplies per-cell nonlocal offsets.
   *
   * Retain the FLUDS and its bank allocations through kernel completion.
   */
  CBCD_FLUDSPointerSet GetDevicePointerSet() const;

  /// Borrow this angle set's 64-bit address entries at the end of the local flux allocation.
  double* GetDeviceChainAddresses() const;

  double* GetLaggedLocalFlux(bool old) const;

  std::size_t GetLaggedLocalValueCount() const
  {
    return common_data_.GetLaggedLayout().local_nodes * GetStrideSize();
  }

  double* GetLaggedRemoteReceiveValues(bool old, std::size_t peer) const;

  std::uint64_t GetDelayedPsiLayoutIdentifier() const override;

  const std::vector<std::uint64_t>& GetLaggedIncomingOffsets() const
  {
    return lagged_incoming_offsets_;
  }

  const std::vector<std::uint64_t>& GetLaggedOutgoingOffsets() const
  {
    return lagged_outgoing_offsets_;
  }

  const std::shared_ptr<CBCD_LaggedRemoteBank>& GetLaggedRemoteBank() const
  {
    return lagged_remote_bank_;
  }
  /// \}

private:
  static std::size_t BuildLaggedRemoteLayout(const std::vector<CBCD_FLUDS*>& fluds,
                                             bool outgoing,
                                             std::size_t begin,
                                             CBCD_LaggedRemoteBank& bank);

  const CBCD_FLUDSCommonData& common_data_;
  std::size_t num_saved_psi_values_;
  bool save_angular_flux_ = false;
  crb::DeviceMemory<double> local_psi_;
  std::shared_ptr<CBCD_NonLocalBank> nonlocal_incoming_psi_bank_;
  std::shared_ptr<CBCD_NonLocalBank> nonlocal_outgoing_psi_bank_;
  std::vector<std::size_t> outgoing_bank_ranges_;
  std::vector<std::uint64_t> incoming_payload_offsets_;
  crb::DeviceMemory<double> device_saved_psi_;
  crb::HostVector<double> host_saved_psi_;
  std::shared_ptr<CBCD_BoundaryFaceAddress> incoming_boundary_map_;
  crb::DeviceMemory<std::uint64_t> outgoing_boundary_map_;
  std::shared_ptr<CBCD_LaggedRemoteBank> lagged_remote_bank_;
  std::vector<std::size_t> lagged_receive_peer_offsets_;
  std::vector<std::uint64_t> lagged_incoming_offsets_;
  std::vector<std::uint64_t> lagged_outgoing_offsets_;
};

} // namespace opensn
