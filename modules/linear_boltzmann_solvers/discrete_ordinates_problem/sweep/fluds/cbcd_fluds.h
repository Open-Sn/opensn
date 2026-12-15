// SPDX-FileCopyrightText: 2025 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#pragma once

#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep/angle_aggregation/flux_version.h"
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

/**
 * Nonlocal angular-flux storage shared by a groupset's device CBC FLUDS.
 * Each range holds a fixed number of doubles per sweep. Kernels use the device bank.
 */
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

  detail::CBCD_MPIBuffer& MPIBuffer() { return mpi_buffer_; }

  double* GetMPITail(std::size_t offset) const { return mpi_buffer_.TailData(GetData(), offset); }

  std::size_t GetNumRanges() const { return range_begin_.size() - 1; }

  /**
   * Reserve a unique contiguous span in the range and return its offset in doubles from GetData().
   * Any worker may reserve space. Reservation does not publish payload writes.
   */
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
  /// Device face flux storage.
  crb::DeviceMemory<double> device_storage_;
  [[no_unique_address]] detail::CBCD_MPIBuffer mpi_buffer_;
  /// Offsets of the ranges in the bank, with the total at the end.
  std::vector<std::size_t> range_begin_;
  /// Per-range reservation counters for outgoing face data.
  std::unique_ptr<std::atomic<std::size_t>[]> reserved_;
};

/**
 * Remote ranges for the lagged exchange.
 * The outgoing tail holds sends. The incoming tail holds OLD and NEW.
 */
struct CBCD_LaggedRemoteBank
{
  /// A range of face flux values in the nonlocal bank.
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

  /**
   * Get the device base address of one lagged receive version.
   * \param version Version of the incoming lagged flux.
   * \return Device address, or null when there are no incoming values.
   */
  double* GetReceiveValues(FluxVersion version) const
  {
    return incoming_size == 0 ? nullptr
                              : incoming->GetData() + incoming_begin +
                                  (version == FluxVersion::OLD ? 0 : incoming_size);
  }
};

/**
 * Device CBC angular-flux storage for one angle set.
 * Local slots use contiguous angle/group values. The common data must outlive this object and all
 * GPU work using it.
 */
class CBCD_FLUDS : public FLUDS
{
public:
  /// \name Construction and common data
  /// \{
  /// Construct storage using immutable common data.
  CBCD_FLUDS(std::size_t num_groups,
             std::size_t num_angles,
             const CBCD_FLUDSCommonData& common_data);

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
  /**
   * Build the boundary maps after boundary setup, with no sweep in progress.
   * Angle sets with equal static incoming maps share one device allocation.
   * \param angle_sets Angle sets of one groupset.
   */
  static void BuildGroupsetBoundaryMaps(const std::vector<CBCD_AngleSet*>& angle_sets);
  /// \}

  /// \name Sweep views
  /// \{
  /// Get the face-node angular-flux stride.
  std::size_t GetStrideSize() const { return num_groups_and_angles_; }

  /**
   * Get host offsets in the incoming bank in CBCD_FLUDSCommonData face order.
   * The communicator writes each offset before publishing the corresponding downwind cell. The
   * sweep worker copies offsets for ready cells into launch metadata.
   */
  std::uint64_t* GetIncomingPayloadOffsets() { return incoming_payload_offsets_.data(); }

  /**
   * Get a non-owning device view. The fused kernel supplies per-cell nonlocal offsets.
   *
   * Retain the FLUDS and its bank allocations through kernel completion.
   */
  CBCD_FLUDSPointerSet GetDevicePointerSet() const;

  /// Borrow this angle set's 64-bit address entries at the end of the local flux allocation.
  double* GetDeviceChainAddresses() const;

  /**
   * Get the device base address of the local lagged flux.
   * \param old Whether to address the old version.
   * \return Device address of the selected version.
   */
  double* GetLaggedLocalFlux(bool old) const;

  std::size_t GetLaggedLocalValueCount() const
  {
    return common_data_.GetLaggedLayout().local_nodes * GetStrideSize();
  }

  /**
   * Get the device address of lagged flux received from a peer.
   * \param version Version of the incoming lagged flux.
   * \param peer Index in the angle set's receive layout.
   * \return Address of the first value for the selected peer and version.
   */
  double* GetLaggedRemoteReceiveValues(FluxVersion version, std::size_t peer) const;

  /**
   * Get the layout identifier for delayed flux stored by this FLUDS.
   * \return Identifier used when validating a delayed flux layout.
   */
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
  /**
   * Assign remote lagged flux bank ranges to angle sets.
   * \param fluds Face flux storage in angle set order.
   * \param direction Send or receive direction.
   * \param begin Starting value offset in the bank.
   * \param bank Bank whose peer ranges are populated.
   * \return Number of values in the resulting layout.
   */
  static std::size_t BuildLaggedRemoteLayout(const std::vector<CBCD_FLUDS*>& fluds,
                                             FaceDirection direction,
                                             std::size_t begin,
                                             CBCD_LaggedRemoteBank& bank);

  const CBCD_FLUDSCommonData& common_data_;
  crb::DeviceMemory<double> local_psi_;
  /// Bank of ordinary incoming nonlocal angular flux.
  std::shared_ptr<CBCD_NonLocalBank> nonlocal_incoming_psi_bank_;
  /// Bank of ordinary outgoing nonlocal angular flux.
  std::shared_ptr<CBCD_NonLocalBank> nonlocal_outgoing_psi_bank_;
  /// Outgoing bank range indices for this angle set.
  std::vector<std::size_t> outgoing_bank_ranges_;
  /// Offsets to the incoming face flux payloads.
  std::vector<std::uint64_t> incoming_payload_offsets_;
  /// Mapping from incoming boundary faces to flux storage.
  std::shared_ptr<CBCD_BoundaryFaceAddress> incoming_boundary_map_;
  /// Device mapping from outgoing boundary faces to flux storage.
  crb::DeviceMemory<std::uint64_t> outgoing_boundary_map_;
  /// Bank of incoming and outgoing lagged remote angular flux.
  std::shared_ptr<CBCD_LaggedRemoteBank> lagged_remote_bank_;
  /// Start offsets of the lagged receives by peer.
  std::vector<std::size_t> lagged_receive_peer_offsets_;
  /// Device-bank offsets for incoming lagged faces.
  std::vector<std::uint64_t> lagged_incoming_offsets_;
  /// Device-bank offsets for outgoing lagged faces.
  std::vector<std::uint64_t> lagged_outgoing_offsets_;
};

} // namespace opensn
