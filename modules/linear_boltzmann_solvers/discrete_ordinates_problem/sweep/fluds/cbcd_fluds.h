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
  /**
   * Bank with fixed ranges and an optional tail for lagged flux.
   *
   * \param range_sizes Capacity of each range in doubles.
   * \param tail_size Number of doubles after the ranges.
   * \throw std::length_error If the bank exceeds the allocation limit.
   */
  explicit CBCD_NonLocalBank(const std::vector<std::size_t>& range_sizes,
                             std::size_t tail_size = 0);

  CBCD_NonLocalBank(const CBCD_NonLocalBank&) = delete;
  CBCD_NonLocalBank& operator=(const CBCD_NonLocalBank&) = delete;

  /// Get the device address of the bank, or null for an empty bank.
  double* GetData() const { return device_storage_.get(); }

  /// Get the MPI access to the bank.
  detail::CBCD_MPIBuffer& MPIBuffer() { return mpi_buffer_; }

  /**
   * Get the address for MPI access to the lagged tail.
   *
   * \param offset Offset from GetData() in doubles. It must lie in the tail.
   * \return Device address with GPU-aware MPI, and host address otherwise.
   */
  double* GetMPITail(std::size_t offset) const { return mpi_buffer_.TailData(GetData(), offset); }

  /// Get the number of ranges before the tail.
  std::size_t GetNumRanges() const { return range_begin_.size() - 1; }

  /**
   * Reserve a unique contiguous span in the range.
   * Any worker may reserve space. Reservation does not publish payload writes.
   *
   * \param range Range index.
   * \param num_values Number of doubles to reserve.
   * \return Offset of the span from GetData() in doubles.
   * \throw std::out_of_range If the range index is invalid.
   * \throw std::length_error If the range has too little space left.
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
  /// MPI access to the device storage, with host buffers unless MPI is GPU-aware.
  [[no_unique_address]] detail::CBCD_MPIBuffer mpi_buffer_;
  /// Offsets of the ranges in the bank, with the total at the end.
  std::vector<std::size_t> range_begin_;
  /// Number of doubles reserved in each range during the current sweep.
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
    /// Partition ID of the peer.
    int peer;
    /// Start in doubles, from the start of a version for a receive and of the bank for a send.
    std::size_t begin;
    /// Number of doubles.
    std::size_t size;
  };

  /// Ranges received from each peer, relative to the start of one version.
  std::vector<Range> receives;
  /// Ranges sent to each peer, relative to the start of the outgoing bank.
  std::vector<Range> sends;
  /// Incoming nonlocal bank whose tail holds OLD and then NEW.
  std::shared_ptr<CBCD_NonLocalBank> incoming;
  /// Outgoing nonlocal bank whose tail holds the sends.
  std::shared_ptr<CBCD_NonLocalBank> outgoing;
  /// Offset of OLD in the incoming bank in doubles.
  std::size_t incoming_begin = 0;
  /// Number of doubles in one receive version.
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
  /**
   * Angular-flux storage with the layout of the common data. The lagged local flux starts at zero.
   *
   * \param num_groups Number of groups in the groupset.
   * \param num_angles Number of angles in the angle set.
   * \param common_data Immutable metadata borrowed for the lifetime of this object.
   * \throw std::length_error If the local bank exceeds the allocation limit.
   */
  CBCD_FLUDS(std::size_t num_groups,
             std::size_t num_angles,
             const CBCD_FLUDSCommonData& common_data);

  /// Get reference to the common data.
  const CBCD_FLUDSCommonData& GetCommonData() const { return common_data_; }
  /// \}

  /// \name Shared nonlocal banks
  /// \{
  /**
   * Share banks across every angle set's FLUDS.
   * The outgoing bank has one range per destination in partition order and the incoming bank has
   * one range. Rebuild banks when the FLUDS are rebuilt.
   *
   * \param fluds FLUDS of the groupset in angle set order.
   * \throw std::length_error If a bank exceeds the allocation limit.
   */
  static void BuildNonLocalBanks(const std::vector<CBCD_FLUDS*>& fluds);

  const std::shared_ptr<CBCD_NonLocalBank>& GetNonLocalIncomingPsiBank() const
  {
    return nonlocal_incoming_psi_bank_;
  }

  const std::shared_ptr<CBCD_NonLocalBank>& GetNonLocalOutgoingPsiBank() const
  {
    return nonlocal_outgoing_psi_bank_;
  }

  /**
   * Map a CBCD_FLUDSCommonData destination index to a shared outgoing-bank range.
   *
   * \param destination_index Index in the destination partitions of the common data.
   * \return Range index in the outgoing bank.
   */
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
   *
   * \return Host array with one offset in doubles for each ordinary incoming nonlocal face.
   */
  std::uint64_t* GetIncomingPayloadOffsets() { return incoming_payload_offsets_.data(); }

  /**
   * Get a non-owning device view. The fused kernel supplies per-cell nonlocal offsets.
   *
   * Retain the FLUDS and its bank allocations through kernel completion.
   *
   * \return Device addresses of the banks, boundary maps, and mesh table.
   */
  CBCD_FLUDSPointerSet GetDevicePointerSet() const;

  /**
   * Borrow this angle set's 64-bit address entries at the end of the local flux allocation.
   *
   * \return Device address, or null if the ordering has no received chain.
   */
  double* GetDeviceChainAddresses() const;

  /**
   * Get the device base address of the local lagged flux.
   * \param old Whether to address the old version.
   * \return Device address of the selected version.
   */
  double* GetLaggedLocalFlux(bool old) const;

  /**
   * Count the local lagged values of this angle set.
   * \return Number of doubles in one version.
   */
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
   * \return Identifier used when validating a delayed flux layout, or zero without lagged faces.
   */
  std::uint64_t GetDelayedPsiLayoutIdentifier() const override;

  /// Get the offsets of the incoming lagged faces, in doubles from the start of a version.
  const std::vector<std::uint64_t>& GetLaggedIncomingOffsets() const
  {
    return lagged_incoming_offsets_;
  }

  /// Get the offsets of the outgoing lagged faces, in doubles from the start of the outgoing bank.
  const std::vector<std::uint64_t>& GetLaggedOutgoingOffsets() const
  {
    return lagged_outgoing_offsets_;
  }

  /// Get the remote lagged ranges of the groupset, or null without remote lagged faces.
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
   * \throw std::length_error If the bank exceeds the allocation limit.
   */
  static std::size_t BuildLaggedRemoteLayout(const std::vector<CBCD_FLUDS*>& fluds,
                                             FaceDirection direction,
                                             std::size_t begin,
                                             CBCD_LaggedRemoteBank& bank);

  /// Borrowed metadata of the sweep ordering.
  const CBCD_FLUDSCommonData& common_data_;
  /// Device storage for local psi.
  crb::DeviceMemory<double> local_psi_;
  /// Bank of ordinary incoming nonlocal angular flux.
  std::shared_ptr<CBCD_NonLocalBank> nonlocal_incoming_psi_bank_;
  /// Bank of ordinary outgoing nonlocal angular flux.
  std::shared_ptr<CBCD_NonLocalBank> nonlocal_outgoing_psi_bank_;
  /// Outgoing bank range indices for this angle set.
  std::vector<std::size_t> outgoing_bank_ranges_;
  /// Offset of each ordinary incoming face in the incoming bank in doubles.
  std::vector<std::uint64_t> incoming_payload_offsets_;
  /// Device mapping from incoming boundary faces to flux storage, shared by equal maps.
  std::shared_ptr<CBCD_BoundaryFaceAddress> incoming_boundary_map_;
  /// Device mapping from outgoing boundary faces to flux storage.
  crb::DeviceMemory<std::uint64_t> outgoing_boundary_map_;
  /// Bank of incoming and outgoing lagged remote angular flux.
  std::shared_ptr<CBCD_LaggedRemoteBank> lagged_remote_bank_;
  /// Start of each source's lagged values in one receive version in doubles.
  std::vector<std::size_t> lagged_receive_peer_offsets_;
  /// Offset of each incoming lagged face from the start of a receive version in doubles.
  std::vector<std::uint64_t> lagged_incoming_offsets_;
  /// Offset of each outgoing lagged face from the start of the outgoing bank in doubles.
  std::vector<std::uint64_t> lagged_outgoing_offsets_;
};

} // namespace opensn
