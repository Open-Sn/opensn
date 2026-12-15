// SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#pragma once

#include "modules/linear_boltzmann_solvers/lbs_problem/lbs_problem.h"
#include <cstddef>
#include <memory>
#include <span>
#include <type_traits>
#include <vector>

namespace opensn::detail
{

/// MPI access to CBCD packets in device memory.
struct CBCD_DirectMPI
{
  /// Placeholder slot for direct device MPI.
  struct Slot
  {
  };

  void Allocate(std::size_t /*ordinary*/, std::size_t /*tail*/) const {}
  double* TailData(double* device, std::size_t offset) const { return device + offset; }
  void PrepareSend(double* /*device*/, std::size_t /*offset*/, std::size_t /*count*/) const {}
  void FinishReceive(double* /*device*/, std::size_t /*offset*/, std::size_t /*count*/) const {}

  double* Acquire(double* device, std::size_t /*count*/, Slot& /*slot*/) const { return device; }
  void Release(Slot /*slot*/) const {}
  void CopyToHost(Slot /*slot*/) const {}
  void CopyToDevice(Slot /*slot*/) const {}

  template <class Message>
  /// View of a batch of packet slots.
  struct Batch
  {
    constexpr bool Pending() const { return false; }
    void Add(Message& message, std::span<double> data, auto&& ready) const { ready(message, data); }
    void Submit(CBCD_DirectMPI& /*buffer*/) const {}
    bool Poll(CBCD_DirectMPI& /*buffer*/, auto&& /*ready*/) const { return false; }
  };
};

/**
 * Only the progress thread uses the pool.
 * The lagged exchange uses a separate tail. Slot sizes are powers of two. The pool keeps all slots
 * until the bank's lifetime ends.
 */
class CBCD_StagedMPI
{
public:
  /// Host staging span and device address for one packet.
  struct Slot
  {
    std::span<double> host;
    double* device;
  };

  CBCD_StagedMPI();
  ~CBCD_StagedMPI();

  /**
   * Allocate pinned host storage for ordinary and lagged MPI packets.
   * \param ordinary Number of doubles reserved for ordinary packets.
   * \param tail Number of doubles reserved for lagged packets.
   */
  void Allocate(std::size_t ordinary, std::size_t tail);
  /**
   * Get the host address of the lagged MPI staging range.
   * \param offset Offset from the start of the device bank in doubles.
   * \return Host address for MPI access.
   */
  double* TailData(double* /*device*/, std::size_t offset) const;
  /**
   * Copy a lagged send range to host storage and wait for the copy.
   * \param device Start of the device bank.
   * \param offset Offset into the device bank in doubles.
   * \param count Number of doubles to copy.
   */
  void PrepareSend(double* device, std::size_t offset, std::size_t count);
  /**
   * Copy a lagged receive range to device storage and wait for the copy.
   * \param device Start of the device bank.
   * \param offset Offset into the device bank in doubles.
   * \param count Number of doubles to copy.
   */
  void FinishReceive(double* device, std::size_t offset, std::size_t count);

  /**
   * Reserve host staging storage for an ordinary MPI packet.
   * \param device Device address of the packet.
   * \param count Number of doubles in the packet. Must be positive.
   * \param slot Slot to receive the host span and device address.
   * \return Host address for MPI access.
   */
  double* Acquire(double* device, std::size_t count, Slot& slot);
  /**
   * Return the slot after MPI and the device copy finish using it.
   * \param slot Slot to release.
   */
  void Release(Slot slot);
  /**
   * Enqueue the copy of an ordinary send packet to host storage.
   * \param slot Slot with the packet addresses and size.
   */
  void CopyToHost(Slot slot);
  /**
   * Enqueue the copy of an ordinary receive packet to device storage.
   * \param slot Slot with the packet addresses and size.
   */
  void CopyToDevice(Slot slot);

  /// Keep messages in posting order until all copies on this stream finish.
  template <class Message>
  class Batch
  {
  public:
    bool Pending() const { return not messages_.empty(); }
    void Add(const Message& message, std::span<double> /*data*/, auto&& /*ready*/)
    {
      messages_.push_back(message);
    }
    void Submit(CBCD_StagedMPI& buffer)
    {
      if (Pending())
        buffer.Record();
    }
    bool Poll(CBCD_StagedMPI& buffer, auto&& ready)
    {
      if (not Pending() or not buffer.Complete())
        return false;
      for (auto& message : messages_)
        ready(message, message.slot.host);
      messages_.clear();
      return true;
    }

  private:
    /// Messages in the current packet plan.
    std::vector<Message> messages_;
  };

private:
  /// Record the staging event after enqueued transfers.
  void Record();
  /**
   * Check whether the recorded staging event is complete.
   * \return True when the stream reaches the event.
   */
  bool Complete() const;
  struct Storage;
  /// Storage for the current packet plan.
  std::unique_ptr<Storage> storage_;
};

using CBCD_MPIBuffer =
  std::conditional_t<LBSProblem::use_gpu_aware_mpi, CBCD_DirectMPI, CBCD_StagedMPI>;

} // namespace opensn::detail
