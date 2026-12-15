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

/// Direct MPI access to CBCD packets in device memory.
struct CBCD_DirectMPI
{
  /// Placeholder slot for direct device MPI.
  struct Slot
  {
  };

  /// Do nothing, because direct MPI needs no host storage.
  void Allocate(std::size_t /*ordinary*/, std::size_t /*tail*/) const {}
  /**
   * Get the device address of the lagged MPI range.
   * \param device Start of the device bank.
   * \param offset Offset from the start of the device bank in doubles.
   * \return Device address for MPI access.
   */
  double* TailData(double* device, std::size_t offset) const { return device + offset; }
  /// Do nothing, because MPI reads the device bank.
  void PrepareSend(double* /*device*/, std::size_t /*offset*/, std::size_t /*count*/) const {}
  /// Do nothing, because MPI writes the device bank.
  void FinishReceive(double* /*device*/, std::size_t /*offset*/, std::size_t /*count*/) const {}

  /**
   * Get the MPI address of an ordinary packet.
   * \param device Device address of the packet.
   * \return The same device address.
   */
  double* Acquire(double* device, std::size_t /*count*/, Slot& /*slot*/) const { return device; }
  /// Do nothing, because a direct slot owns no storage.
  void Release(Slot /*slot*/) const {}
  /// Do nothing, because MPI reads the device bank.
  void CopyToHost(Slot /*slot*/) const {}
  /// Do nothing, because MPI writes the device bank.
  void CopyToDevice(Slot /*slot*/) const {}

  /**
   * Batch that passes each message on without a copy.
   * \tparam Message Message record of the communicator.
   */
  template <class Message>
  struct Batch
  {
    /**
     * Check whether messages wait for a copy.
     * \return False, because no message waits.
     */
    constexpr bool Pending() const { return false; }
    /**
     * Pass a message to its callback at once.
     * \param message Message to pass on.
     * \param data Payload in device memory.
     * \param ready Callback that receives the message and its payload.
     */
    void Add(Message& message, std::span<double> data, auto&& ready) const { ready(message, data); }
    /// Do nothing, because there are no copies.
    void Submit(CBCD_DirectMPI& /*buffer*/) const {}
    /**
     * Check for completed copies.
     * \return False, because there are no copies.
     */
    bool Poll(CBCD_DirectMPI& /*buffer*/, auto&& /*ready*/) const { return false; }
  };
};

/**
 * Pinned host buffers for MPI access to CBCD packets in device memory.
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
    /// Host copy of the packet.
    std::span<double> host;
    /// Device address of the packet.
    double* device;
  };

  CBCD_StagedMPI();
  ~CBCD_StagedMPI();

  /**
   * Allocate pinned host storage for the lagged MPI range.
   * Acquire allocates the storage for ordinary packets when it needs it.
   * \param ordinary Number of doubles before the lagged range in the device bank.
   * \param tail Number of doubles in the lagged range.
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
   * \throw std::invalid_argument If `count` is zero.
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

  /**
   * Messages in posting order that wait until all copies on the stream finish.
   * \tparam Message Message record of the communicator, with the packet's slot.
   */
  template <class Message>
  class Batch
  {
  public:
    /**
     * Check whether messages wait for their copies.
     * \return True if the batch holds a message.
     */
    bool Pending() const { return not messages_.empty(); }
    /**
     * Add a message whose copy is on the stream.
     * \param message Message to keep until Poll passes it on.
     */
    void Add(const Message& message, std::span<double> /*data*/, auto&& /*ready*/)
    {
      messages_.push_back(message);
    }
    /**
     * Record the event that marks the end of the batch's copies.
     * \param buffer Buffer that enqueued the copies.
     */
    void Submit(CBCD_StagedMPI& buffer)
    {
      if (Pending())
        buffer.Record();
    }
    /**
     * Pass on all messages if their copies are complete.
     * \param buffer Buffer that enqueued the copies.
     * \param ready Callback that receives each message and its payload in host memory.
     * \return True if the batch passed its messages on.
     */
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
    /// Messages whose copies have not completed.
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
  /// Host buffers with their copy stream and event, or null before Allocate.
  std::unique_ptr<Storage> storage_;
};

using CBCD_MPIBuffer =
  std::conditional_t<LBSProblem::use_gpu_aware_mpi, CBCD_DirectMPI, CBCD_StagedMPI>;

} // namespace opensn::detail
