// SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#pragma once

#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep/communicators/cbcd_message_size.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep/communicators/lock_free_spsc_queue.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep/scheduler/spmd_threadpool.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep/fluds/cbcd_mpi_buffer.h"
#include "mpicpp-lite/mpicpp-lite.h"
#include <algorithm>
#include <atomic>
#include <cstddef>
#include <cstdint>
#include <memory>
#include <span>
#include <vector>

namespace mpi = mpicpp_lite;

namespace opensn
{

class CBCD_FLUDS;
class CBCD_NonLocalBank;
class SweepCommunicator;
struct CBCD_IncomingNonlocalFace;

/**
 * Map an angle set to its sweep worker.
 * The scheduler and communicator use the same assignment.
 *
 * \param angle_set_id Angle-set index in the groupset.
 * \param num_workers Number of sweep workers. Must be at least 1.
 * \return Index of the worker that advances the angle set.
 */
constexpr std::size_t
CBCD_AngleSetWorker(std::size_t angle_set_id, std::size_t num_workers)
{
  return angle_set_id % num_workers;
}

/**
 * Return the number of sweep workers of a groupset.
 *
 * The progress thread is not a sweep worker. OPENSN_NUM_THREADS does not change the count.
 *
 * \param num_angle_sets Number of angle sets of the groupset. Must be at least 1.
 * \param requested_workers Requested number of workers (the `gpu_cbc_sweep_workers` option).
 * \return min(num_angle_sets, max(requested_workers, 1)). A worker without an angle set does no
 * work, so the number of angle sets limits the count.
 */
constexpr std::size_t
CBCD_NumSweepWorkers(std::size_t num_angle_sets, std::size_t requested_workers)
{
  return std::min(num_angle_sets, std::max<std::size_t>(requested_workers, 1));
}

/// One outgoing nonlocal face published by a sweep worker.
struct CBCD_OutgoingFaceRecord
{
  /// Angle-set index in the groupset.
  std::uint32_t angle_set_id = 0;
  /// Index of the face among the faces that the destination rank receives from this angle set.
  std::uint32_t destination_face_index = 0;
  /// Offset of the face's values in the outgoing bank, in destination-node order.
  std::size_t offset = 0;
  /// Number of doubles in the face's payload.
  std::size_t num_values = 0;
};

/**
 * Device CBC communicator shared by a groupset's angle sets.
 *
 * Each contiguous run uses a control tag and a payload tag. The control starts with a 64-bit
 * payload length in doubles. Each subsequent 64-bit entry gives the angle-set index in bits
 * 32–63 and the receiving face index in bits 0–31. The payload follows control order.
 * Message ordering for each source and tag pairs the controls and payloads.
 *
 * All ranks use the same message limit, which applies to each control and each payload chunk.
 * A face larger than the payload limit uses consecutive chunks described by a single control.
 *
 * Initialize MPI with MPI_THREAD_MULTIPLE and keep it active through destruction. A rank with
 * ordinary sends or receives uses one MPI progress thread. The calling thread exchanges lagged
 * data after ordinary traffic finishes.
 *
 * The sweep communicator and FLUDS must outlive this communicator. It shares ownership of the
 * nonlocal flux banks.
 */
// Keep comm_pool_ last so its thread joins before the state it uses is destroyed.
class CBCD_AsynchronousCommunicator // NOLINT(clang-analyzer-optin.performance.Padding)
{
public:
  /**
   * Communicator for all angle sets of a groupset, with shared nonlocal banks.
   *
   * \param fluds_by_angle_set Flux data in angle-set index order.
   * \param groupset_id Groupset index used to obtain MPI tags.
   * \param sweep_communicator Communicator borrowed for ordinary sweep traffic.
   * \param num_workers Scheduler worker count from CBCD_NumSweepWorkers.
   * \param max_mpi_message_size Message limit in bytes, including the control header.
   * \throw std::invalid_argument If there is no angle set, or if the limit cannot hold a control
   * header and a face.
   * \throw std::length_error If the number of angle sets exceeds the 32-bit message field.
   */
  CBCD_AsynchronousCommunicator(const std::vector<CBCD_FLUDS*>& fluds_by_angle_set,
                                int groupset_id,
                                const SweepCommunicator& sweep_communicator,
                                std::size_t num_workers,
                                int max_mpi_message_size);

  CBCD_AsynchronousCommunicator(const CBCD_AsynchronousCommunicator&) = delete;
  CBCD_AsynchronousCommunicator& operator=(const CBCD_AsynchronousCommunicator&) = delete;

  ~CBCD_AsynchronousCommunicator();

  /// Get the number of destination peers. Peer indices equal the outgoing-bank range indices.
  std::size_t GetNumDestinationPeers() const { return destination_peers_.size(); }

  /**
   * Borrow the unpublished queue suffix for the next submission's outgoing faces.
   *
   * The owning worker is the sole producer for this queue. It must publish the records from
   * this borrow after the device completion event and before it borrows the next suffix.
   *
   * \param destination_peer Index of the destination in the outgoing-bank peer ranges.
   * \param worker_id Index of the owning sweep worker.
   * \return Unpublished suffix of the worker's queue for this peer.
   */
  std::span<CBCD_OutgoingFaceRecord> GetOutgoingFaceSpace(std::size_t destination_peer,
                                                          std::size_t worker_id)
  {
    return destination_peers_[destination_peer].worker_queues[worker_id]->GetAppendSpace();
  }

  /**
   * Publish the prepared faces after their submission completes.
   *
   * The owning worker publishes after the device completion event and before its next borrow.
   * It appends faces in increasing payload-offset order and publishes submissions in order.
   * The queue's release and acquire operations synchronize publication with the MPI progress
   * thread.
   *
   * \param destination_peer Index of the destination in the outgoing-bank peer ranges.
   * \param worker_id Index of the owning sweep worker and sole producer for this queue.
   * \param end One past the last prepared record in the borrowed unpublished suffix.
   */
  void PublishFaces(std::size_t destination_peer,
                    std::size_t worker_id,
                    const CBCD_OutgoingFaceRecord* end)
  {
    destination_peers_[destination_peer].worker_queues[worker_id]->PublishThrough(end);
  }

  /**
   * Take local IDs of cells whose incoming flux is ready on the owning worker.
   * The worker can read the offsets and device flux after it acquires the queue entries.
   * Resetting the queues or destroying the communicator invalidates the span.
   *
   * \param angle_set_id Angle-set index in the groupset.
   * \return Local cell IDs with the remote-face bit set, one for each face received since the
   * previous call.
   */
  std::span<const std::uint32_t> TakeIncomingDependencies(std::size_t angle_set_id)
  {
    return incoming_cell_queues_[angle_set_id]->Take();
  }

  /**
   * Reset the banks and start MPI progress on ranks with sweep peers. Call serially with all
   * workers idle.
   *
   * \throw std::logic_error If Start is called again before Stop returns.
   */
  void Start();

  /**
   * Wait for all sends and expected receives to drain. Call serially after all workers
   * finish publishing faces.
   */
  void Stop();

private:
  /// Upper bounds of the ordinary traffic that this rank receives in one sweep.
  struct IncomingCensus
  {
    /// Number of incoming nonlocal faces of all angle sets.
    std::size_t faces = 0;
    /// Number of payload messages if each face arrives in its own packet.
    std::size_t payloads = 0;
    /// Number of faces that need more than one payload message.
    std::size_t chunked_receives = 0;
  };

  /// Upper bounds of the ordinary traffic that this rank sends in one sweep.
  struct OutgoingCensus
  {
    /// Number of outgoing nonlocal faces of all angle sets.
    std::size_t faces = 0;
    /// Number of payload messages if each face leaves in its own packet.
    std::size_t payloads = 0;
  };

  /**
   * Build the source peers and the queue of received cells for each angle set.
   *
   * \return Upper bounds that size the receive storage.
   */
  IncomingCensus BuildIncomingQueues();
  /**
   * Build the destination peers and their queues of outgoing faces.
   *
   * \param num_workers Number of sweep workers.
   * \return Upper bounds that size the send storage.
   */
  OutgoingCensus BuildOutgoingQueues(std::size_t num_workers);

  using FaceQueue = LockFreeSPSCQueue<CBCD_OutgoingFaceRecord>;

  /// Send state for a rank receiving ordinary face flux.
  struct DestinationPeer
  {
    /// Destination rank in the sweep communicator.
    int peer_rank = 0;
    /// One queue per sweep worker (nullptr for workers without faces for this destination).
    std::vector<std::unique_ptr<FaceQueue>> worker_queues;
    /// Indices of the workers that have a queue.
    std::vector<std::size_t> active_workers;
  };

  /// Outstanding sends of one payload chunk and, for the first chunk, of its control message.
  struct MessagePairSend
  {
    /// Index in destination_peers_, with the same numbering as outgoing-bank ranges.
    std::size_t destination_peer = 0;
    /// Request of the control send, or a null request after the first chunk.
    mpi::Request control_request;
    /// Request of the payload send.
    mpi::Request payload_request;
    /// MPI buffer that holds the payload chunk.
    [[no_unique_address]] detail::CBCD_MPIBuffer::Slot slot{};
  };

  /// Receive state for a rank sending ordinary face flux.
  struct SourcePeer
  {
    /// Source rank in the sweep communicator.
    int peer_rank = 0;
    /// Number of faces received from the source in each sweep.
    std::size_t num_faces = 0;
    /// Number of faces not yet announced by a control message in the current sweep.
    std::size_t remaining_faces = 0;
    /// Start of the source's control entries in receive_control_.
    std::size_t control_begin = 0;
    /// End of the source's control entries in receive_control_.
    std::size_t control_end = 0;
    /// Offset of the next control message in receive_control_.
    std::size_t control_offset = 0;
  };

  /// Buffer and request state for an incoming payload chunk.
  struct PayloadReceive
  {
    /// Request of the payload receive.
    mpi::Request request;
    /// Offset of the message pair's first face entry in receive_control_.
    std::size_t first_face_entry = 0;
    /// Number of faces in the packet.
    std::size_t num_faces = 0;
    /// Counter of missing chunks in chunked_receives_, or null for a payload of one message.
    std::size_t* remaining_chunks = nullptr;
    /// Number of doubles in this chunk.
    std::size_t expected_values = 0;
    /// MPI buffer that receives the payload chunk.
    [[no_unique_address]] detail::CBCD_MPIBuffer::Slot slot{};
  };

  /// Run MPI progress until Stop is requested and all traffic has drained.
  void CommThreadLoop();

  /**
   * Send the published faces to each peer that has accepted its previous packets.
   *
   * \return True if the function made progress.
   */
  bool Flush();

  /**
   * Release the buffers of completed sends.
   *
   * \return True if a send completed.
   */
  bool PollSends();

  /**
   * Post the payload receives that arrived control messages announce.
   *
   * \return True if a control message arrived.
   * \throw std::runtime_error If a control message does not match the face layout.
   */
  bool PollControls();

  /**
   * Publish the cells of completed payloads to their angle sets.
   *
   * \return True if the function made progress.
   */
  bool PollReceives();

  /**
   * Post the next control receive from a source that has faces left to announce.
   *
   * \param source_id Index in sources_.
   */
  void PostControl(std::size_t source_id);

  /**
   * Check the face identifiers and exact payload extent before reserving a buffer.
   *
   * \param source_id Index in sources_.
   * \param first_face_entry Offset of the packet's first face entry in receive_control_.
   * \param num_faces Number of faces in the packet.
   * \param num_values Number of doubles in the payload.
   * \throw std::out_of_range If an angle-set index or a face index is invalid.
   * \throw std::runtime_error If the faces do not fill the payload exactly.
   */
  void CheckControlFaces(std::size_t source_id,
                         std::size_t first_face_entry,
                         std::size_t num_faces,
                         std::size_t num_values) const;

  /**
   * Record each face's offset and reuse its control entry for the angle-set and cell IDs.
   *
   * \param source_id Index in sources_.
   * \param first_face_entry Offset of the packet's first face entry in receive_control_.
   * \param num_faces Number of faces in the packet.
   * \param payload_offset Offset of the payload in the incoming bank.
   * \throw std::logic_error If the sweep has already received one of the faces.
   */
  void WriteFaceOffsets(std::size_t source_id,
                        std::size_t first_face_entry,
                        std::size_t num_faces,
                        std::size_t payload_offset);

  /**
   * Check whether all published faces have been taken for sending.
   *
   * \return True if no worker queue has unread entries.
   */
  bool OutgoingQueuesEmpty() const;

  /// Borrowed communicator context, immutable while the sweep workers run.
  const SweepCommunicator& sweep_communicator_;
  /// Ordinary downstream peers in send order.
  std::vector<DestinationPeer> destination_peers_;
  /// Mailboxes of received downwind-cell IDs from the progress thread, indexed by angle set.
  std::vector<std::unique_ptr<LockFreeSPSCQueue<std::uint32_t>>> incoming_cell_queues_;

  /// Communicator for control and payload messages.
  mpi::Communicator comm_;
  /// Limits on packet size and MPI element counts.
  const cbcd_message::Limits message_limits_;
  /// MPI tag for packet control messages.
  mpi::Tag control_tag_;
  /// MPI tag for packet payloads.
  mpi::Tag payload_tag_;
  /// Device and host storage for outgoing nonlocal angular flux.
  std::shared_ptr<CBCD_NonLocalBank> outgoing_bank_;
  /// Device and host storage for incoming nonlocal angular flux.
  std::shared_ptr<CBCD_NonLocalBank> incoming_bank_;
  /// FLUDS indexed by angle set.
  std::vector<CBCD_FLUDS*> fluds_by_angle_set_;
  /// For each angle set, its incoming nonlocal faces indexed by source peer.
  std::vector<std::vector<std::span<const CBCD_IncomingNonlocalFace>>> incoming_faces_;
  /// Source peers, in increasing partition order.
  std::vector<SourcePeer> sources_;
  /// Control words of the message pairs sent in the current sweep.
  std::vector<std::uint64_t> send_control_;
  /// Storage for incoming control words.
  std::vector<std::uint64_t> receive_control_;
  /// Number of incomplete payload sends by destination peer.
  std::vector<std::size_t> in_flight_;
  /// MPI requests for incoming control words.
  std::vector<mpi::Request> control_requests_;

  // Only the progress thread writes this state.
  /// Sends that MPI has not completed.
  alignas(HardwareInterferenceSize) std::vector<MessagePairSend> sending_;
  /**
   * Snapshots of one destination's nonempty worker queues.
   * The queues own the records.
   */
  std::vector<std::span<const CBCD_OutgoingFaceRecord>> ready_;
  /// Receive state for incoming payloads.
  std::vector<PayloadReceive> receiving_;
  /// Payload chunks that wait for a copy to the host before their send.
  [[no_unique_address]] detail::CBCD_MPIBuffer::Batch<MessagePairSend> send_copies_;
  /// Received payload chunks that wait for a copy to the device.
  [[no_unique_address]] detail::CBCD_MPIBuffer::Batch<PayloadReceive> receive_copies_;
  /// Indices returned by the MPI control request test.
  std::vector<int> control_indices_;
  /// Statuses returned by the MPI control request test.
  std::vector<mpi::Status> control_statuses_;
  /// Offset of the next unused uint64 entry in send_control_.
  std::size_t send_control_offset_ = 0;
  /// Number of outstanding control receives.
  std::size_t active_controls_ = 0;
  /// Number of missing chunks of each payload split into multiple MPI messages.
  std::vector<std::size_t> chunked_receives_;
  /// Index of the next unused counter in chunked_receives_.
  std::size_t next_chunked_receive_ = 0;
  /// Stop flag shared by the caller and the progress thread.
  std::atomic<bool> stop_requested_{false};
  /// Whether the ordinary peer exchange is active.
  bool started_ = false;
  /**
   * Pool with the MPI progress thread, created on first Start and reused across sweeps.
   * Declared last so destruction joins the thread before destroying its state.
   */
  SPMD_ThreadPool comm_pool_;
};

} // namespace opensn
