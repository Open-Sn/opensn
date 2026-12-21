// SPDX-FileCopyrightText: 2024 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#pragma once

#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep/communicators/async_comm.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep/communicators/cbc_message_struct.h"
#include "mpicpp-lite/mpicpp-lite.h"
#include <cstddef>
#include <cstdint>
#include <limits>
#include <memory>
#include <span>
#include <vector>

namespace opensn
{

namespace mpi = mpicpp_lite;

class SweepCommunicator;
class SweepSendWindow;
class CBC_FLUDS;

/// Byte limits for the host CBC message streams.
struct CBCMessageLimits
{
  int ordinary_bytes;
  int delayed_bytes;
};

/// Host CBC asynchronous communicator.
class CBC_AsynchronousCommunicator : public AsynchronousCommunicator
{
public:
  /**
   * Asynchronous face communication for one host CBC angle set.
   * The communicator retains send buffers until their MPI requests finish.
   * Use one scheduler thread to advance the communicator.
   *
   * \param groupset_id Groupset ID that the communicator uses to reserve MPI tags.
   * \param angle_set_id Angle set ID that the communicator uses to reserve MPI tags.
   * \param fluds Finalized host CBC FLUDS, which must outlive this communicator.
   * \param limits Byte limits for the ordinary and delayed streams, raised to fit one value.
   * \param sweep_communicator Communication context, which must outlive this object.
   * \param send_window Limit for the groupset's angle sets, or null for unlimited sends.
   * \throw std::invalid_argument If a message size limit is negative.
   */
  explicit CBC_AsynchronousCommunicator(std::size_t groupset_id,
                                        std::size_t angle_set_id,
                                        FLUDS& fluds,
                                        CBCMessageLimits limits,
                                        const SweepCommunicator& sweep_communicator,
                                        std::shared_ptr<SweepSendWindow> send_window = nullptr);

  /**
   * Queue downwind nonlocal face psi for asynchronous send.
   *
   * \param peer_index Index in the ordinary SPDS successor list.
   * \param face_slot Face slot on the receiving rank.
   * \param outgoing_face_psi Face psi values to append to the destination send buffer.
   */
  void QueueDownwindMessage(std::size_t peer_index,
                            std::size_t face_slot,
                            std::span<const double> outgoing_face_psi);

  /**
   * Post ordinary sends or check their MPI requests for completion.
   *
   * \return True when all ordinary sends finish.
   */
  bool SendData();

  /**
   * Advance ordinary and delayed sends.
   * Call after all cells in the angle set finish. Advance delayed sends once ordinary sends finish.
   *
   * \return True when both send streams finish.
   */
  bool FlushSendBuffers();

  /**
   * Receive available angular flux while ordinary incoming faces remain.
   *
   * The communicator clears the output vector before it records completed faces.
   *
   * \param cells_who_received_data One local cell ID per completed ordinary face.
   */
  void ReceiveData(std::vector<std::uint32_t>& cells_who_received_data);

  /**
   * Receive lagged angular flux into a fixed range for each delayed source rank.
   *
   * \return True when each delayed source delivers its full range.
   */
  bool ReceiveDelayedData();

  /**
   * Check for outstanding ordinary sends.
   *
   * \return True if the stream has a queued or in-flight ordinary send.
   */
  bool HasPendingCommunication() const noexcept { return not normal_sends_.Empty(); }

  /**
   * Check whether a closed ordinary send buffer awaits posting.
   *
   * \return True if the queue holds a closed ordinary send buffer.
   */
  bool HasClosedNormalSendBuffer() const noexcept { return normal_sends_.closed_pending != 0; }

  /**
   * Release storage for ordinary sends and the temporary receive buffer.
   * Call after all ordinary sends finish. MPI can still use the separate delayed send storage.
   */
  void ReleaseCompletedSendBuffers();

  /**
   * Reset send and receive state for another sweep.
   *
   * Wait for all ordinary and delayed sends and receives to finish before this call.
   */
  void Reset();

protected:
  /// Build peer and face lookup tables from the finalized FLUDS metadata.
  void BuildMessageStructure();

  /**
   * Check and store the ordinary face records in a message.
   * Each fragment offset must equal the count of values already in storage for that face.
   * A bad record leaves earlier records in storage. The caller in the sweep aborts on failure.
   *
   * \param message Borrowed packed bytes, valid throughout this call.
   * \param source Source rank in the sweep communicator.
   * \param cells_who_received_data Local cell ID to append for each completed ordinary face.
   * \throw std::logic_error If the message is empty or its source, kind, slot, or record is
   * invalid.
   */
  void UnpackBuffer(std::span<const char> message,
                    int source,
                    std::vector<std::uint32_t>& cells_who_received_data);

private:
  using MessageKind = CBC_MessageKind;

  /// Progress of delayed sends to one successor rank.
  struct DelayedPeer
  {
    /// Destination MPI rank.
    int rank = -1;
    /// Number of angular flux values sent to this rank.
    std::size_t offset = 0;
    /// Number of angular flux values in the outstanding request.
    std::size_t posted_count = 0;
    /// MPI request for the current delayed send.
    mpi::Request request;
  };

  /// Destination-batched send buffer.
  struct BufferItem
  {
    /// Index of the destination in this stream's successor list.
    std::size_t peer_index = 0;
    /// Serialized face-psi data.
    std::vector<char> data;
  };

  /**
   * Send request with its packed bytes.
   * The object retains the bytes until MPI completes the send.
   */
  struct PostedSend
  {
    /// Packed bytes retained until the request completes.
    std::vector<char> data;
    /// MPI request for the packed bytes.
    mpi::Request request;
  };

  /// Queue and in-flight requests for a stream of ordinary sends.
  struct SendStream
  {
    /**
     * Send buffer queue.
     * The communicator moved entries before first_pending to posted.
     */
    std::vector<BufferItem> pending;
    /// Index of the next buffer to post.
    std::size_t first_pending = 0;
    /// Buffers closed by the packer and still waiting to be posted.
    std::size_t closed_pending = 0;
    /// Requests and buffers for sends in progress.
    std::vector<PostedSend> posted;
    /// Index of the writable buffer in pending, by successor peer.
    std::vector<std::size_t> open_buffer_indices;

    bool Empty() const noexcept { return first_pending == pending.size() and posted.empty(); }
  };

  /**
   * Append one complete face record to a send buffer.
   *
   * \param raw Destination byte buffer.
   * \param kind Message kind for a complete face.
   * \param face_slot Face slot on the receiving rank.
   * \param outgoing_face_psi Angular flux to copy into the buffer, ordered by face node,
   * direction in the angle set, and group.
   */
  static void AppendFaceMessage(std::vector<char>& raw,
                                MessageKind kind,
                                std::size_t face_slot,
                                std::span<const double> outgoing_face_psi);

  /**
   * Append one fragment of a face record to a send buffer.
   *
   * \param raw Destination byte buffer.
   * \param kind Message kind for a fragment.
   * \param face_slot Face slot on the receiving rank.
   * \param total_size Number of angular flux values in the complete face.
   * \param chunk_offset Offset in the complete face, in angular flux values.
   * \param outgoing_face_psi Angular flux values to copy into the buffer.
   */
  static void AppendFaceMessageChunk(std::vector<char>& raw,
                                     MessageKind kind,
                                     std::size_t face_slot,
                                     std::size_t total_size,
                                     std::size_t chunk_offset,
                                     std::span<const double> outgoing_face_psi);

  /**
   * Return a send buffer with room for one more record.
   *
   * \param peer_index Index in the ordinary SPDS successor list.
   * \param record_size Number of bytes in the record.
   * \param stream Queued buffers, posted requests, and writable buffer indices for these peers.
   * \return Writable buffer for the specified peer.
   */
  BufferItem&
  GetOpenSendBuffer(std::size_t peer_index, std::size_t record_size, SendStream& stream) const;

  /**
   * Post queued buffers in order. Release storage for completed requests.
   *
   * \param stream Ordinary send stream.
   * \param peers Communicator ranks of the successors in this stream.
   * \param tag MPI tag for this stream.
   * \return True when this stream has no queued or active sends.
   */
  bool SendMessages(SendStream& stream, const std::vector<int>& peers, mpi::Tag tag);

  /**
   * Receive available ordinary CBC messages.
   *
   * \param tag MPI tag for ordinary messages.
   * \param cells_who_received_data Local cell ID to append for each completed ordinary face.
   */
  void ReceiveAvailableMessages(mpi::Tag tag, std::vector<std::uint32_t>& cells_who_received_data);

  /// MPI tag for this angle set on each message communicator.
  const mpi::Tag message_tag_;
  /// Communicator for incoming face values.
  const mpi::Communicator& receive_comm_;
  /// Private context for delayed messages, including when ordinary messages use the same tag.
  const mpi::Communicator& delayed_comm_;
  /// CBC FLUDS.
  CBC_FLUDS& cbc_fluds_;
  /// Optional rank-local send limit for all angle sets and both message streams.
  std::shared_ptr<SweepSendWindow> send_window_;
  SendStream normal_sends_;
  std::vector<DelayedPeer> delayed_sends_;
  std::vector<DelayedPeer> delayed_receives_;
  /// Receive buffer for one packed MPI message.
  std::vector<char> receive_buffer_;
  /// Communicator ranks in the ordinary successor list.
  std::vector<int> send_peer_ranks_;
  /// Rank count of the sweep communicator.
  const int num_receive_sources_;
  /// Metadata and receive counts for ordinary faces in this angle set.
  std::vector<CBC_MessageDetails> preloc_msg_data_;
  /// Number of incomplete delayed receive ranges.
  std::size_t remaining_delayed_prelocs_ = 0;
  /// Number of incomplete ordinary faces, including partially received faces.
  std::size_t remaining_incoming_faces_ = 0;
  /// Maximum ordinary message size in bytes.
  std::size_t max_mpi_message_size_ = 0;
  /// Maximum number of angular flux values in one fragment.
  std::size_t max_payload_chunk_size_ = 1;
  /// Maximum number of delayed values in one MPI message.
  const std::size_t max_delayed_chunk_size_;
  /// Sentinel for no open send buffer.
  static constexpr std::size_t INVALID_BUFFER_INDEX = std::numeric_limits<std::size_t>::max();
};

} // namespace opensn
