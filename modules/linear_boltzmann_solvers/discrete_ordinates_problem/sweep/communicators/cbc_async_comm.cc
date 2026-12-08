// SPDX-FileCopyrightText: 2024 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep/communicators/cbc_async_comm.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep/communicators/sweep_send_window.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep/fluds/cbc_fluds.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep/spds/spds.h"
#include "framework/mpi/sweep_communicator.h"
#include "framework/runtime.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep/sweep_setup_error.h"
#include "framework/logging/log.h"
#include "framework/mesh/mesh/mesh.h"
#include <algorithm>
#include <cassert>
#include <cstring>
#include <exception>
#include <stdexcept>
#include <type_traits>
#include <utility>

namespace opensn
{

namespace
{

constexpr std::size_t FACE_MESSAGE_HEADER_SIZE = sizeof(std::uint8_t) + sizeof(std::size_t);
constexpr std::size_t CHUNK_MESSAGE_HEADER_SIZE = sizeof(std::uint8_t) + 4 * sizeof(std::size_t);

template <typename T>
  requires std::is_trivially_copyable_v<T>
void
WriteMessageValue(char*& buffer, const T& value)
{
  std::memcpy(static_cast<void*>(buffer), static_cast<const void*>(&value), sizeof(T));
  buffer += sizeof(T);
}

std::size_t
CheckedMessageLimit(const int bytes)
{
  if (bytes < 0)
    throw std::invalid_argument("CBC message size limits must not be negative.");
  return static_cast<std::size_t>(bytes);
}

std::size_t
MaxPayloadChunkSize(const std::size_t max_message_size)
{
  return (max_message_size - CHUNK_MESSAGE_HEADER_SIZE) / sizeof(double);
}

} // namespace

void
CBC_AsynchronousCommunicator::AppendFaceMessage(std::vector<char>& raw,
                                                MessageKind kind,
                                                std::size_t face_slot,
                                                std::span<const double> outgoing_face_psi)
{
  const auto num_values = outgoing_face_psi.size();
  const auto num_bytes = num_values * sizeof(double);
  const auto old_size = raw.size();
  const auto required_size = old_size + FACE_MESSAGE_HEADER_SIZE + num_bytes;

  raw.resize(required_size);
  auto* write_ptr = raw.data() + old_size;
  WriteMessageValue(write_ptr, static_cast<std::uint8_t>(kind));
  WriteMessageValue(write_ptr, face_slot);
  if (num_bytes != 0)
    std::memcpy(write_ptr, outgoing_face_psi.data(), num_bytes);
}

void
CBC_AsynchronousCommunicator::AppendFaceMessageChunk(std::vector<char>& raw,
                                                     MessageKind kind,
                                                     std::size_t face_slot,
                                                     std::size_t total_size,
                                                     std::size_t chunk_offset,
                                                     std::span<const double> outgoing_face_psi)
{
  const auto num_values = outgoing_face_psi.size();
  const auto num_bytes = num_values * sizeof(double);
  const auto old_size = raw.size();
  const auto required_size = old_size + CHUNK_MESSAGE_HEADER_SIZE + num_bytes;

  raw.resize(required_size);
  auto* write_ptr = raw.data() + old_size;
  WriteMessageValue(write_ptr, static_cast<std::uint8_t>(kind));
  WriteMessageValue(write_ptr, face_slot);
  WriteMessageValue(write_ptr, total_size);
  WriteMessageValue(write_ptr, chunk_offset);
  WriteMessageValue(write_ptr, num_values);
  if (num_bytes != 0)
    std::memcpy(write_ptr, outgoing_face_psi.data(), num_bytes);
}

CBC_AsynchronousCommunicator::CBC_AsynchronousCommunicator(
  std::size_t groupset_id,
  std::size_t angle_set_id,
  FLUDS& fluds,
  int max_mpi_message_size,
  int delayed_message_size,
  const SweepCommunicator& sweep_communicator,
  std::shared_ptr<SweepSendWindow> send_window)
  : AsynchronousCommunicator(fluds, groupset_id, angle_set_id, sweep_communicator),
    // Use tag offset zero for ordinary messages and offset one for delayed messages.
    message_tag_(BuildMessageTag(2, 0)),
    delayed_message_tag_(BuildMessageTag(2, 1)),
    receive_comm_(sweep_communicator.GetCommunicator()),
    cbc_fluds_(dynamic_cast<CBC_FLUDS&>(fluds)),
    send_window_(std::move(send_window)),
    num_receive_sources_(receive_comm_.size()),
    remaining_incoming_faces_(cbc_fluds_.GetCommonData().NumIncomingFaces()),
    max_mpi_message_size_(std::max(CheckedMessageLimit(max_mpi_message_size),
                                   CHUNK_MESSAGE_HEADER_SIZE + sizeof(double))),
    max_payload_chunk_size_(MaxPayloadChunkSize(max_mpi_message_size_)),
    max_delayed_chunk_size_(
      std::max(CheckedMessageLimit(delayed_message_size) / sizeof(double), std::size_t{1}))
{
  BuildMessageStructure();
}

void
CBC_AsynchronousCommunicator::BuildMessageStructure()
{
  const auto& location_successors = fluds_.GetSPDS().GetLocationSuccessors();
  send_peer_ranks_.reserve(location_successors.size());
  for (const int successor : location_successors)
    send_peer_ranks_.push_back(sweep_communicator_.GetPeerRank(successor));
  normal_sends_.open_buffer_indices.assign(send_peer_ranks_.size(), INVALID_BUFFER_INDEX);

  const auto& common = cbc_fluds_.GetCommonData();
  const auto& layout = common.GetLaggedLayout();
  for (const auto& peer : layout.destinations)
    delayed_sends_.push_back({sweep_communicator_.GetPeerRank(peer.rank), 0, 0, {}});
  for (const auto& peer : layout.sources)
    delayed_receives_.push_back({sweep_communicator_.GetPeerRank(peer.rank), 0, 0, {}});
  remaining_delayed_prelocs_ = delayed_receives_.size();
  preloc_msg_data_.assign(common.NumIncomingFaces(), {-1, 0});
  if (preloc_msg_data_.empty())
    return;
  const auto& grid = *fluds_.GetSPDS().GetGrid();
  for (const auto& cell_ptr : grid.GetLocalCells())
    for (std::size_t f = 0; f < cell_ptr->faces.size(); ++f)
    {
      const auto slot = common.IncomingFaceSlot(cell_ptr->local_id, static_cast<unsigned int>(f));
      if (slot != CBC_FLUDSCommonData::INVALID_FACE_SLOT)
        preloc_msg_data_[slot] = {
          sweep_communicator_.GetPeerRank(cell_ptr->faces[f].GetNeighborPartitionID(&grid)),
          cbc_fluds_.GetIncomingNonlocalPsiSize(cell_ptr->local_id, static_cast<unsigned int>(f))};
    }
  for (const auto& slot : preloc_msg_data_)
    if (slot.peer < 0 or slot.peer >= num_receive_sources_ or slot.size == 0)
      throw std::logic_error("CBC message structure has invalid face metadata.");
}

CBC_AsynchronousCommunicator::BufferItem&
CBC_AsynchronousCommunicator::GetOpenSendBuffer(std::size_t peer_index,
                                                std::size_t record_size,
                                                SendStream& stream)
{
  // Cap buffer growth at the serialized message limit.
  auto& open_buffer_index = stream.open_buffer_indices[peer_index];
  const auto ReserveRecord = [&](BufferItem& buffer) -> BufferItem&
  {
    const auto required = buffer.data.size() + record_size;
    if (required > buffer.data.capacity())
      buffer.data.reserve(
        std::min(max_mpi_message_size_,
                 std::max(required, buffer.data.capacity() + buffer.data.capacity())));
    if (max_mpi_message_size_ - required < FACE_MESSAGE_HEADER_SIZE + sizeof(double))
    {
      has_closed_normal_send_buffer_ = true;
      open_buffer_index = INVALID_BUFFER_INDEX;
    }
    return buffer;
  };
  if (open_buffer_index != INVALID_BUFFER_INDEX)
  {
    auto& buffer = stream.pending[open_buffer_index];
    if (buffer.data.size() + record_size <= max_mpi_message_size_)
      return ReserveRecord(buffer);

    has_closed_normal_send_buffer_ = true;
    open_buffer_index = INVALID_BUFFER_INDEX;
  }

  auto& buffer = stream.pending.emplace_back();
  buffer.peer_index = peer_index;
  open_buffer_index = stream.pending.size() - 1;
  return ReserveRecord(buffer);
}

void
CBC_AsynchronousCommunicator::QueueDownwindMessage(std::size_t peer_index,
                                                   std::size_t face_slot,
                                                   std::span<const double> outgoing_face_psi)
{
  detail::RunSweepCollectiveSequence(
    [&]
    {
      auto& stream = normal_sends_;
      assert(peer_index < stream.open_buffer_indices.size());

      const auto total_size = outgoing_face_psi.size();
      const auto complete_record_size = FACE_MESSAGE_HEADER_SIZE + total_size * sizeof(double);
      if (complete_record_size <= max_mpi_message_size_)
      {
        auto& raw = GetOpenSendBuffer(peer_index, complete_record_size, stream).data;
        AppendFaceMessage(raw, MessageKind::NORMAL_FACE_PSI, face_slot, outgoing_face_psi);
        return;
      }

      for (std::size_t offset = 0; offset < total_size; offset += max_payload_chunk_size_)
      {
        const auto chunk_size = std::min(max_payload_chunk_size_, total_size - offset);
        auto& raw = GetOpenSendBuffer(
                      peer_index, CHUNK_MESSAGE_HEADER_SIZE + chunk_size * sizeof(double), stream)
                      .data;
        AppendFaceMessageChunk(raw,
                               MessageKind::NORMAL_FACE_PSI_CHUNK,
                               face_slot,
                               total_size,
                               offset,
                               outgoing_face_psi.subspan(offset, chunk_size));
      }
    },
    "CBC ordinary face packing",
    receive_comm_);
}

bool
CBC_AsynchronousCommunicator::SendMessages(SendStream& stream,
                                           const std::vector<int>& peers,
                                           const mpi::Tag tag)
{
  if (stream.first_pending != stream.pending.size())
  {
    // Post buffers in queue order.
    while (stream.first_pending < stream.pending.size())
    {
      if (send_window_ and not send_window_->TryAcquire(1))
        break;

      auto& buffer = stream.pending[stream.first_pending];
      const auto num_posted = stream.posted.size();
      try
      {
        auto& send = stream.posted.emplace_back();
        buffer.data.shrink_to_fit();
        send.request =
          sweep_communicator_.GetCommunicator().isend(peers[buffer.peer_index], tag, buffer.data);
        send.data = std::move(buffer.data);
      }
      catch (...)
      {
        stream.posted.resize(num_posted);
        if (send_window_)
          send_window_->Release(1);
        throw;
      }
      auto& open_index = stream.open_buffer_indices[buffer.peer_index];
      if (open_index == stream.first_pending)
        open_index = INVALID_BUFFER_INDEX;
      ++stream.first_pending;
    }

    // Remove the posted prefix when it has at least as many entries as the remaining queue.
    if (stream.first_pending >= stream.pending.size() - stream.first_pending)
    {
      stream.pending.erase(stream.pending.begin(),
                           stream.pending.begin() +
                             static_cast<std::ptrdiff_t>(stream.first_pending));
      for (auto& open_index : stream.open_buffer_indices)
        if (open_index != INVALID_BUFFER_INDEX)
          open_index -= stream.first_pending;
      stream.first_pending = 0;
    }
  }

  for (std::size_t i = 0; i < stream.posted.size();)
  {
    if (not mpi::test(stream.posted[i].request))
    {
      ++i;
      continue;
    }
    if (send_window_)
      send_window_->Release(1);
    if (i != stream.posted.size() - 1)
      stream.posted[i] = std::move(stream.posted.back());
    stream.posted.pop_back();
  }

  return stream.Empty();
}

bool
CBC_AsynchronousCommunicator::SendData()
{
  bool done = false;
  detail::RunSweepCollectiveSequence(
    [&] { done = SendMessages(normal_sends_, send_peer_ranks_, message_tag_); },
    "CBC ordinary send",
    receive_comm_);
  // A full send window can hold closed buffers in the queue. Keep the signal set until SendData
  // posts them. The queue holds all open buffers, so each other queued buffer is a closed buffer.
  const auto num_open =
    std::ranges::count_if(normal_sends_.open_buffer_indices,
                          [](std::size_t index) { return index != INVALID_BUFFER_INDEX; });
  has_closed_normal_send_buffer_ =
    normal_sends_.pending.size() - normal_sends_.first_pending > static_cast<std::size_t>(num_open);
  return done;
}

bool
CBC_AsynchronousCommunicator::FlushSendBuffers()
{
  if (not SendData())
    return false;
  if (delayed_sends_.empty())
    return true;

  bool done = true;
  detail::RunSweepCollectiveSequence(
    [&]
    {
      for (std::size_t i = 0; i < delayed_sends_.size(); ++i)
      {
        auto& peer = delayed_sends_[i];
        const auto data = cbc_fluds_.GetDelayedRemoteSendRange(i);
        if (peer.posted_count != 0 and mpi::test(peer.request))
        {
          if (send_window_)
            send_window_->Release(1);
          peer.offset += peer.posted_count;
          peer.posted_count = 0;
        }
        if (peer.offset == data.size())
          continue;
        done = false;
        if (peer.posted_count != 0 or (send_window_ and not send_window_->TryAcquire(1)))
          continue;
        if (peer.offset == 0)
          cbc_fluds_.OrderDelayedRemoteSendRange(i);
        peer.posted_count = std::min(max_delayed_chunk_size_, data.size() - peer.offset);
        peer.request = receive_comm_.isend(peer.rank,
                                           delayed_message_tag_,
                                           data.data() + peer.offset,
                                           static_cast<int>(peer.posted_count));
      }
    },
    "CBC delayed send",
    receive_comm_);
  return done;
}

void
CBC_AsynchronousCommunicator::ReleaseCompletedSendBuffers()
{
  assert(normal_sends_.Empty());
  std::vector<BufferItem>().swap(normal_sends_.pending);
  std::vector<PostedSend>().swap(normal_sends_.posted);
  std::vector<char>().swap(receive_buffer_);
}

void
CBC_AsynchronousCommunicator::Reset()
{
  assert(normal_sends_.Empty() and remaining_delayed_prelocs_ == 0);
  ReleaseCompletedSendBuffers();
  for (auto* peers : {&delayed_sends_, &delayed_receives_})
    for (auto& peer : *peers)
    {
      assert(peer.posted_count == 0);
      peer.offset = 0;
    }
  remaining_delayed_prelocs_ = delayed_receives_.size();
  for (auto& slot : preloc_msg_data_)
    slot.received = 0;
  remaining_incoming_faces_ = preloc_msg_data_.size();
  has_closed_normal_send_buffer_ = false;
}

void
CBC_AsynchronousCommunicator::UnpackBuffer(std::span<const char> message,
                                           int source,
                                           std::vector<std::uint32_t>& cells_who_received_data)
{
  if (source < 0 or source >= num_receive_sources_ or message.empty())
    throw std::logic_error("CBC message has an invalid source or empty payload");
  const auto Read = [&]<typename T>()
  {
    if (message.size() < sizeof(T))
      throw std::logic_error("The CBC message header is incomplete.");
    T value;
    std::memcpy(&value, message.data(), sizeof(T));
    message = message.subspan(sizeof(T));
    return value;
  };
  auto& slots = preloc_msg_data_;
  while (not message.empty())
  {
    const auto kind = Read.template operator()<std::uint8_t>();
    if (kind != static_cast<std::uint8_t>(MessageKind::NORMAL_FACE_PSI) and
        kind != static_cast<std::uint8_t>(MessageKind::NORMAL_FACE_PSI_CHUNK))
      throw std::logic_error("CBC message has an invalid record kind.");
    const auto index = Read.template operator()<std::size_t>();
    if (index >= slots.size() or slots[index].peer != source)
      throw std::logic_error("The CBC face record has an invalid slot or source.");
    auto& slot = slots[index];
    std::size_t total = slot.size, offset = 0, count = total;
    if (kind == static_cast<std::uint8_t>(MessageKind::NORMAL_FACE_PSI_CHUNK))
    {
      total = Read.template operator()<std::size_t>();
      offset = Read.template operator()<std::size_t>();
      count = Read.template operator()<std::size_t>();
    }
    // Use subtraction and division to check lengths without integer overflow.
    if (total != slot.size or offset != slot.received or offset >= total or count == 0 or
        count > total - offset or count > message.size() / sizeof(double))
      throw std::logic_error(
        "The CBC face record has invalid, incomplete, or duplicate fragment bounds.");
    const bool complete = count == total - offset;
    auto incoming = cbc_fluds_.PrepareIncomingNonlocalPsiBySlot(index, total);
    std::memcpy(incoming.psi.data() + offset, message.data(), count * sizeof(double));
    if (complete)
    {
      cells_who_received_data.push_back(incoming.cell_local_id);
      --remaining_incoming_faces_;
    }
    slot.received += count;
    message = message.subspan(count * sizeof(double));
  }
}

void
CBC_AsynchronousCommunicator::ReceiveAvailableMessages(
  const mpi::Tag tag, std::vector<std::uint32_t>& cells_who_received_data)
{
  mpi::Status status;
  while (receive_comm_.iprobe(mpi::ANY_SOURCE, tag, status))
  {
    const int source_rank = status.source(), num_bytes = status.count<char>();
    try
    {
      if (num_bytes <= 0)
        throw std::logic_error("CBC message size must be positive.");
      receive_buffer_.resize(static_cast<std::size_t>(num_bytes));
      const auto received = receive_comm_.recv(source_rank, tag, receive_buffer_.data(), num_bytes);
      if (received.error())
        throw std::logic_error("CBC could not receive the message.");
      UnpackBuffer(receive_buffer_, source_rank, cells_who_received_data);
    }
    catch (const std::exception& error)
    {
      // Abort because peers may still wait for these faces.
      try
      {
        log.LogAllError() << "CBC receive error, angle set " << angle_set_id_ << ", source "
                          << source_rank << ": " << error.what();
      }
      catch (...)
      {
        // Abort even if the log fails.
        mpi_comm.abort(EXIT_FAILURE);
        std::terminate();
      }
      mpi_comm.abort(EXIT_FAILURE);
      throw;
    }
  }
  // Release the temporary receive buffer after all message views expire.
  std::vector<char>().swap(receive_buffer_);
}

void
CBC_AsynchronousCommunicator::ReceiveData(std::vector<std::uint32_t>& cells_who_received_data)
{
  cells_who_received_data.clear();
  if (remaining_incoming_faces_ != 0)
    ReceiveAvailableMessages(message_tag_, cells_who_received_data);
}

bool
CBC_AsynchronousCommunicator::ReceiveDelayedData()
{
  if (remaining_delayed_prelocs_ == 0)
    return true;
  detail::RunSweepCollectiveSequence(
    [&]
    {
      for (std::size_t i = 0; i < delayed_receives_.size(); ++i)
      {
        auto& peer = delayed_receives_[i];
        auto data = cbc_fluds_.DelayedPrelocIOutgoingPsi()[i];
        if (peer.offset == data.size())
          continue;
        if (peer.posted_count != 0)
        {
          mpi::Status status;
          if (not mpi::test(peer.request, status))
            continue;
          if (status.count<double>() != static_cast<int>(peer.posted_count))
            throw std::logic_error("CBC delayed receive has an invalid count.");
          peer.offset += peer.posted_count;
          peer.posted_count = 0;
          if (peer.offset == data.size())
          {
            --remaining_delayed_prelocs_;
            continue;
          }
        }
        peer.posted_count = std::min(max_delayed_chunk_size_, data.size() - peer.offset);
        peer.request = receive_comm_.irecv(peer.rank,
                                           delayed_message_tag_,
                                           data.data() + peer.offset,
                                           static_cast<int>(peer.posted_count));
      }
    },
    "CBC delayed receive",
    receive_comm_);
  return remaining_delayed_prelocs_ == 0;
}

} // namespace opensn
