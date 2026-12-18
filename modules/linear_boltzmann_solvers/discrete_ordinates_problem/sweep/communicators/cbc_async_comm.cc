// SPDX-FileCopyrightText: 2024 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep/communicators/cbc_async_comm.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep/communicators/sweep_send_window.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep/fluds/cbc_fluds.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep/spds/spds.h"
#include "framework/mpi/sweep_communicator.h"
#include "framework/runtime.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep/sweep_setup_error.h"
#include "framework/mesh/mesh/mesh.h"
#include <boost/endian/conversion.hpp>
#include <algorithm>
#include <bit>
#include <cassert>
#include <cstring>
#include <limits>
#include <stdexcept>
#include <utility>

namespace opensn
{

namespace
{

// Ordinary face records carry a byte kind, little-endian uint64 fields, and binary64 values.
constexpr std::size_t FACE_MESSAGE_HEADER_SIZE = sizeof(std::uint8_t) + sizeof(std::uint64_t);
constexpr std::size_t CHUNK_MESSAGE_HEADER_SIZE = sizeof(std::uint8_t) + 4 * sizeof(std::uint64_t);
static_assert(sizeof(double) == sizeof(std::uint64_t) and std::numeric_limits<double>::is_iec559);
static_assert(sizeof(std::size_t) <= sizeof(std::uint64_t));

template <typename T>
void
WriteMessageValue(char*& buffer, T value)
{
  value = boost::endian::native_to_little(value);
  std::memcpy(buffer, &value, sizeof(T));
  buffer += sizeof(T);
}

void
WriteFaceValues(char* buffer, std::span<const double> values)
{
  if (values.empty())
    return;
  if constexpr (std::endian::native == std::endian::little)
    std::memcpy(buffer, values.data(), values.size_bytes());
  else
    for (const auto value : values)
      WriteMessageValue(buffer, std::bit_cast<std::uint64_t>(value));
}

void
ReadFaceValues(const char* buffer, std::span<double> values)
{
  if constexpr (std::endian::native == std::endian::little)
    std::memcpy(values.data(), buffer, values.size_bytes());
  else
    for (auto& value : values)
    {
      std::uint64_t bits;
      std::memcpy(&bits, buffer, sizeof(bits));
      value = std::bit_cast<double>(boost::endian::little_to_native(bits));
      buffer += sizeof(bits);
    }
}

std::size_t
CheckedMessageLimit(const int bytes)
{
  if (bytes < 0)
    throw std::invalid_argument("CBC message size limits must not be negative.");
  return static_cast<std::size_t>(bytes);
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
  WriteMessageValue(write_ptr, static_cast<std::uint64_t>(face_slot));
  WriteFaceValues(write_ptr, outgoing_face_psi);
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
  WriteMessageValue(write_ptr, static_cast<std::uint64_t>(face_slot));
  WriteMessageValue(write_ptr, static_cast<std::uint64_t>(total_size));
  WriteMessageValue(write_ptr, static_cast<std::uint64_t>(chunk_offset));
  WriteMessageValue(write_ptr, static_cast<std::uint64_t>(num_values));
  WriteFaceValues(write_ptr, outgoing_face_psi);
}

CBC_AsynchronousCommunicator::CBC_AsynchronousCommunicator(
  std::size_t groupset_id,
  std::size_t angle_set_id,
  FLUDS& fluds,
  CBCMessageLimits limits,
  const SweepCommunicator& sweep_communicator,
  std::shared_ptr<SweepSendWindow> send_window)
  : AsynchronousCommunicator(fluds, groupset_id, angle_set_id, sweep_communicator),
    message_tag_(BuildMessageTag()),
    receive_comm_(sweep_communicator.GetCommunicator()),
    delayed_comm_(sweep_communicator.GetDelayedCommunicator()),
    cbc_fluds_(dynamic_cast<CBC_FLUDS&>(fluds)),
    send_window_(std::move(send_window)),
    num_receive_sources_(receive_comm_.size()),
    remaining_incoming_faces_(cbc_fluds_.GetCommonData().NumIncomingFaces()),
    max_mpi_message_size_(std::max(CheckedMessageLimit(limits.ordinary_bytes),
                                   CHUNK_MESSAGE_HEADER_SIZE + sizeof(double))),
    max_payload_chunk_size_((max_mpi_message_size_ - CHUNK_MESSAGE_HEADER_SIZE) / sizeof(double)),
    max_delayed_chunk_size_(
      std::max(CheckedMessageLimit(limits.delayed_bytes) / sizeof(double), std::size_t{1}))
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
  if ((not layout.destinations.empty() or not layout.sources.empty()) and
      not delayed_comm_.is_valid())
    throw std::logic_error("CBC delayed faces require a delayed message communicator.");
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
                                                SendStream& stream) const
{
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
      ++stream.closed_pending;
      open_buffer_index = INVALID_BUFFER_INDEX;
    }
    return buffer;
  };
  if (open_buffer_index != INVALID_BUFFER_INDEX)
  {
    auto& buffer = stream.pending[open_buffer_index];
    if (buffer.data.size() + record_size <= max_mpi_message_size_)
      return ReserveRecord(buffer);

    ++stream.closed_pending;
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
    while (stream.first_pending < stream.pending.size())
    {
      if (send_window_ and not send_window_->TryAcquire(1))
        break;

      auto& buffer = stream.pending[stream.first_pending];
      const auto num_posted = stream.posted.size();
      try
      {
        auto& send = stream.posted.emplace_back();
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
      else
        --stream.closed_pending;
      ++stream.first_pending;
    }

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
        peer.request = delayed_comm_.isend(
          peer.rank, message_tag_, data.data() + peer.offset, static_cast<int>(peer.posted_count));
      }
    },
    "CBC delayed send",
    delayed_comm_);
  return done;
}

void
CBC_AsynchronousCommunicator::ReleaseCompletedSendBuffers()
{
  assert(normal_sends_.Empty() and normal_sends_.closed_pending == 0);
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
    return boost::endian::little_to_native(value);
  };
  const auto read_size = [&]()
  {
    const auto value = Read.template operator()<std::uint64_t>();
    if (not std::in_range<std::size_t>(value))
      throw std::logic_error("The CBC message header value exceeds the local size range.");
    return static_cast<std::size_t>(value);
  };
  auto& slots = preloc_msg_data_;
  while (not message.empty())
  {
    const auto kind = Read.template operator()<std::uint8_t>();
    if (kind != static_cast<std::uint8_t>(MessageKind::NORMAL_FACE_PSI) and
        kind != static_cast<std::uint8_t>(MessageKind::NORMAL_FACE_PSI_CHUNK))
      throw std::logic_error("CBC message has an invalid record kind.");
    const auto index = read_size();
    if (index >= slots.size() or slots[index].peer != source)
      throw std::logic_error("The CBC face record has an invalid slot or source.");
    auto& slot = slots[index];
    std::size_t total = slot.size, offset = 0, count = total;
    if (kind == static_cast<std::uint8_t>(MessageKind::NORMAL_FACE_PSI_CHUNK))
    {
      total = read_size();
      offset = read_size();
      count = read_size();
    }
    if (total != slot.size or offset != slot.received or offset >= total or count == 0 or
        count > total - offset or count > message.size() / sizeof(double))
      throw std::logic_error(
        "The CBC face record has invalid, incomplete, or duplicate fragment bounds.");
    const bool complete = count == total - offset;
    auto incoming = cbc_fluds_.PrepareIncomingNonlocalPsiBySlot(index, total);
    ReadFaceValues(message.data(), incoming.psi.subspan(offset, count));
    if (complete)
    {
      cells_who_received_data.push_back(incoming.cell_local_id);
      cbc_fluds_.PublishIncomingNonlocalPsi(index);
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
  detail::RunSweepCollectiveSequence(
    [&]
    {
      mpi::Status status;
      while (remaining_incoming_faces_ != 0 and receive_comm_.iprobe(mpi::ANY_SOURCE, tag, status))
      {
        const int source_rank = status.source(), num_bytes = status.count<char>();
        if (num_bytes <= 0)
          throw std::logic_error("CBC message size must be positive.");
        receive_buffer_.resize(static_cast<std::size_t>(num_bytes));
        const auto received =
          receive_comm_.recv(source_rank, tag, receive_buffer_.data(), num_bytes);
        if (received.error())
          throw std::logic_error("CBC could not receive the message.");
        UnpackBuffer(receive_buffer_, source_rank, cells_who_received_data);
      }
    },
    "CBC ordinary receive",
    receive_comm_);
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
        peer.request = delayed_comm_.irecv(
          peer.rank, message_tag_, data.data() + peer.offset, static_cast<int>(peer.posted_count));
      }
    },
    "CBC delayed receive",
    delayed_comm_);
  return remaining_delayed_prelocs_ == 0;
}

} // namespace opensn
