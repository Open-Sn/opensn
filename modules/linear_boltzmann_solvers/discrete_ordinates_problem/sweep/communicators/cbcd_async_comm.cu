// SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep/communicators/cbcd_async_comm.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep/angle_set/cbcd_ready_cell.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep/fluds/cbcd_fluds.h"
#include "framework/mpi/sweep_communicator.h"
#include "framework/utils/error.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep/sweep_setup_error.h"
#include "caliper/cali.h"
#include <algorithm>
#include <cassert>
#include <cstddef>
#include <limits>
#include <set>
#include <span>
#include <stdexcept>
#include <string>
#include <thread>
#include <utility>

namespace opensn
{

namespace
{

using cbcd_message::FACE_INDEX_BITS;
using cbcd_message::HEADER_WORDS;

constexpr std::size_t
MaxControlEntries(std::size_t num_faces)
{
  return (HEADER_WORDS + 1) * num_faces;
}

constexpr std::size_t TAG_STRIDE = 2;
constexpr std::size_t CONTROL_TAG_OFFSET = 0;
constexpr std::size_t PAYLOAD_TAG_OFFSET = 1;
constexpr auto UNRECEIVED_PAYLOAD = std::numeric_limits<std::uint64_t>::max();

std::size_t
SortedIndex(const std::vector<int>& partitions, int partition)
{
  const auto it = std::lower_bound(partitions.begin(), partitions.end(), partition);
  assert(it != partitions.end() and *it == partition);
  return static_cast<std::size_t>(it - partitions.begin());
}

/**
 * Post one payload in synchronous mode.
 * The send completes only after the destination has posted the matching receive, for every message
 * size and MPI protocol. A standard send of a small payload can complete as soon as its data has
 * left, so it would not show that the destination has accepted the packet (see Flush).
 */
inline mpi::Request
PostPayloadIssend(const double* values, int count, int peer, int tag, const mpi::Communicator& comm)
{
  mpi::Request request;
  OpenSnMPICall(MPI_Issend(
    values, count, MPI_DOUBLE, peer, tag, static_cast<MPI_Comm>(comm), &request.native()));
  return request;
}

} // namespace

CBCD_AsynchronousCommunicator::CBCD_AsynchronousCommunicator(
  const std::vector<CBCD_FLUDS*>& fluds_by_angle_set,
  const int groupset_id,
  const SweepCommunicator& sweep_communicator,
  const std::size_t num_workers,
  const int max_mpi_message_size)
  : sweep_communicator_(sweep_communicator),
    comm_(sweep_communicator.GetCommunicator()),
    message_limits_(max_mpi_message_size),
    fluds_by_angle_set_(fluds_by_angle_set)
{
  OpenSnInvalidArgumentIf(message_limits_.control_words <= HEADER_WORDS,
                          "The CBCD ordinary message limit must hold a header and a face");
  const auto num_angle_sets = fluds_by_angle_set.size();
  OpenSnInvalidArgumentIf(num_angle_sets == 0, "CBCD communicator requires at least one angle set");
  if (num_angle_sets > std::numeric_limits<std::uint32_t>::max())
    throw std::length_error("CBCD communicator: too many angle sets for the message format");
  outgoing_bank_ = fluds_by_angle_set.front()->GetNonLocalOutgoingPsiBank();
  incoming_bank_ = fluds_by_angle_set.front()->GetNonLocalIncomingPsiBank();
  const auto incoming = BuildIncomingQueues();
  const auto outgoing = BuildOutgoingQueues(num_workers);
  control_tag_ =
    sweep_communicator_.BuildMessageTag(groupset_id, 0, TAG_STRIDE, CONTROL_TAG_OFFSET);
  payload_tag_ =
    sweep_communicator_.BuildMessageTag(groupset_id, 0, TAG_STRIDE, PAYLOAD_TAG_OFFSET);
  send_control_.resize(MaxControlEntries(outgoing.faces));
  in_flight_.assign(destination_peers_.size(), 0);
  sending_.reserve(outgoing.payloads);
  ready_.reserve(std::min(num_workers, outgoing.faces));

  receive_control_.resize(MaxControlEntries(incoming.faces));
  control_requests_.resize(sources_.size());
  control_indices_.resize(sources_.size());
  control_statuses_.resize(sources_.size());
  receiving_.reserve(incoming.payloads);
  chunked_receives_.resize(incoming.chunked_receives);
  std::size_t control_end = 0;
  for (auto& source : sources_)
  {
    source.control_begin = control_end;
    control_end += MaxControlEntries(source.num_faces);
    source.control_end = control_end;
  }
}

CBCD_AsynchronousCommunicator::IncomingCensus
CBCD_AsynchronousCommunicator::BuildIncomingQueues()
{
  const auto num_angle_sets = fluds_by_angle_set_.size();
  std::set<int> source_set;
  for (const auto* fluds : fluds_by_angle_set_)
  {
    const auto& common_data = fluds->GetCommonData();
    const auto& partitions = common_data.GetIncomingSourcePartitions();
    source_set.insert(partitions.begin(), partitions.end());
    incoming_cell_queues_.push_back(std::make_unique<LockFreeSPSCQueue<std::uint32_t>>(
      common_data.GetNumIncomingNonlocalFaces()));
  }

  const std::vector<int> source_partitions(source_set.begin(), source_set.end());
  sources_.resize(source_partitions.size());
  for (std::size_t peer = 0; peer < sources_.size(); ++peer)
    sources_[peer].peer_rank = sweep_communicator_.GetPeerRank(source_partitions[peer]);
  incoming_faces_.assign(num_angle_sets,
                         std::vector<std::span<const CBCD_IncomingNonlocalFace>>(sources_.size()));
  IncomingCensus census;
  for (std::size_t angle_set_id = 0; angle_set_id < num_angle_sets; ++angle_set_id)
  {
    const auto& common_fluds = *fluds_by_angle_set_[angle_set_id];
    const auto& common_data = common_fluds.GetCommonData();
    const auto& partitions = common_data.GetIncomingSourcePartitions();
    for (std::size_t source_index = 0; source_index < partitions.size(); ++source_index)
    {
      const auto peer = SortedIndex(source_partitions, partitions[source_index]);
      const auto faces = common_data.GetIncomingNonlocalFacesFromSource(source_index);
      incoming_faces_[angle_set_id][peer] = faces;
      sources_[peer].num_faces += faces.size();
      for (const auto& face : faces)
      {
        const auto chunks = message_limits_.ChunkCount(std::size_t{face.num_face_nodes} *
                                                       common_fluds.GetStrideSize());
        census.payloads += chunks;
        census.chunked_receives += chunks > 1;
      }
    }
    census.faces += common_data.GetNumIncomingNonlocalFaces();
  }

  return census;
}

CBCD_AsynchronousCommunicator::OutgoingCensus
CBCD_AsynchronousCommunicator::BuildOutgoingQueues(std::size_t num_workers)
{
  const auto num_angle_sets = fluds_by_angle_set_.size();
  const auto num_destination_peers = outgoing_bank_->GetNumRanges();
  std::vector<std::vector<std::size_t>> capacities(num_destination_peers,
                                                   std::vector<std::size_t>(num_workers, 0));
  destination_peers_.resize(num_destination_peers);
  OutgoingCensus census;
  for (std::size_t angle_set_id = 0; angle_set_id < num_angle_sets; ++angle_set_id)
  {
    const auto& fluds = *fluds_by_angle_set_[angle_set_id];
    const auto& common_data = fluds.GetCommonData();
    const auto& partitions = common_data.GetDestinationPartitions();
    for (std::size_t destination = 0; destination < partitions.size(); ++destination)
      destination_peers_[fluds.GetOutgoingBankRange(destination)].peer_rank =
        sweep_communicator_.GetPeerRank(partitions[destination]);
    const auto worker_id = CBCD_AngleSetWorker(angle_set_id, num_workers);
    for (const auto& face : common_data.GetOutgoingNonlocalFaces())
    {
      census.payloads +=
        message_limits_.ChunkCount(std::size_t{face.num_face_nodes} * fluds.GetStrideSize());
      ++capacities[fluds.GetOutgoingBankRange(face.destination_index)][worker_id];
    }
    census.faces += common_data.GetNumOutgoingNonlocalFaces();
  }
  for (std::size_t destination_peer_id = 0; destination_peer_id < destination_peers_.size();
       ++destination_peer_id)
  {
    auto& destination_peer = destination_peers_[destination_peer_id];
    destination_peer.worker_queues.resize(num_workers);
    for (std::size_t worker_id = 0; worker_id < num_workers; ++worker_id)
      if (const auto capacity = capacities[destination_peer_id][worker_id]; capacity != 0)
      {
        destination_peer.worker_queues[worker_id] = std::make_unique<FaceQueue>(capacity);
        destination_peer.active_workers.push_back(worker_id);
      }
  }
  return census;
}

CBCD_AsynchronousCommunicator::~CBCD_AsynchronousCommunicator()
{
  Stop();
}

void
CBCD_AsynchronousCommunicator::Start()
{
  OpenSnLogicalErrorIf(started_, "CBCD communicator: Start called before Stop");

  for (auto& destination_peer : destination_peers_)
    for (const auto worker : destination_peer.active_workers)
      destination_peer.worker_queues[worker]->Reset();
  outgoing_bank_->Reset();
  incoming_bank_->Reset();
  for (auto& incoming_cells : incoming_cell_queues_)
    incoming_cells->Reset();
  // Workers read offsets only after the progress thread publishes the faces.
  for (auto* fluds : fluds_by_angle_set_)
    if (const auto faces = fluds->GetCommonData().GetNumIncomingNonlocalFaces(); faces != 0)
      std::fill_n(fluds->GetIncomingPayloadOffsets(), faces, UNRECEIVED_PAYLOAD);
  send_control_offset_ = 0;
  next_chunked_receive_ = 0;
  for (auto& source : sources_)
  {
    source.remaining_faces = source.num_faces;
    source.control_offset = source.control_begin;
  }
  stop_requested_.store(false, std::memory_order_relaxed);
  if (not sources_.empty() or not destination_peers_.empty())
  {
    if (comm_pool_.GetSize() == 0)
    {
      // One progress thread per groupset owns the outstanding MPI requests.
      constexpr std::size_t progress_threads = 1;
      comm_pool_.Resize(progress_threads);
      comm_pool_.AssignTask([this](std::size_t) { CommThreadLoop(); });
    }
    comm_pool_.Run(0);
  }
  started_ = true;
}

void
CBCD_AsynchronousCommunicator::Stop()
{
  stop_requested_.store(true, std::memory_order_release);
  comm_pool_.WaitAll();
  started_ = false;
}

void
CBCD_AsynchronousCommunicator::CommThreadLoop()
{
  CALI_CXX_MARK_SCOPE("CBCD_AsynchronousCommunicator::CommThreadLoop");

  detail::RunSweepStepOrAbort(
    [&]
    {
      for (std::size_t source = 0; source < sources_.size(); ++source)
        PostControl(source);
      while (true)
      {
        bool work_done = Flush();
        work_done |= PollControls();
        work_done |= PollReceives();
        work_done |= PollSends();
        // The acquire observes the stop request after the last worker publication.
        if (stop_requested_.load(std::memory_order_acquire) and OutgoingQueuesEmpty() and
            sending_.empty() and not send_copies_.Pending() and active_controls_ == 0 and
            receiving_.empty() and not receive_copies_.Pending())
          break;
        if (not work_done)
          std::this_thread::yield();
      }
    },
    "Device CBC communication progress");
}

bool
CBCD_AsynchronousCommunicator::Flush()
{
  auto& buffer = outgoing_bank_->MPIBuffer();
  const auto Post = [&](MessagePairSend& message, std::span<double> values)
  {
    message.payload_request =
      PostPayloadIssend(values.data(),
                        static_cast<int>(values.size()),
                        destination_peers_[message.destination_peer].peer_rank,
                        payload_tag_.value(),
                        comm_);
    sending_.push_back(message);
  };
  bool progress = send_copies_.Poll(buffer, Post);
  if (send_copies_.Pending())
    return false;
  for (std::size_t destination_peer_id = 0; destination_peer_id < destination_peers_.size();
       ++destination_peer_id)
  {
    // Send to a peer only after it has accepted the previous packets. Faces published in the
    // meantime merge into the next packet, so the packet size follows the rate at which the peer
    // accepts data and needs no size or delay setting.
    if (in_flight_[destination_peer_id] != 0)
      continue;
    auto& destination_peer = destination_peers_[destination_peer_id];
    ready_.clear();
    for (const auto worker : destination_peer.active_workers)
    {
      const auto faces = destination_peer.worker_queues[worker]->Take();
      if (not faces.empty())
        ready_.push_back(faces);
    }
    if (ready_.empty())
      continue;
    std::make_heap(ready_.begin(), ready_.end(), cbcd_message::LaterPayload);
    while (not ready_.empty())
    {
      const auto header = send_control_offset_;
      const auto payload_offset = ready_.front().front().offset;
      const auto packet =
        cbcd_message::Pack(ready_, message_limits_, send_control_.data() + header);
      const auto control_words = HEADER_WORDS + packet.faces;
      send_control_offset_ += control_words;
      auto control_request = comm_.isend(destination_peer.peer_rank,
                                         control_tag_,
                                         send_control_.data() + header,
                                         static_cast<int>(control_words));
      for (std::size_t offset = 0; offset < packet.values;)
      {
        const auto count = std::min(message_limits_.payload_values, packet.values - offset);
        MessagePairSend message{destination_peer_id, control_request, {}};
        auto* values =
          buffer.Acquire(outgoing_bank_->GetData() + payload_offset + offset, count, message.slot);
        buffer.CopyToHost(message.slot);
        send_copies_.Add(message, {values, count}, Post);
        ++in_flight_[destination_peer_id];
        control_request = mpi::Request{};
        offset += count;
      }
    }
    progress = true;
  }
  send_copies_.Submit(buffer);
  return progress;
}

bool
CBCD_AsynchronousCommunicator::PollSends()
{
  bool progress = false;
  for (std::size_t i = 0; i < sending_.size();)
  {
    auto& message = sending_[i];
    const bool control_complete =
      message.control_request.native() == MPI_REQUEST_NULL or mpi::test(message.control_request);
    if (not control_complete or not mpi::test(message.payload_request))
    {
      ++i;
      continue;
    }
    outgoing_bank_->MPIBuffer().Release(message.slot);
    --in_flight_[message.destination_peer];
    message = sending_.back();
    sending_.pop_back();
    progress = true;
  }
  return progress;
}

bool
CBCD_AsynchronousCommunicator::PollControls()
{
  if (active_controls_ == 0)
    return false;
  if (not mpi::test_some(control_requests_, control_indices_, control_statuses_) or
      control_indices_.empty())
    return false;
  active_controls_ -= control_indices_.size();
  for (std::size_t i = 0; i < control_indices_.size(); ++i)
  {
    const auto source_id = static_cast<std::size_t>(control_indices_[i]);
    auto& source = sources_[source_id];
    const auto entries = static_cast<std::size_t>(control_statuses_[i].count<std::uint64_t>());
    if (entries <= HEADER_WORDS or entries > source.control_end - source.control_offset)
      throw std::runtime_error(
        "Device CBC: a control message from rank " + std::to_string(source.peer_rank) + " has " +
        std::to_string(entries) + " words, but " +
        std::to_string(source.control_end - source.control_offset) + " are expected at most.");
    const auto first_face_entry = source.control_offset + HEADER_WORDS;
    const auto num_faces = entries - HEADER_WORDS;
    const auto payload_values = receive_control_[source.control_offset];
    if (not std::in_range<std::size_t>(payload_values) or payload_values == 0 or
        num_faces > source.remaining_faces)
      throw std::runtime_error("Device CBC: a control message from rank " +
                               std::to_string(source.peer_rank) + " announces " +
                               std::to_string(num_faces) + " faces with " +
                               std::to_string(payload_values) + " values, but " +
                               std::to_string(source.remaining_faces) + " faces remain.");
    const auto num_values = static_cast<std::size_t>(payload_values);
    CheckControlFaces(source_id, first_face_entry, num_faces, num_values);
    source.control_offset += entries;
    source.remaining_faces -= num_faces;
    // Post all chunks in the same source/tag order as the sender.
    std::size_t* remaining_chunks = nullptr;
    if (num_values > message_limits_.payload_values)
    {
      if (num_faces != 1 or next_chunked_receive_ == chunked_receives_.size())
        throw std::runtime_error("Device CBC: a chunked message from rank " +
                                 std::to_string(source.peer_rank) + " with " +
                                 std::to_string(num_faces) + " faces does not match the layout.");
      remaining_chunks = &chunked_receives_[next_chunked_receive_++];
      *remaining_chunks = message_limits_.ChunkCount(num_values);
    }
    const auto payload_offset = incoming_bank_->Reserve(0, num_values);
    WriteFaceOffsets(source_id, first_face_entry, num_faces, payload_offset);
    for (std::size_t offset = 0; offset < num_values;)
    {
      const auto count = std::min(message_limits_.payload_values, num_values - offset);
      PayloadReceive message{{}, first_face_entry, num_faces, remaining_chunks, count};
      auto* values = incoming_bank_->MPIBuffer().Acquire(
        incoming_bank_->GetData() + payload_offset + offset, count, message.slot);
      message.request =
        comm_.irecv(source.peer_rank, payload_tag_, values, static_cast<int>(count));
      receiving_.push_back(message);
      offset += count;
    }
    PostControl(source_id);
  }
  return true;
}

bool
CBCD_AsynchronousCommunicator::PollReceives()
{
  auto& buffer = incoming_bank_->MPIBuffer();
  const auto Publish = [&](const PayloadReceive& message, std::span<double>)
  {
    buffer.Release(message.slot);
    if (cbcd_message::CompletePayloadChunk(message.remaining_chunks))
    {
      for (std::size_t f = 0; f < message.num_faces; ++f)
      {
        const auto data_entry = receive_control_[message.first_face_entry + f];
        incoming_cell_queues_[data_entry >> FACE_INDEX_BITS]->Push(
          static_cast<std::uint32_t>(data_entry));
      }
    }
  };
  bool progress = receive_copies_.Poll(buffer, Publish);
  if (receive_copies_.Pending())
    return false;
  for (std::size_t i = 0; i < receiving_.size();)
  {
    auto& message = receiving_[i];
    mpi::Status status;
    if (not mpi::test(message.request, status))
    {
      ++i;
      continue;
    }
    cbcd_message::CheckPayloadCount(status.count<double>(), message.expected_values);
    buffer.CopyToDevice(message.slot);
    receive_copies_.Add(message, {}, Publish);
    message = receiving_.back();
    receiving_.pop_back();
    progress = true;
  }
  receive_copies_.Submit(buffer);
  return progress;
}

void
CBCD_AsynchronousCommunicator::PostControl(const std::size_t source_id)
{
  auto& source = sources_[source_id];
  if (source.remaining_faces == 0)
    return;
  const auto entries =
    std::min(source.control_end - source.control_offset, message_limits_.control_words);
  control_requests_[source_id] = comm_.irecv(source.peer_rank,
                                             control_tag_,
                                             receive_control_.data() + source.control_offset,
                                             static_cast<int>(entries));
  ++active_controls_;
}

void
CBCD_AsynchronousCommunicator::CheckControlFaces(const std::size_t source_id,
                                                 const std::size_t first_face_entry,
                                                 const std::size_t num_faces,
                                                 const std::size_t num_values) const
{
  std::size_t remaining = num_values;
  for (std::size_t i = 0; i < num_faces; ++i)
  {
    const auto data_entry = receive_control_[first_face_entry + i];
    const auto angle_set = static_cast<std::uint32_t>(data_entry >> FACE_INDEX_BITS);
    const auto destination_face_index = static_cast<std::uint32_t>(data_entry);
    if (angle_set >= fluds_by_angle_set_.size())
      throw std::out_of_range("Device CBC: a control message from rank " +
                              std::to_string(sources_[source_id].peer_rank) +
                              " contains the invalid angle set " + std::to_string(angle_set) + ".");
    const auto faces = incoming_faces_[angle_set][source_id];
    if (destination_face_index >= faces.size())
      throw std::out_of_range(
        "Device CBC: a control message from rank " + std::to_string(sources_[source_id].peer_rank) +
        " contains the invalid face index " + std::to_string(destination_face_index) +
        " for angle set " + std::to_string(angle_set) + ".");
    const auto nodes = faces[destination_face_index].num_face_nodes;
    const auto stride = fluds_by_angle_set_[angle_set]->GetStrideSize();
    if (nodes == 0 or stride > remaining / nodes)
      throw std::runtime_error("Device CBC: a payload from rank " +
                               std::to_string(sources_[source_id].peer_rank) + " with " +
                               std::to_string(num_values) + " values does not match its " +
                               std::to_string(num_faces) + " faces.");
    remaining -= std::size_t{nodes} * stride;
  }
  if (remaining != 0)
    throw std::runtime_error("Device CBC: a payload from rank " +
                             std::to_string(sources_[source_id].peer_rank) + " with " +
                             std::to_string(num_values) + " values does not match its " +
                             std::to_string(num_faces) + " faces.");
}

void
CBCD_AsynchronousCommunicator::WriteFaceOffsets(const std::size_t source_id,
                                                const std::size_t first_face_entry,
                                                const std::size_t num_faces,
                                                const std::size_t payload_offset)
{
  auto offset = payload_offset;
  for (std::size_t i = 0; i < num_faces; ++i)
  {
    auto& data_entry = receive_control_[first_face_entry + i];
    const auto angle_set = static_cast<std::uint32_t>(data_entry >> FACE_INDEX_BITS);
    const auto destination_face_index = static_cast<std::uint32_t>(data_entry);
    const auto& face = incoming_faces_[angle_set][source_id][destination_face_index];
    auto& fluds = *fluds_by_angle_set_[angle_set];
    auto& stored_offset = fluds.GetIncomingPayloadOffsets()[face.face_index];
    OpenSnLogicalErrorIf(stored_offset != UNRECEIVED_PAYLOAD,
                         "CBCD control repeats a face in the same sweep");
    stored_offset = offset;
    offset += std::size_t{face.num_face_nodes} * fluds.GetStrideSize();
    data_entry =
      (std::uint64_t{angle_set} << FACE_INDEX_BITS) | (face.cell_local_id | CBCD_REMOTE_FACE_BIT);
  }
}

bool
CBCD_AsynchronousCommunicator::OutgoingQueuesEmpty() const
{
  for (const auto& destination_peer : destination_peers_)
    for (const auto worker : destination_peer.active_workers)
      if (not destination_peer.worker_queues[worker]->IsEmpty())
        return false;
  return true;
}

} // namespace opensn
