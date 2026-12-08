// SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep/communicators/cbcd_lagged_exchange.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep/communicators/cbcd_message_size.h"
#include <algorithm>
#include <stdexcept>
#include <thread>

namespace opensn
{

CBCD_LaggedExchange::CBCD_LaggedExchange(const SweepCommunicator& communicator,
                                         int groupset,
                                         int message_bytes,
                                         CBCD_LaggedRemoteBank& bank)
  : comm_(communicator.GetCommunicator()),
    tag_(communicator.BuildMessageTag(groupset, 0, 3, 2)),
    limit_(cbcd_message::Limits(message_bytes).payload_values),
    bank_(bank)
{
  if (message_bytes <= 0 or limit_ == 0)
    throw std::invalid_argument("Device CBC: invalid lagged message limit.");

  const auto setup = [&](const auto& ranges, auto& peers)
  {
    peers.reserve(ranges.size());
    for (const auto& range : ranges)
      peers.push_back({communicator.GetPeerRank(range.peer), range.begin, range.size, 0, {}});
  };
  setup(bank_.receives, receives_);
  setup(bank_.sends, sends_);
}

void
CBCD_LaggedExchange::Exchange()
{
  auto& incoming = *bank_.incoming;
  auto& outgoing = *bank_.outgoing;
  const auto incoming_new = bank_.incoming_begin + bank_.incoming_size;
  const auto* send_values = outgoing.GetMPIData();
  auto* receive_values = incoming.GetMPIData();
  const auto chunk_size = [&](const Peer& peer)
  { return std::min(limit_, peer.size - peer.cursor); };
  const auto post_receive = [&](Peer& peer)
  {
    double* values = receive_values + incoming_new + peer.begin + peer.cursor;
    peer.request = comm_.irecv(peer.rank, tag_, values, static_cast<int>(chunk_size(peer)));
  };
  const auto post_send = [&](Peer& peer)
  {
    const auto count = chunk_size(peer);
    const auto offset = peer.begin + peer.cursor;
    const double* values = send_values + offset;
    peer.request = comm_.isend(peer.rank, tag_, values, static_cast<int>(count));
  };
  for (auto& peer : receives_)
  {
    peer.cursor = 0;
    post_receive(peer);
  }
  for (auto& peer : sends_)
  {
    outgoing.PrepareMPISend(peer.begin, peer.size);
    peer.cursor = 0;
    post_send(peer);
  }

  auto pending = receives_.size() + sends_.size();
  while (pending != 0)
  {
    bool progressed = false;
    for (auto& peer : receives_)
    {
      mpi::Status status;
      if (peer.cursor == peer.size or not mpi::test(peer.request, status))
        continue;
      const auto count = chunk_size(peer);
      cbcd_message::CheckPayloadCount(status.count<double>(), count);
      peer.cursor += count;
      if (peer.cursor < peer.size)
        post_receive(peer);
      else
        --pending;
      progressed = true;
    }
    for (auto& peer : sends_)
    {
      if (peer.cursor == peer.size or not mpi::test(peer.request))
        continue;
      peer.cursor += chunk_size(peer);
      if (peer.cursor < peer.size)
        post_send(peer);
      else
        --pending;
      progressed = true;
    }
    if (not progressed)
      std::this_thread::yield();
  }
  if (bank_.incoming_size != 0)
    incoming.FinishMPIReceive(detail::CBCD_MPIBuffer::ReceiveOffset{incoming_new},
                              bank_.incoming_size);
}

} // namespace opensn
