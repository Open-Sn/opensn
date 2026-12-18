// SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep/communicators/cbcd_lagged_exchange.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep/communicators/cbcd_message_size.h"
#include <algorithm>
#include <cassert>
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
  const auto Setup = [&](const auto& ranges, auto& peers)
  {
    peers.reserve(ranges.size());
    for (const auto& range : ranges)
    {
      assert(range.size > 0);
      peers.push_back({communicator.GetPeerRank(range.peer), range.begin, range.size, 0, {}});
    }
  };
  Setup(bank_.receives, receives_);
  Setup(bank_.sends, sends_);
}

void
CBCD_LaggedExchange::Exchange()
{
  auto& incoming = *bank_.incoming;
  auto& outgoing = *bank_.outgoing;
  const auto incoming_new = bank_.incoming_begin + bank_.incoming_size;
  const auto ChunkSize = [&](const Peer& peer)
  { return std::min(limit_, peer.size - peer.cursor); };
  const auto PostReceive = [&](Peer& peer)
  {
    double* values = incoming.GetMPITail(incoming_new + peer.begin + peer.cursor);
    peer.request = comm_.irecv(peer.rank, tag_, values, static_cast<int>(ChunkSize(peer)));
  };
  const auto PostSend = [&](Peer& peer)
  {
    const auto count = ChunkSize(peer);
    const auto offset = peer.begin + peer.cursor;
    const double* values = outgoing.GetMPITail(offset);
    peer.request = comm_.isend(peer.rank, tag_, values, static_cast<int>(count));
  };
  for (auto& peer : receives_)
  {
    peer.cursor = 0;
    PostReceive(peer);
  }
  for (auto& peer : sends_)
  {
    outgoing.MPIBuffer().PrepareSend(outgoing.GetData(), peer.begin, peer.size);
    peer.cursor = 0;
    PostSend(peer);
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
      const auto count = ChunkSize(peer);
      cbcd_message::CheckPayloadCount(status.count<double>(), count);
      peer.cursor += count;
      if (peer.cursor < peer.size)
        PostReceive(peer);
      else
        --pending;
      progressed = true;
    }
    for (auto& peer : sends_)
    {
      if (peer.cursor == peer.size or not mpi::test(peer.request))
        continue;
      peer.cursor += ChunkSize(peer);
      if (peer.cursor < peer.size)
        PostSend(peer);
      else
        --pending;
      progressed = true;
    }
    if (not progressed)
      std::this_thread::yield();
  }
  if (bank_.incoming_size != 0)
    incoming.MPIBuffer().FinishReceive(incoming.GetData(), incoming_new, bank_.incoming_size);
}

} // namespace opensn
