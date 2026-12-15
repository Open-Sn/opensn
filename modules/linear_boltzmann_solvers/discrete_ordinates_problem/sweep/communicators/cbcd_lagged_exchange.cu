// SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep/communicators/cbcd_lagged_exchange.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep/communicators/cbcd_message_size.h"
#include <algorithm>
#include <vector>

namespace opensn
{

CBCD_LaggedExchange::CBCD_LaggedExchange(const SweepCommunicator& communicator,
                                         int groupset,
                                         int message_bytes,
                                         CBCD_LaggedRemoteBank& bank)
  : communicator_(communicator),
    tag_(communicator.BuildMessageTag(groupset, 0, 3, 2)),
    limit_(cbcd_message::Limits(message_bytes).payload_values),
    bank_(bank)
{
}

void
CBCD_LaggedExchange::Exchange()
{
  auto& incoming = *bank_.incoming;
  auto& outgoing = *bank_.outgoing;
  const auto& comm = communicator_.GetCommunicator();
  const auto incoming_new = bank_.incoming_begin + bank_.incoming_size;
  // Both ranks post the chunks in the same order, so one tag is enough.
  const auto ForEachChunk = [&](const CBCD_LaggedRemoteBank::Range& range, const auto& post)
  {
    const auto rank = communicator_.GetPeerRank(range.peer);
    for (std::size_t offset = 0; offset < range.size; offset += limit_)
      post(rank, range.begin + offset, static_cast<int>(std::min(limit_, range.size - offset)));
  };

  std::vector<mpi::Request> receives;
  std::vector<int> receive_counts;
  for (const auto& range : bank_.receives)
    ForEachChunk(range,
                 [&](int rank, std::size_t begin, int count)
                 {
                   double* values = incoming.GetMPITail(incoming_new + begin);
                   receives.push_back(comm.irecv(rank, tag_, values, count));
                   receive_counts.push_back(count);
                 });
  std::vector<mpi::Request> sends;
  for (const auto& range : bank_.sends)
  {
    outgoing.MPIBuffer().PrepareSend(outgoing.GetData(), range.begin, range.size);
    ForEachChunk(range,
                 [&](int rank, std::size_t begin, int count)
                 {
                   const double* values = outgoing.GetMPITail(begin);
                   sends.push_back(comm.isend(rank, tag_, values, count));
                 });
  }

  for (std::size_t i = 0; i < receives.size(); ++i)
    cbcd_message::CheckPayloadCount(mpi::wait(receives[i]).count<double>(), receive_counts[i]);
  mpi::wait_all(sends);
  if (bank_.incoming_size != 0)
    incoming.MPIBuffer().FinishReceive(incoming.GetData(), incoming_new, bank_.incoming_size);
}

} // namespace opensn
