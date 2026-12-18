// SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#pragma once

#include "framework/mpi/sweep_communicator.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep/fluds/cbcd_fluds.h"
#include <vector>

namespace opensn
{

/**
 * Exchange remote lagged flux.
 * The bank and communicator must outlive this object.
 */
class CBCD_LaggedExchange
{
public:
  /// Use the same `message_bytes` limit on all ranks.
  CBCD_LaggedExchange(const SweepCommunicator& communicator,
                      int groupset,
                      int message_bytes,
                      CBCD_LaggedRemoteBank& bank);

  /// Finish ordinary sweep sends and receives before calling this function.
  void Exchange();

private:
  /// Lagged flux range exchanged with one MPI rank.
  struct Peer
  {
    int rank = -1;
    std::size_t begin = 0;
    std::size_t size = 0;
    /// Next value offset in doubles from the start of the peer's range.
    std::size_t cursor = 0;
    mpi::Request request;
  };

  /// Communicator used by the lagged exchange.
  const mpi::Communicator& comm_;
  /// MPI tag for lagged flux messages.
  const mpi::Tag tag_;
  /// Maximum number of flux values per MPI message.
  const std::size_t limit_;
  /// Device and host storage for lagged remote angular flux.
  CBCD_LaggedRemoteBank& bank_;
  /// Lagged receive ranges by peer.
  std::vector<Peer> receives_;
  /// Lagged send ranges by peer.
  std::vector<Peer> sends_;
};

} // namespace opensn
