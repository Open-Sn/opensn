// SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#pragma once

#include "framework/mpi/sweep_communicator.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep/fluds/cbcd_fluds.h"

namespace opensn
{

/**
 * Exchange of the remote lagged flux of one groupset.
 * The bank and communicator must outlive this object.
 */
class CBCD_LaggedExchange
{
public:
  /**
   * Exchange over the given communicator and bank.
   *
   * \param communicator Sweep communicator borrowed for the lifetime of this object.
   * \param groupset Groupset index used to obtain the MPI tag.
   * \param message_bytes Message size limit in bytes. It must be the same on all ranks.
   * \param bank Lagged remote flux borrowed for the lifetime of this object.
   * \throw std::invalid_argument If the limit cannot hold one double.
   */
  CBCD_LaggedExchange(const SweepCommunicator& communicator,
                      int groupset,
                      int message_bytes,
                      CBCD_LaggedRemoteBank& bank);

  /**
   * Send NEW lagged flux to the downstream peers and receive NEW from the upstream peers.
   *
   * Finish ordinary sweep sends and receives before calling this function.
   *
   * \throw std::runtime_error If a received message has the wrong length.
   */
  void Exchange();

private:
  /// Communicator used by the lagged exchange.
  const SweepCommunicator& communicator_;
  /// MPI tag for lagged flux messages.
  const mpi::Tag tag_;
  /// Maximum number of flux values per MPI message.
  const std::size_t limit_;
  /// Device and host storage for lagged remote angular flux.
  CBCD_LaggedRemoteBank& bank_;
};

} // namespace opensn
