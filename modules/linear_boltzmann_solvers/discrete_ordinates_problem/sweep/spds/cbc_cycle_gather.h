// SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#pragma once

#include "mpicpp-lite/mpicpp-lite.h"
#include <cstddef>
#include <cstdint>
#include <map>
#include <set>
#include <span>
#include <utility>
#include <vector>

namespace opensn::detail
{

/// One packet per participating rank, in rank order.
using CBCPackets = std::map<int, std::vector<std::uint64_t>>;

/**
 * Send one packet per active owner and return packets keyed by sender.
 * All ranks use the same ordering owners and a communicator reserved for setup.
 * A rank without outgoing data passes an empty map. Each packet must fit an MPI count.
 */
CBCPackets GatherCBCCycleWords(const mpicpp_lite::Communicator& comm,
                               const CBCPackets& packets,
                               std::span<const int> owners);

// Directed edges between ranks, each from the sending rank to the receiving rank.
using RankEdges = std::set<std::pair<int, int>>;

/**
 * Find the ranks that each rank shares a cycle with, for the rank graph of one sweep ordering.
 *
 * \param outgoing Edges reported by the sending ranks.
 * \param incoming Edges reported by the receiving ranks. Must equal `outgoing`.
 * \return For each rank on a cycle, its neighbors in the same strongly connected component.
 * \throw std::logic_error If the sending and receiving ranks report different edges.
 */
std::map<int, std::set<int>> FindCyclicRankNeighbors(const RankEdges& outgoing,
                                                     const RankEdges& incoming);

} // namespace opensn::detail
