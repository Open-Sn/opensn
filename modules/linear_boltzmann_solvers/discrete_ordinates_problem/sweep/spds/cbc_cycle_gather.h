// SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#pragma once

#include "mpicpp-lite/mpicpp-lite.h"
#include <cstddef>
#include <cstdint>
#include <map>
#include <span>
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

} // namespace opensn::detail
