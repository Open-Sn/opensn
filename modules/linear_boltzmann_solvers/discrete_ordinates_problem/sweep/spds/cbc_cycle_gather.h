// SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#pragma once

#include "mpicpp-lite/mpicpp-lite.h"
#include <cstddef>
#include <cstdint>
#include <span>
#include <vector>

namespace opensn::detail
{

/// Words and their rank ranges. Only the owner receives data and metadata.
struct GatheredCBCCycleWords
{
  /// Concatenated input words in rank order.
  std::vector<std::uint64_t> values;
  /// Number of input words from each rank.
  std::vector<std::uint64_t> counts;
  /// Starting offset of each rank's input words.
  std::vector<std::size_t> offsets;

  /**
   * Return the input words from one rank on the owner.
   *
   * \param rank Sender rank in the gathering communicator.
   * \return Span in the gathered input words.
   */
  std::span<const std::uint64_t> From(int rank) const
  {
    return std::span<const std::uint64_t>(values).subspan(offsets[rank], counts[rank]);
  }
};

/**
 * Gather cycle setup words in rank order.
 *
 * All ranks in comm call this function with the same owner.
 *
 * \param comm Communicator for the gather.
 * \param local Input words from this rank.
 * \param owner Rank that receives the words and their rank ranges.
 * \return Gathered input on the owner and empty storage on other ranks.
 */
GatheredCBCCycleWords GatherCBCCycleWords(const mpicpp_lite::Communicator& comm,
                                          std::vector<std::uint64_t> local,
                                          int owner);

} // namespace opensn::detail
