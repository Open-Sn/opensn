// SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#pragma once

#include "framework/utils/error.h"
#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <span>
#include <stdexcept>
#include <string>
#include <vector>

namespace opensn::cbcd_message
{

/// Number of words used by the packet header.
inline constexpr std::size_t HEADER_WORDS = 1;
/// Bit width of a face index in the packet format.
inline constexpr auto FACE_INDEX_BITS = std::numeric_limits<std::uint32_t>::digits;
static_assert(2 * FACE_INDEX_BITS == std::numeric_limits<std::uint64_t>::digits);

/// Size limits used to pack and send CBCD messages.
struct Limits
{
  /// Maximum number of control words in one message.
  std::size_t control_words;
  /// Maximum number of double values in one payload message.
  std::size_t payload_values;

  /**
   * Packet limits for a given maximum MPI message size.
   * \param message_bytes Message size limit in bytes.
   * \throw std::invalid_argument If the limit cannot hold one double.
   */
  explicit Limits(int message_bytes)
  {
    constexpr int value_bytes = sizeof(double);
    OpenSnInvalidArgumentIf(message_bytes < value_bytes,
                            "The CBCD message limit must hold at least one double");
    control_words = static_cast<std::size_t>(message_bytes) / sizeof(std::uint64_t);
    payload_values = static_cast<std::size_t>(message_bytes) / sizeof(double);
  }

  /**
   * Count the messages needed to send a payload.
   * \param values Number of doubles in the payload.
   * \return Number of payload messages, including a partial final message.
   */
  std::size_t ChunkCount(std::size_t values) const
  {
    return values / payload_values + (values % payload_values != 0);
  }
};

/**
 * Check the MPI double count before releasing any dependency on this payload chunk.
 *
 * \param received Number of doubles that MPI reports.
 * \param expected Number of doubles in the posted receive.
 * \throw std::runtime_error If the counts differ.
 */
inline void
CheckPayloadCount(int received, std::size_t expected)
{
  const auto count = static_cast<std::size_t>(received);
  if (received < 0 or count != expected)
    throw std::runtime_error("CBCD payload chunk: expected " + std::to_string(expected) +
                             " doubles, received " + std::to_string(received));
}

/**
 * Record the arrival of one payload chunk.
 *
 * \param remaining_chunks Counter of missing chunks, or null for a payload of one message.
 * \return True if the payload is complete.
 */
inline bool
CompletePayloadChunk(std::size_t* remaining_chunks)
{
  return not remaining_chunks or --*remaining_chunks == 0;
}

/// Face and value counts of one packet.
struct Packet
{
  /// Number of faces described by the packet.
  std::size_t faces;
  /// Number of flux values in the packet payload.
  std::size_t values;
};

/// Heap comparison that puts the nonempty worker span with the lowest payload offset on top.
inline constexpr auto LaterPayload = [](const auto& lhs, const auto& rhs)
{ return lhs.front().offset > rhs.front().offset; };

/**
 * Pack one contiguous payload and advance the heap of worker spans.
 * Each span is in increasing offset order. A single oversized face gets its own control and can use
 * several payload chunks.
 *
 * \tparam Face Face record with an angle-set index, destination face index, offset, and value
 * count.
 * \param spans Nonempty worker spans in LaterPayload heap order. The function removes the packed
 * faces and keeps the heap order.
 * \param limits Message size limits.
 * \param control Storage for the control words. It receives the payload length and one word for
 * each packed face.
 * \return Number of packed faces and values.
 */
template <class Face>
Packet
Pack(std::vector<std::span<const Face>>& spans, const Limits& limits, std::uint64_t* control)
{
  const auto offset = spans.front().front().offset;
  const auto max_faces = limits.control_words - HEADER_WORDS;
  Packet packet{};
  while (not spans.empty())
  {
    // Consecutive offsets in one worker's reservation have no intervening record on another worker.
    std::pop_heap(spans.begin(), spans.end(), LaterPayload);
    auto& faces = spans.back();
    std::size_t used = 0;
    for (const auto& face : faces.first(std::min(faces.size(), max_faces - packet.faces)))
    {
      if (face.offset != offset + packet.values or
          (packet.faces != 0 and face.num_values > limits.payload_values - packet.values))
        break;
      control[++packet.faces] =
        (std::uint64_t{face.angle_set_id} << FACE_INDEX_BITS) | face.destination_face_index;
      packet.values += face.num_values;
      ++used;
      if (packet.values >= limits.payload_values)
        break;
    }
    faces = faces.subspan(used);
    if (faces.empty())
      spans.pop_back();
    else
      std::push_heap(spans.begin(), spans.end(), LaterPayload);
    if (used == 0 or packet.faces == max_faces or packet.values >= limits.payload_values)
      break;
  }
  control[0] = packet.values;
  return packet;
}

} // namespace opensn::cbcd_message
