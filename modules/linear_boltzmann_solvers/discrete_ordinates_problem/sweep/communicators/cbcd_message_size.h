// SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#pragma once

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <span>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace opensn::cbcd_message
{

inline constexpr std::size_t HEADER_WORDS = 1;
inline constexpr auto FACE_INDEX_BITS = std::numeric_limits<std::uint32_t>::digits;
static_assert(2 * FACE_INDEX_BITS == std::numeric_limits<std::uint64_t>::digits);

struct Limits
{
  std::size_t control_words;
  std::size_t payload_values;

  explicit Limits(int message_bytes)
    : control_words(static_cast<std::size_t>(message_bytes) / sizeof(std::uint64_t)),
      payload_values(static_cast<std::size_t>(message_bytes) / sizeof(double))
  {
  }

  std::size_t ChunkCount(std::size_t values) const
  {
    return values / payload_values + (values % payload_values != 0);
  }
};

/// Check the MPI double count before releasing any dependency on this payload chunk.
inline void
CheckPayloadCount(int received, std::size_t expected)
{
  if (not std::cmp_equal(received, expected))
    throw std::runtime_error("CBCD payload chunk: expected " + std::to_string(expected) +
                             " doubles, received " + std::to_string(received));
}

/// Release the packet after the last payload chunk is ready.
inline bool
CompletePayloadChunk(std::size_t* remaining_chunks)
{
  return not remaining_chunks or --*remaining_chunks == 0;
}

struct Packet
{
  std::size_t faces;
  std::size_t values;
};

/// Order nonempty worker spans by increasing payload offset at the top of a heap.
inline constexpr auto LaterPayload = [](const auto& lhs, const auto& rhs)
{ return lhs.front().offset > rhs.front().offset; };

/// Pack one contiguous payload and advance the heap of worker spans. Each span is in increasing
/// offset order. A single oversized face gets its own control and can use several payload chunks.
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
