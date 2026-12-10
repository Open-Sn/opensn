// SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#pragma once

#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep/fluds/cbcd_structs.h"
#include <bit>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <stdexcept>
#include <utility>

namespace opensn::cbcd_rows
{

using Word = std::uint64_t;
enum class FaceKind : Word
{
  LOCAL = 0,
  ROOTED = 1,
  WIRE = 2,
  BOUNDARY = 3
};

inline constexpr auto word_bits = std::numeric_limits<Word>::digits;
inline constexpr auto node_bits = std::numeric_limits<std::uint16_t>::digits;
inline constexpr auto nodes_per_word = word_bits / node_bits;
inline constexpr Word node_mask = std::numeric_limits<std::uint16_t>::max();
inline constexpr Word outgoing_bit = Word{1} << (word_bits - 1);
inline constexpr auto kind_shift = word_bits - 3;
inline constexpr Word value_mask = (Word{1} << kind_shift) - 1;
inline constexpr auto chain_bits = std::numeric_limits<std::uint32_t>::digits;
inline constexpr Word head_bit = Word{1} << (kind_shift - 1);
inline constexpr Word same_cell_bit = Word{1} << chain_bits;
static_assert(node_bits + chain_bits < kind_shift - 1);
inline constexpr Word parallel = std::numeric_limits<Word>::max();

/// Borrow the face row of a local cell.
constexpr const Word*
Cell(const Word* table, std::uint32_t cell) noexcept
{
  return table + table[cell];
}

constexpr std::size_t
PermutationWords(std::size_t num_nodes) noexcept
{
  return num_nodes / nodes_per_word + (num_nodes % nodes_per_word != 0);
}

/// The outgoing entry holds an offset and a stride for a face with multiple nodes.
constexpr std::size_t
BoundaryOutputWords(std::size_t num_nodes) noexcept
{
  return 1 + (num_nodes > 1);
}

/// Store a local node base, a chain number, a launch face number, or a boundary face number.
constexpr Word
Face(FaceKind kind, Word value, bool outgoing)
{
  if (value > value_mask)
    throw std::length_error("Device CBC: a face address exceeds its 61-bit range.");
  const Word face = (static_cast<Word>(kind) << kind_shift) | value | (outgoing ? outgoing_bit : 0);
  if (face == parallel)
    throw std::length_error("Device CBC: a face address uses the parallel face value.");
  return face;
}

/// Mark the incoming launch entry that supplies the address of a chain.
constexpr Word
IncomingHead(std::uint32_t chain, std::uint16_t ordinal)
{
  return Face(FaceKind::WIRE, head_bit | (Word{chain} << node_bits) | ordinal, false);
}

/// Use an incoming launch entry for a writer in the head's cell.
constexpr Word
SameCellWriter(std::uint16_t ordinal)
{
  return Face(FaceKind::WIRE, same_cell_bit | ordinal, true);
}

/// Add one node position to an initially zero permutation table.
constexpr void
PackPermutation(Word* packed, std::size_t node, std::int64_t position)
{
  if (position < 0 or std::cmp_greater(position, node_mask))
    throw std::length_error("Device CBC: a face node position exceeds its 16-bit range.");
  packed[node / nodes_per_word] |= static_cast<Word>(position)
                                   << (node % nodes_per_word * node_bits);
}

template <bool outgoing>
constexpr bool
MatchesDirection(Word face) noexcept
{
  return face != parallel and ((face & outgoing_bit) != 0) == outgoing;
}

/// Borrow the flux address of the first node and the stride between nodes.
struct ResolvedFace
{
  double* address = nullptr;
  Word stride = 0;
};

/// Resolve the address of a face that has the selected direction.
template <bool outgoing>
constexpr ResolvedFace
Resolve(Word face,
        const CBCD_FLUDSPointerSet& fluds,
        std::uint32_t num_face_nodes,
        unsigned int component,
        unsigned int group,
        double* chain_addresses,
        double* boundary,
        bool source_active) noexcept
{
  const auto value = face & value_mask;
  const auto kind = static_cast<FaceKind>((outgoing ? face ^ outgoing_bit : face) >> kind_shift);
  if (kind == FaceKind::BOUNDARY)
  {
    using Address = CBCD_BoundaryFaceAddress;
    if constexpr (outgoing)
    {
      const auto* faces = fluds.outgoing_boundary_map;
      if (faces == nullptr or faces[value] == CBCD_NONREFLECTING_OUTPUT)
        return {};
      const auto stride = num_face_nodes > 1 ? faces[value + 1] : 0;
      return {boundary + (faces[value] + component), stride};
    }
    else
    {
      const auto& entry = fluds.incoming_boundary_map[value];
      const auto flags = entry.stride_and_flags;
      if (not(flags & Address::reflecting) and not source_active)
        return {boundary + group, 0};
      const auto index = (flags & ~Address::stride_mask) ? component : group;
      return {boundary + (entry.offset + index), flags & Address::stride_mask};
    }
  }
  const auto stride = fluds.stride_size;
  if (kind == FaceKind::LOCAL)
    return {fluds.local_psi + (value * stride + component), stride};
  if (kind == FaceKind::ROOTED)
    return {fluds.nonlocal_incoming_psi + (std::bit_cast<Word>(chain_addresses[value]) + component),
            stride};
  if constexpr (outgoing)
  {
    const auto incoming = (value & same_cell_bit) != 0;
    const auto* offsets =
      incoming ? fluds.incoming_payload_offsets : fluds.outgoing_payload_offsets;
    auto* bank = incoming ? fluds.nonlocal_incoming_psi : fluds.nonlocal_outgoing_psi;
    return {bank + (offsets[static_cast<std::uint16_t>(value)] + component), stride};
  }
  else
  {
    const auto offset = fluds.incoming_payload_offsets[static_cast<std::uint16_t>(value)];
    // Later batches read this address after the head batch completes.
    if (component == 0 and (value & head_bit))
      chain_addresses[static_cast<std::uint32_t>(value >> node_bits)] =
        std::bit_cast<double>(offset);
    return {fluds.nonlocal_incoming_psi + (offset + component), stride};
  }
}

constexpr double*
Node(const ResolvedFace& face, Word node) noexcept
{
  return face.address + node * face.stride;
}

} // namespace opensn::cbcd_rows
