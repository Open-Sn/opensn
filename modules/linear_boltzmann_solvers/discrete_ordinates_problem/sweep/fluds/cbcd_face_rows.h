// SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#pragma once

#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep/fluds/cbcd_structs.h"
#include "framework/utils/error.h"
#include <bit>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <span>
#include <stdexcept>
#include <string>

namespace opensn::cbcd_rows
{

using Word = std::uint64_t;
/// Source or destination kind encoded in a face row.
enum class FaceKind : Word
{
  LOCAL = 0,            ///< Private slot in the local bank.
  RECEIVED_CHAIN = 1,   ///< Slot of a received face, addressed through its chain.
  RECEIVED_OR_SENT = 2, ///< Nonlocal face addressed through the launch metadata.
  BOUNDARY = 3          ///< Boundary face.
};

/// Number of bits in a packed row word.
inline constexpr auto word_bits = std::numeric_limits<Word>::digits;
/// Number of bits for the face number within a cell launch, below the chain index.
inline constexpr auto node_bits = std::numeric_limits<std::uint16_t>::digits;
/// Number of bits in one packed node position.
inline constexpr unsigned int position_bits = 4;
/// Mask for one position in a packed word.
inline constexpr Word position_mask = (Word{1} << position_bits) - 1;
/// Number of complete positions in one packed word.
inline constexpr unsigned int positions_per_word = word_bits / position_bits;
static_assert(positions_per_word - 1 <= position_mask);
/// Flag for an outgoing face.
inline constexpr Word outgoing_bit = Word{1} << (word_bits - 1);
/// Bit offset of the encoded face kind.
inline constexpr auto kind_shift = word_bits - 3;
/// Mask for the value below the face kind.
inline constexpr Word value_mask = (Word{1} << kind_shift) - 1;
/// Number of bits reserved for a chain index.
inline constexpr auto chain_bits = std::numeric_limits<std::uint32_t>::digits;
/// Flag for an incoming launch entry that supplies the address of a chain.
inline constexpr Word head_bit = Word{1} << (kind_shift - 1);
/// Flag for an outgoing face that writes to a received range of its own cell.
inline constexpr Word same_cell_bit = Word{1} << chain_bits;
static_assert(node_bits + chain_bits < kind_shift - 1);
/// Sentinel word for a face parallel to the sweep direction.
inline constexpr Word parallel = std::numeric_limits<Word>::max();

/**
 * Pack a neighbor's node positions, or the identity on a boundary face.
 * \param nodes Number of face nodes. Must be between 1 and positions_per_word.
 * \param neighbor Whether the face has a neighbor cell.
 * \param positions Position of each face node on the neighbor's face. Unused on a boundary face.
 * \param cell Cell ID for the error message.
 * \param face Face index for the error message.
 * \return Packed positions, with node 0 in the lowest bits.
 * \throw std::logic_error If the node count is invalid or the positions are not a permutation.
 */
inline Word
PackFacePermutation(std::size_t nodes,
                    bool neighbor,
                    std::span<const short> positions,
                    std::uint64_t cell,
                    std::size_t face)
{
  OpenSnLogicalErrorIf(nodes == 0 or nodes > positions_per_word or
                         (neighbor and positions.size() != nodes),
                       "Device CBC: invalid face node count on cell " + std::to_string(cell) +
                         ", face " + std::to_string(face) + ".");

  Word permutation = 0;
  Word seen = 0;
  for (std::size_t node = 0; node < nodes; ++node)
  {
    const auto position = neighbor ? static_cast<Word>(positions[node]) : node;
    OpenSnLogicalErrorIf(position >= nodes or (seen & (Word{1} << position)) != 0,
                         "Device CBC: invalid or repeated face node position on cell " +
                           std::to_string(cell) + ", face " + std::to_string(face) + ".");
    seen |= Word{1} << position;
    permutation |= position << (node * position_bits);
  }
  return permutation;
}

/**
 * Count the words of a face in the outgoing boundary map.
 * The entry holds an offset, and a stride for a face with multiple nodes.
 * \param num_nodes Number of face nodes.
 * \return Number of 64-bit words.
 */
constexpr std::size_t
BoundaryOutputWords(std::size_t num_nodes) noexcept
{
  return 1 + (num_nodes > 1);
}

/**
 * Encode a face word.
 * \param kind Source or destination kind.
 * \param value Local node base, chain number, launch face number, or boundary map index.
 * \param outgoing Whether the face is outgoing.
 * \return Encoded face word.
 * \throw std::length_error If the value does not fit its field.
 */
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

/**
 * Encode the incoming launch entry that supplies the address of a chain.
 * \param chain Chain index in the received chains of the face-slot plan.
 * \param ordinal Index of the face among the cell's incoming nonlocal faces.
 * \return Encoded incoming face word.
 */
constexpr Word
IncomingHead(std::uint32_t chain, std::uint16_t ordinal)
{
  return Face(FaceKind::RECEIVED_OR_SENT, head_bit | (Word{chain} << node_bits) | ordinal, false);
}

/**
 * Encode an outgoing face that writes to a received range of its own cell.
 * \param ordinal Index of the received face among the cell's incoming nonlocal faces.
 * \return Encoded outgoing face word.
 */
constexpr Word
SameCellWriter(std::uint16_t ordinal)
{
  return Face(FaceKind::RECEIVED_OR_SENT, same_cell_bit | ordinal, true);
}

/**
 * Select the node permutation of an incoming face.
 * Local slots use upwind node order.
 * Wire payloads already have downwind node order.
 * \param face Encoded incoming face word.
 * \param permutation Packed node positions on the neighbor's face.
 * \return The identity for a received payload, and `permutation` otherwise.
 */
constexpr Word
IncomingPermutation(Word face, Word permutation) noexcept
{
  constexpr Word identity = []
  {
    Word word = 0;
    for (Word i = 0; i < positions_per_word; ++i)
      word |= i << (i * position_bits);
    return word;
  }();
  return static_cast<FaceKind>(face >> kind_shift) == FaceKind::RECEIVED_OR_SENT ? identity
                                                                                 : permutation;
}

/**
 * Check the direction encoded in the face word.
 * \tparam outgoing Select outgoing faces when true and incoming faces otherwise.
 * \param face Encoded face word.
 * \return True if the face is nonparallel and has the selected direction.
 */
template <bool outgoing>
constexpr bool
MatchesDirection(Word face) noexcept
{
  return face != parallel and ((face & outgoing_bit) != 0) == outgoing;
}

/// Borrowed flux address of a face with the stride between its nodes.
struct ResolvedFace
{
  /// Device address of the first node's value, or null for an outgoing face without storage.
  double* address = nullptr;
  /// Number of doubles between consecutive nodes.
  Word stride = 0;
};

/**
 * Resolve the address of a face that has the selected direction.
 * For the first component of a chain head, the function also stores the chain address.
 * \tparam outgoing Whether the face is outgoing.
 * \param face Encoded face word.
 * \param fluds Device views with the payload offsets of the cell.
 * \param num_face_nodes Number of face nodes.
 * \param component Index of the angle and group within the stride.
 * \param group Group index in the groupset.
 * \param chain_addresses Chain addresses of the angle set.
 * \param boundary Boundary flux bank of the groupset.
 * \param source_active Whether the sweep applies the boundary sources.
 * \return Flux address and node stride. The address is null for a nonreflecting outgoing face.
 */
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
  if (kind == FaceKind::RECEIVED_CHAIN)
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

/**
 * Get the flux address for a node in the resolved face's storage order.
 * \param face Resolved address and node stride.
 * \param node Node index in the resolved storage order.
 * \return Borrowed device address of the node's first value.
 */
constexpr double*
Node(const ResolvedFace& face, Word node) noexcept
{
  return face.address + node * face.stride;
}

} // namespace opensn::cbcd_rows
