// SPDX-FileCopyrightText: 2024 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#pragma once

#include <cstddef>
#include <cstdint>
#include <span>
#include <vector>

namespace opensn
{

class CBC_SPDS;
class FLUDSCommonData;

namespace detail
{

/// One cut face in the CBC delayed angular flux layout.
struct CBCLaggedFace
{
  /// Global ID of the upwind cell.
  std::uint64_t producer = 0;
  /// Global ID of the downwind cell.
  std::uint64_t consumer = 0;
  /// Face index in the upwind cell.
  unsigned int producer_face = 0;
  /// Face index in the downwind cell.
  unsigned int consumer_face = 0;
  /// Rank-local ID of the cell that supplies the face index.
  std::uint32_t cell = 0;
  /// Face index in the rank-local cell.
  unsigned int face = 0;
  /// Peer rank for a nonlocal cut face.
  int peer = -1;
  /// Number of nodes on the face.
  std::size_t nodes = 0;
  /// Index of the nonlocal peer in its peer list.
  std::size_t peer_index = 0;
  /// Face offset in nodes within the local bank or peer buffer.
  std::size_t node_offset = 0;
};

/// Rank and buffer size for one nonlocal peer.
struct CBCLaggedPeer
{
  /// Peer rank.
  int rank;
  /// Total number of face nodes for this peer.
  std::size_t nodes;
};

/// CBC layout for lagged angular flux on cut faces.
struct CBCLaggedLayout
{
  /// Local cut faces in delayed flux storage order.
  std::vector<CBCLaggedFace> local;
  /// Incoming nonlocal cut faces in receive order.
  std::vector<CBCLaggedFace> incoming;
  /// Outgoing nonlocal cut faces in send order.
  std::vector<CBCLaggedFace> outgoing;
  /// Source ranks and sizes of their receive buffers.
  std::vector<CBCLaggedPeer> sources;
  /// Destination ranks and sizes of their send buffers.
  std::vector<CBCLaggedPeer> destinations;
  /// Total number of face nodes in the local bank.
  std::size_t local_nodes = 0;
};

/**
 * Build the delayed face layout from the CBC cuts.
 *
 * \param spds CBC sweep ordering with the local and nonlocal cuts.
 * \param common FLUDS face and mesh data.
 * \return Cut faces, peer sizes, and offsets in face nodes.
 * \throw std::logic_error If paired face indices, node counts, or vertex IDs disagree.
 * \throw std::length_error If an accumulated face node count exceeds its storage range.
 */
CBCLaggedLayout BuildCBCLaggedLayout(const CBC_SPDS& spds, const FLUDSCommonData& common);

/**
 * Hash the delayed angular flux layout in restart order.
 *
 * \param spds CBC sweep ordering for the layout.
 * \param layout Delayed face layout.
 * \param angles Number of directions in the angle set.
 * \param groups Number of groups in the groupset.
 * \return Fingerprint of the layout and face vertex order.
 */
std::uint64_t HashCBCLaggedLayout(const CBC_SPDS& spds,
                                  const CBCLaggedLayout& layout,
                                  std::size_t angles,
                                  std::size_t groups);

/**
 * Find an earlier ordering with the opposite orientation on every cell face.
 * Parallel faces must stay parallel. Equal orientation hashes select the candidates. A complete
 * comparison confirms each match.
 *
 * \param orderings Orderings on the same grid.
 * \return For each ordering, the index of an earlier ordering that is not itself a match, or
 * the index of the ordering.
 */
std::vector<std::size_t> FindCBCReversedOrderings(std::span<const CBC_SPDS* const> orderings);

} // namespace detail

} // namespace opensn
