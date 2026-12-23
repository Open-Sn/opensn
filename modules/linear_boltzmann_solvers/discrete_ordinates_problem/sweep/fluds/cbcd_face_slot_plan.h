// SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#pragma once

#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep/fluds/cbcd_structs.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep/fluds/cbc_slot_planner.h"

namespace opensn
{
class CBC_SPDS;

namespace detail
{

/// One ordinary receive from the launch census, before sorting by peer.
struct CBCDReceiveFace
{
  /// Index of the face among the cell faces of this rank in mesh order.
  std::uint32_t incidence = CBC_NO_FACE;
  /// Launch metadata of the face.
  CBCD_IncomingNonlocalFace launch;
};

/// Face with endpoints in task order and flat incidences in mesh order.
struct CBCDFaceSlotInput
{
  /// Endpoints in task order and the node count.
  CBCOrdinaryFace face{};
  /// Incidence on the upwind cell, or CBC_NO_FACE for a receive.
  std::uint32_t writer_incidence = CBC_NO_FACE;
  /// Incidence on the downwind cell.
  std::uint32_t reader_incidence = CBC_NO_FACE;
  /// Local ID of the downwind cell.
  std::uint32_t reader_cell = CBC_NO_FACE;
  /// Index among the ordinary receives of the downwind cell, or CBC_NO_FACE for a local face.
  std::uint32_t incoming_ordinal = CBC_NO_FACE;
};

/**
 * Storage for one face.
 * CBC_NO_FACE marks an unused offset or chain ID.
 */
struct CBCDFaceSlot
{
  /// Offset of the face's private slot in the local bank in nodes.
  std::uint32_t private_node_offset = CBC_NO_FACE;
  /// Index in received_chains for a used receive and its local faces.
  std::uint32_t received_chain = CBC_NO_FACE;
  /// Whether the writer reads the incoming offset directly from its cell launch.
  bool writer_uses_launch_offset = false;
};

/**
 * Launch operand for one used receive.
 * Its ID is the index in received_chains.
 */
struct CBCDReceivedChain
{
  /// Input index of the received face.
  std::uint32_t head = CBC_NO_FACE;
  /// Index among the ordinary receives of the downwind cell.
  std::uint16_t incoming_ordinal = 0;
};

/// Storage for one ordering on this rank.
struct CBCDFaceSlotPlan
{
  /// Storage of each face in input order.
  std::vector<CBCDFaceSlot> faces;
  /// Each angle set has one address per entry, in this order.
  std::vector<CBCDReceivedChain> received_chains;
  /// Number of face nodes in all private slots.
  std::uint32_t private_nodes = 0;
};

/**
 * Collect ordinary receives and local faces from a device ordering after all cuts.
 * Use the receive indices and cell prefixes from the launch census. The function performs local
 * work only.
 *
 * \param spds Device ordering after local and remote cycle cuts.
 * \param receives Ordinary receive records in launch index order.
 * \param incoming_offsets Ordinary receive prefix offsets, by local cell.
 * \return Owned descriptors with receives first, then local faces in writer task and face order.
 * \throw std::length_error If an index or count exceeds its field.
 */
std::vector<CBCDFaceSlotInput>
CollectCBCDFaceSlotInputs(const CBC_SPDS& spds,
                          std::span<const CBCDReceiveFace> receives,
                          std::span<const std::uint32_t> incoming_offsets);

/**
 * Plan private slots and received chains for ordinary faces.
 * The plan uses a received chain only when it saves a private slot. A local writer at the reader
 * of its received face uses the incoming launch offset directly. Other local faces in the chain
 * use the chain address of their angle set.
 *
 * If all faces have the same width, or if there is no received face, the number of private slots is
 * the minimum. Otherwise each width has its own plan, and the number can exceed the minimum. Then
 * the faces in a private slot have the width of the slot. The function performs local work only.
 *
 * \param num_tasks Number of local tasks in topological order after all cuts.
 * \param inputs Ordinary face descriptors in the order from CollectCBCDFaceSlotInputs.
 * \return An owned plan indexed in input face order.
 * \throw std::invalid_argument If the face descriptors are invalid.
 * \throw std::length_error If a count exceeds its field.
 */
CBCDFaceSlotPlan BuildCBCDFaceSlotPlan(std::uint32_t num_tasks,
                                       std::span<const CBCDFaceSlotInput> inputs);

} // namespace detail
} // namespace opensn
