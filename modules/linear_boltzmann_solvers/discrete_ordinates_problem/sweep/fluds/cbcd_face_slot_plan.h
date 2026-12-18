// SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#pragma once

#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep/fluds/cbcd_structs.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep/fluds/fluds_common_data.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep/fluds/cbc_slot_planner.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep/spds/spds.h"

namespace opensn
{
class CBC_SPDS;

namespace detail
{

/// Check the local neighbor incidences and node permutations once per mesh.
void ValidateCBCDFaceSlotTopology(const Mesh& grid,
                                  std::span<const CellFaceNodalMapping> mappings,
                                  const SPDSFaceNeighborInfoVec& neighbors);

/// One ordinary receive from the launch census, before sorting by peer.
struct CBCDReceiveFace
{
  std::uint32_t incidence = CBC_NO_FACE;
  CBCD_IncomingNonlocalFace launch;
};

/// Face with endpoints in task order and flat incidences in mesh order.
struct CBCDFaceSlotInput
{
  CBCOrdinaryFace face{};
  std::uint32_t writer_incidence = CBC_NO_FACE;
  std::uint32_t reader_incidence = CBC_NO_FACE;
  std::uint32_t reader_cell = CBC_NO_FACE;
  std::uint32_t incoming_ordinal = CBC_NO_FACE;
};

/**
 * Storage for one face.
 * CBC_NO_FACE marks an unused offset or chain ID.
 */
struct CBCDFaceSlot
{
  std::uint32_t private_node_offset = CBC_NO_FACE;
  /// Index in received_chains for a used receive and its local faces.
  std::uint32_t received_chain = CBC_NO_FACE;
  /// The writer reads the incoming offset directly from its cell launch.
  bool writer_uses_launch_offset = false;
};

/**
 * Launch operand for one used receive.
 * Its ID is the index in received_chains.
 */
struct CBCDReceivedChain
{
  std::uint32_t head = CBC_NO_FACE;
  std::uint16_t incoming_ordinal = 0;
};

/// Storage for one ordering on this rank.
struct CBCDFaceSlotPlan
{
  std::vector<CBCDFaceSlot> faces;
  /// Each angle set has one address per entry, in this order.
  std::vector<CBCDReceivedChain> received_chains;
  std::uint32_t private_nodes = 0;
};

/**
 * Collect ordinary receives and local faces from a device ordering after all cuts.
 * Use the receive indices and cell prefixes from the launch census.
 *
 * \param spds Device ordering after local and remote cycle cuts.
 * \param receives Ordinary receive records in launch index order.
 * \param incoming_offsets Ordinary receive prefix offsets, by local cell.
 * \return Owned descriptors with receives first, then local faces in writer task and face order.
 * \throw std::logic_error If the census or adjacent face data disagree.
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
 * the faces in a private slot have the width of the slot.
 *
 * \param num_tasks Number of local tasks in topological order after all cuts.
 * \param inputs Ordinary face descriptors in the order from CollectCBCDFaceSlotInputs.
 * \return An owned plan indexed in input face order.
 * \throw std::logic_error If the face descriptors are invalid.
 * \throw std::length_error If a count exceeds its field.
 *
 * Both functions perform local work only. Use the collective sweep setup guard at the caller.
 */
CBCDFaceSlotPlan BuildCBCDFaceSlotPlan(std::uint32_t num_tasks,
                                       std::span<const CBCDFaceSlotInput> inputs);

} // namespace detail
} // namespace opensn
