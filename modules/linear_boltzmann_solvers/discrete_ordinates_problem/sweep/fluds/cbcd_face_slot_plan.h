// SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#pragma once

#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep/fluds/cbcd_structs.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep/fluds/fluds_common_data.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep/fluds/cbc_slot_planner.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep/spds/spds.h"
#include <optional>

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
  std::uint32_t local_node_offset = CBC_NO_FACE;
};

/// Storage for one face. CBC_NO_FACE marks an unused offset or chain ID.
struct CBCDFaceSlot
{
  /// First face and previous face in the chain, by input face ID.
  std::uint32_t head = CBC_NO_FACE;
  std::uint32_t predecessor = CBC_NO_FACE;
  std::uint32_t private_node_offset = CBC_NO_FACE;
  /// Index in received_chains for a used receive and its local faces.
  std::uint32_t received_chain = CBC_NO_FACE;
  /// The writer reads the incoming offset directly from its cell launch.
  bool writer_uses_launch_offset = false;
};

/// Launch operand for one used receive. Its ID is the index in received_chains.
struct CBCDReceivedChain
{
  std::uint32_t head = CBC_NO_FACE;
  std::uint32_t cell = CBC_NO_FACE;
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
 * \param mappings Face permutations, by local cell and face index.
 * \param receives Ordinary receive records in launch index order.
 * \param incoming_offsets Ordinary receive prefix offsets, by local cell.
 * \param checked_neighbors Validated mesh topology. If present, reuse its face incidences.
 * \return Owned descriptors with receives first, then local faces in writer task and face order.
 * \throw std::logic_error If the census or adjacent face data disagree.
 * \throw std::length_error If an index or count exceeds its field.
 */
std::vector<CBCDFaceSlotInput>
CollectCBCDFaceSlotInputs(const CBC_SPDS& spds,
                          std::span<const CellFaceNodalMapping> mappings,
                          std::span<const CBCDReceiveFace> receives,
                          std::span<const std::uint32_t> incoming_offsets,
                          const SPDSFaceNeighborInfoVec* checked_neighbors = nullptr);

/// Assign ordinary local face slots with the shared weak planner.
std::uint32_t BuildCBCDFacePrivateSlots(std::uint32_t num_tasks,
                                        std::span<CBCDFaceSlotInput> inputs);

/// Check whether all ordinary faces have the same node count.
bool CBCDHasUniformFaceWidth(std::span<const CBCDFaceSlotInput> inputs);

/**
 * Use a received chain when it reduces the private capacity.
 * For equal widths, compute the weak matching with received heads.
 * For mixed widths, pair complete old slots with fitting receives.
 * A local writer at its received head's reader uses the incoming launch offset directly.
 * Other local faces in the chain use its angle set's chain address.
 * With mixed widths, the other local faces keep their order in the old private slots.
 *
 * For mixed widths the private slots must come from the sweep plan. That plan must already ensure
 * that each face in a slot is read before the next one is written. This function checks field
 * ranges and slot shapes. It does not check these dependency paths again.
 *
 * \param num_tasks Number of local tasks in topological order after all cuts.
 * \param inputs Ordinary face descriptors in the order from CollectCBCDFaceSlotInputs.
 * \param local_nodes Current private capacity in face nodes.
 * \return An owned plan indexed in input face order.
 * \throw std::logic_error If the face descriptors or private slots are invalid.
 * \throw std::length_error If a count exceeds its field.
 *
 * Both functions perform local work only. Use the collective sweep setup guard at the caller.
 */
CBCDFaceSlotPlan BuildCBCDFaceSlotPlan(std::uint32_t num_tasks,
                                       std::span<const CBCDFaceSlotInput> inputs,
                                       std::uint32_t local_nodes);

/**
 * Plan one bank for ordinary local faces and receives of equal width.
 * The function uses the task order and incidence fields. It does not read private slot offsets.
 *
 * \return A minimum private layout, or no plan if the inputs require a private slot plan.
 */
std::optional<CBCDFaceSlotPlan>
TryBuildUniformCBCDFaceSlotPlan(std::uint32_t num_tasks, std::span<const CBCDFaceSlotInput> inputs);

} // namespace detail
} // namespace opensn
