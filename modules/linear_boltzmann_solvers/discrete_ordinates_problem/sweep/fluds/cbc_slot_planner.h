// SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#pragma once

#include <cstdint>
#include <limits>
#include <span>
#include <vector>

namespace opensn::detail
{

/// Marker for a nonlocal endpoint or the first face in a slot chain.
inline constexpr auto CBC_NO_FACE = std::numeric_limits<std::uint32_t>::max();

/// Face endpoints in topological task order, with a count of face nodes.
struct CBCOrdinaryFace
{
  /// Topological index of the upwind task, or CBC_NO_FACE for a received face.
  std::uint32_t producer;
  /// Topological index of the downwind task.
  std::uint32_t reader;
  /// Number of nodes on the face.
  std::uint16_t nodes;
};

/// Slot and previous face by face ID, with slot offsets in face nodes.
struct CBCOrdinaryFacePlan
{
  std::vector<std::uint32_t> slots, predecessors;
  /// Start of each slot in face nodes, followed by the total node count.
  std::vector<std::uint64_t> slot_node_offsets;
};

/**
 * Link ordinary faces into the fewest slot chains. Host CBC uses this planner.
 * A received face can only start a slot chain. Reuse requires an ordinary local dependency
 * path from the previous downwind cell to the next upwind cell. These cells can be the same
 * if the kernel reads the necessary values before it writes outgoing values.
 *
 * The plan also links the fewest received faces that the minimum chain count allows. Thus each
 * linked received face saves one slot for local faces. Face widths do not affect the plan.
 * Different threads can call the planner at the same time.
 *
 * \param num_tasks Number of local tasks in topological order.
 * \param faces Faces with positive node counts. Received faces come first, with CBC_NO_FACE as
 * the upwind task. Local faces follow in upwind task order. Each downwind task is local and
 * follows the upwind task.
 * \return Previous face in the chain by face ID, or CBC_NO_FACE for the first face.
 * \throw std::invalid_argument If a face has invalid endpoints, node count or order.
 * \throw std::length_error If the flow network exceeds its 32-bit index range.
 */
std::vector<std::uint32_t> BuildCBCFaceSlotPredecessors(std::uint32_t num_tasks,
                                                        std::span<const CBCOrdinaryFace> faces);

/**
 * Link ordinary faces for device CBC with mixed face widths. A received face cannot hold a wider
 * face. Each width has its own plan, from the widest to the narrowest, so the local faces in a
 * chain have one width. A plan can also use the wider received faces that the earlier plans left.
 * Dependency paths go through local faces of all widths.
 *
 * The slot count is the exact minimum for host CBC and for device CBC with one face width, but
 * device CBC with mixed face widths can use more private slots than the minimum.
 *
 * \param num_tasks Number of local tasks in topological order.
 * \param faces Ordinary faces in the order required by BuildCBCFaceSlotPredecessors.
 * \return Previous face in the chain by face ID, or CBC_NO_FACE for the first face.
 * \throw std::invalid_argument If a face has invalid endpoints, node count or order.
 * \throw std::length_error If the flow network exceeds its 32-bit index range.
 */
std::vector<std::uint32_t>
BuildCBCFaceSlotPredecessorsByWidth(std::uint32_t num_tasks,
                                    std::span<const CBCOrdinaryFace> faces);

/**
 * Place the face chains in one bank of slots.
 *
 * Each slot holds the largest face in its chain, including received faces. The plan uses the fewest
 * slots.
 * Different face widths can make the bank larger than the minimum storage size.
 *
 * \param num_tasks Number of local tasks in topological order.
 * \param faces Ordinary faces in the order required by BuildCBCFaceSlotPredecessors.
 * \return Slot and previous face by face ID, with node offsets from zero to the bank size.
 * \throw std::invalid_argument If a face has invalid endpoints, node count or order.
 * \throw std::length_error If the flow network exceeds its 32-bit index range.
 */
CBCOrdinaryFacePlan BuildCBCIncomingLocalFaceSlotPlan(std::uint32_t num_tasks,
                                                      std::span<const CBCOrdinaryFace> faces);

/**
 * Check that a task flow network fits its 32-bit vertex and arc indices.
 *
 * \param num_vertices Vertex count, including the source and the sink.
 * \param num_arc_pairs Count of arcs. Each arc has one reverse arc.
 * \throw std::length_error If a vertex or arc index exceeds its 32-bit range.
 */
void CheckCBCFlowNetworkSize(std::uint64_t num_vertices, std::uint64_t num_arc_pairs);

} // namespace opensn::detail
