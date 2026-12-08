// SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#pragma once

#include <cstddef>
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
  std::uint32_t producer;
  std::uint32_t reader;
  std::uint16_t nodes;
};

/// Slot and previous face by face ID, with slot offsets in face nodes.
struct CBCOrdinaryFacePlan
{
  std::vector<std::uint32_t> slots, predecessors;
  std::vector<std::uint64_t> slot_node_offsets;
};

/**
 * Plan a host bank for ordinary local and received faces.
 * A received face can only start a slot chain. Reuse requires an ordinary local dependency
 * path from the previous downwind cell to the next upwind cell. These cells can be the same
 * if the kernel reads the necessary values before it writes outgoing values.
 *
 * The plan minimizes the slot count. Each slot holds the largest face in its chain.
 *
 * \param num_tasks Number of local tasks in topological order.
 * \param faces Faces with positive node counts. For a received face, use CBC_NO_FACE as the
 * upwind task. Each downwind task is local. For a local face, it follows the upwind task.
 * \return Slot and previous face by face ID, with node offsets from zero to the bank size.
 * \throw std::invalid_argument If a face has invalid endpoints or node count.
 * \throw std::length_error If the flow network exceeds its 32-bit index range.
 */
CBCOrdinaryFacePlan BuildCBCIncomingLocalFaceSlotPlan(std::uint32_t num_tasks,
                                                      std::span<const CBCOrdinaryFace> faces);

/**
 * Assign ordinary local faces to slots. Tasks are in topological order.
 * Each CSR row lists the downwind task of each face that leaves the upwind task.
 * A later task can reuse a slot if it depends on the last reader of that slot.
 * The last reader can also reuse the slot. The kernel must read the incoming
 * values for an angle and group before it writes the outgoing values.
 * The planner minimizes the slot count.
 * Different threads can call the planner at the same time with different outputs. Each call
 * allocates its scratch storage and releases it before it returns.
 *
 * \param successor_rank_offsets CSR offsets indexed by upwind task.
 * \param successor_ranks Downwind task index for each face.
 * \param face_slot_ids Output slot ID for each face. This vector can also be a CSR input.
 * \return Number of slots.
 * \throw std::invalid_argument If the offsets are invalid.
 * \throw std::length_error If the flow network exceeds its 32-bit index range.
 * \throw std::logic_error If a successor violates task order, or if the flow network or the
 * decomposition is not consistent.
 */
std::size_t BuildMinimumLocalFaceSlotPlan(const std::vector<std::uint32_t>& successor_rank_offsets,
                                          const std::vector<std::uint32_t>& successor_ranks,
                                          std::vector<std::uint32_t>& face_slot_ids);

/**
 * Check that a task flow network fits its 32-bit vertex and arc indices.
 *
 * \param num_vertices Vertex count, including the source and the sink.
 * \param num_arc_pairs Count of arcs. Each arc has one reverse arc.
 * \throw std::length_error If a vertex or arc index exceeds its 32-bit range.
 */
void CheckCBCFlowNetworkSize(std::uint64_t num_vertices, std::uint64_t num_arc_pairs);

} // namespace opensn::detail
