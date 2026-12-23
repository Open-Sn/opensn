// SPDX-FileCopyrightText: 2025 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#pragma once

#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep/fluds/fluds_structs.h"
#include <limits>
#include <type_traits>

namespace opensn
{

/// Address, stride and flags for one incoming boundary face.
struct CBCD_BoundaryFaceAddress
{
  /// Flag for a reflecting boundary.
  static constexpr auto reflecting = std::uint64_t{1}
                                     << (std::numeric_limits<std::uint64_t>::digits - 1);
  /// Flag for a boundary flux that depends on the angle.
  static constexpr auto angle_dependent = reflecting >> 1;
  /// Mask for the node stride.
  static constexpr auto stride_mask = ~(reflecting | angle_dependent);

  /// Offset of the face's first value in the groupset's boundary bank in doubles.
  std::uint64_t offset = 0;
  /// Node stride in doubles, combined with the flags.
  std::uint64_t stride_and_flags = 0;
};
static_assert(sizeof(CBCD_BoundaryFaceAddress) == 16 and
              std::is_trivially_copyable_v<CBCD_BoundaryFaceAddress>);

/// Offset value of an outgoing boundary face without reflecting flux.
inline constexpr auto CBCD_NONREFLECTING_OUTPUT = std::numeric_limits<std::uint64_t>::max();

/**
 * Borrowed device views of CBC angular fluxes and per-cell face offsets.
 * Offsets count doubles. Group varies fastest within the angle/group stride.
 * Retain the FLUDS and banks through kernel completion. The kernel supplies the
 * per-cell offset arrays from its launch metadata.
 */
struct CBCD_FLUDSPointerSet : public FLUDSPointerSet
{
  /// Mesh table, advanced to the cell's permutations by the fused kernel.
  const std::uint64_t* __restrict__ permutations = nullptr;
  /// Uniform face count, or zero when the table starts with per-cell offsets.
  std::uint32_t faces_per_cell = 0;
  /// Offsets into the incoming bank, indexed by the cell's incoming nonlocal face.
  const std::uint64_t* __restrict__ incoming_payload_offsets = nullptr;
  /// Offsets into the outgoing bank, indexed by the cell's outgoing nonlocal face.
  const std::uint64_t* __restrict__ outgoing_payload_offsets = nullptr;
  /// Incoming addresses indexed by boundary face number.
  const CBCD_BoundaryFaceAddress* __restrict__ incoming_boundary_map = nullptr;
  /**
   * Outgoing offsets stored as 64-bit entries.
   * Entries for faces with multiple nodes also store a stride.
   */
  const std::uint64_t* __restrict__ outgoing_boundary_map = nullptr;
};

/// Host metadata for one incoming or outgoing boundary face.
struct CBCD_BoundaryFace
{
  /// Boundary ID.
  std::uint64_t boundary_id = 0;
  /// Local ID of the cell.
  std::uint32_t cell_local_id = 0;
  /// Face index in the cell.
  unsigned int face_id = 0;
  /// Number of face nodes.
  std::uint16_t num_face_nodes = 0;
};

/// Host metadata for one incoming nonlocal face.
struct CBCD_IncomingNonlocalFace
{
  /// Index of the face among the incoming nonlocal faces in local-cell and face order.
  std::uint32_t face_index = 0;
  /// Local ID of the downwind cell.
  std::uint32_t cell_local_id = 0;
  /// Number of face nodes.
  std::uint16_t num_face_nodes = 0;
};

/// Host metadata for one outgoing nonlocal face.
struct CBCD_OutgoingNonlocalFace
{
  /// Index into the destination-partition array.
  std::uint32_t destination_index = 0;
  /// Index of the face among the faces sent to the destination.
  std::uint32_t destination_face_index = 0;
  /// Number of face nodes.
  std::uint16_t num_face_nodes = 0;
};

} // namespace opensn
