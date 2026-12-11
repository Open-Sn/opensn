// SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#pragma once

#include <cstddef>
#include <cstdint>

namespace opensn
{

/// Message kinds shared by the host CBC serializer and communicator.
enum class CBC_MessageKind : std::uint8_t
{
  NORMAL_FACE_PSI = 0,      ///< Complete ordinary face values.
  NORMAL_FACE_PSI_CHUNK = 2 ///< Fragment of ordinary face values.
};

/**
 * Receive metadata for one host CBC nonlocal face.
 * Face metadata stays constant for an angle set. Reset clears receive progress.
 *
 * All ranks must use the same native field representation. The serializer packs fields without
 * padding. Each record starts with a uint8_t kind and a size_t slot on the receiving rank.
 * A complete record then has the double values. A fragment has three more size_t fields before
 * the double values. These fields are the total value count, offset, and fragment count.
 * These records use the ordinary MPI tag.
 */
struct CBC_MessageDetails
{
  /// Expected source rank in the sweep communicator.
  int peer = -1;
  /// Expected number of double values in the complete face.
  std::size_t size = 0;
  /// Number of consecutive values in storage for this sweep.
  std::size_t received = 0;
};

} // namespace opensn
