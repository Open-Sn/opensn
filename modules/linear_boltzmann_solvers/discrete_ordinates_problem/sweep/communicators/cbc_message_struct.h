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
 * Ordinary records start with a one-byte kind and a little-endian 64-bit receiver slot.
 * Fragments also store the total value count, offset, and fragment count as little-endian
 * 64-bit integers. Angular flux values are little-endian IEEE binary64.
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
