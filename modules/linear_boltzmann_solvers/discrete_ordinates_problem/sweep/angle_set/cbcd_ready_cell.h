// SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#pragma once

#include <cstdint>

namespace opensn
{

/// Flag in a ready-cell entry for a cell with a nonlocal face. The other 31 bits hold the cell ID.
inline constexpr std::uint32_t CBCD_REMOTE_FACE_BIT = std::uint32_t{1} << 31;

/**
 * Extract the cell ID from a ready-cell entry.
 * \param ready_cell Packed ready-cell entry.
 * \return Cell ID with the remote face flag removed.
 */
constexpr std::uint32_t
CBCDReadyCellID(std::uint32_t ready_cell)
{
  return ready_cell & ~CBCD_REMOTE_FACE_BIT;
}

/**
 * Check whether a ready cell needs remote face handling.
 * \param ready_cell Packed ready-cell entry.
 * \return True if the remote face flag is set.
 */
constexpr bool
CBCDReadyCellHasRemoteFace(std::uint32_t ready_cell)
{
  return (ready_cell & CBCD_REMOTE_FACE_BIT) != 0;
}

} // namespace opensn
