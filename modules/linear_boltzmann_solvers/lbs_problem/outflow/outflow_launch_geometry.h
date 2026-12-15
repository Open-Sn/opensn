// SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#pragma once

#include "caribou/main.hpp"
#include <algorithm>
#include <cstddef>

namespace opensn::outflow_launch
{

// Use full warps for source and outflow work. Eight 32-lane warps or four 64-lane waves
// let the device issue memory requests from several warps in each block.
inline constexpr unsigned int block_threads = 256;

/// Bound the physical grid by the device and the range of the grid-stride index.
inline unsigned int
MaxBlocks()
{
  return caribou::get_max_launch_blocks(block_threads);
}

/// Return the physical block count needed for a grid-stride loop over the work.
inline unsigned int
Blocks(std::size_t work, unsigned int max_blocks)
{
  return work == 0 ? 0 : std::min<std::size_t>(1 + (work - 1) / block_threads, max_blocks);
}

} // namespace opensn::outflow_launch
