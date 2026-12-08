// SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#pragma once

#include "caribou/index.hpp"
#include <cstdint>

#if defined(SYCL_LANGUAGE_VERSION) && defined(__INTEL_LLVM_COMPILER)
namespace opensn::gpu_kernel
{

/** Visit every logical block assigned to a SYCL workgroup, including a partial last stride. */
template <typename Function>
inline void
CBCDGridStride(caribou::Index index, std::uint64_t num_blocks, Function function)
{
  const auto stride = index.get_group_range<0>();
  const auto thread = index.get_local_id<0>();
  for (std::uint64_t block = index.get_group<0>(); block < num_blocks; block += stride)
    function(block, thread);
}

} // namespace opensn::gpu_kernel
#endif
