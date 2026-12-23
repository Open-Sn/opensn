// SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#pragma once

#include "caribou/main.hpp"

namespace crb = caribou;

namespace opensn::gpu_kernel
{

#ifdef __NVCC__
/// Threads per sweep block: four groups of 32 lanes. This value applies if `__NVCC__` is defined.
constexpr unsigned int threshold = 128;
#elif defined(__HIPCC__)
/// Threads per sweep block: one group of 64 lanes. This value applies if `__HIPCC__` is defined.
constexpr unsigned int threshold = 64;
#elif defined(SYCL_LANGUAGE_VERSION) && defined(__INTEL_LLVM_COMPILER)
/**
 * Threads per sweep block: one sub-group of 32 lanes. This value applies if
 * `SYCL_LANGUAGE_VERSION` and `__INTEL_LLVM_COMPILER` are defined.
 */
constexpr unsigned int threshold = 32;
#endif

/// Round up a number to a multiple of the divisor, assuming that the divisor is a power of 2.
inline unsigned int
RoundUp(unsigned int num, unsigned int divisor = crb::get_warp_size())
{
  return (num + divisor - 1) & ~(divisor - 1);
}

} // namespace opensn::gpu_kernel
