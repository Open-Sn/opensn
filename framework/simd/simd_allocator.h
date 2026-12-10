// SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#pragma once

#include "framework/simd/simd.h"
#include <cstddef>
#include <limits>
#include <new>
#include <vector>

namespace opensn
{

/// Width in bytes of one Simd register of doubles.
inline constexpr std::size_t simd_byte_width = Simd::size * sizeof(double);

/**
 * Allocator that starts each allocation on a simd_byte_width boundary.
 *
 * A full Simd load or store at an offset that is a multiple of Simd::size doubles from the start
 * of such a buffer then stays inside one cache line, because the register width and the line size
 * are powers of two and the line is at least as wide as a register. The default allocator gives
 * only 16-byte alignment. A 64-byte AVX-512 access to such a buffer crosses a cache line and is
 * split into two accesses.
 *
 * \tparam T Element type.
 */
template <typename T>
class SimdAllocator
{
public:
  using value_type = T;

  /// Alignment in bytes of each allocation.
  static constexpr std::size_t alignment = simd_byte_width > alignof(T) ? simd_byte_width
                                                                        : alignof(T);

  SimdAllocator() noexcept = default;

  template <typename U>
  explicit SimdAllocator(const SimdAllocator<U>& /*other*/) noexcept
  {
  }

  /**
   * Allocate storage for n values of T.
   * Throws std::bad_array_new_length if n * sizeof(T) overflows std::size_t, and std::bad_alloc if
   * the allocation fails.
   */
  T* allocate(std::size_t n)
  {
    if (n > std::numeric_limits<std::size_t>::max() / sizeof(T))
      throw std::bad_array_new_length();
    return static_cast<T*>(::operator new(n * sizeof(T), std::align_val_t{alignment}));
  }

  /// Release storage that allocate(n) returned.
  void deallocate(T* p, std::size_t n) noexcept
  {
    ::operator delete(p, n * sizeof(T), std::align_val_t{alignment});
  }

  template <typename U>
  bool operator==(const SimdAllocator<U>& /*other*/) const noexcept
  {
    return true;
  }

  template <typename U>
  bool operator!=(const SimdAllocator<U>& /*other*/) const noexcept
  {
    return false;
  }
};

/// std::vector whose data starts on a simd_byte_width boundary. See SimdAllocator.
template <typename T>
using SimdVector = std::vector<T, SimdAllocator<T>>;

} // namespace opensn
