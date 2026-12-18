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
   * Allocate aligned storage for values of T.
   *
   * \param n Number of values.
   * \return Pointer to the uninitialized storage.
   * \throw std::bad_array_new_length If n * sizeof(T) exceeds std::size_t.
   * \throw std::bad_alloc If the allocation fails.
   */
  T* allocate(std::size_t n)
  {
    if (n > std::numeric_limits<std::size_t>::max() / sizeof(T))
      throw std::bad_array_new_length();
    return static_cast<T*>(::operator new(n * sizeof(T), std::align_val_t{alignment}));
  }

  /**
   * Release aligned storage.
   *
   * \param p Storage returned by allocate.
   */
  void deallocate(T* p, std::size_t /*n*/) noexcept
  {
    ::operator delete(p, std::align_val_t{alignment});
  }

  template <typename U>
  bool operator==(const SimdAllocator<U>& /*other*/) const noexcept
  {
    return true;
  }
};

/// std::vector whose data starts on a simd_byte_width boundary. See SimdAllocator.
template <typename T>
using SimdVector = std::vector<T, SimdAllocator<T>>;

} // namespace opensn
