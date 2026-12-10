// SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#pragma once

#include <cstddef>
#include <cstdint>

namespace opensn::detail
{

/// Hash 64-bit words in restart byte order, starting with the least significant byte.
class CBCLayoutHash
{
public:
  void Add(std::uint64_t word) noexcept
  {
    for (std::size_t byte = 0; byte < sizeof(word); ++byte)
    {
      value_ ^= word & 0xffULL;
      value_ *= 1099511628211ULL;
      word >>= 8;
    }
  }

  std::uint64_t Get() const noexcept { return value_; }

private:
  std::uint64_t value_ = 14695981039346656037ULL;
};

} // namespace opensn::detail
