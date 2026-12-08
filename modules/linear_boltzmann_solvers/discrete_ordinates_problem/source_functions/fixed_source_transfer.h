// SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#pragma once

#include "framework/utils/error.h"
#include "caribou/main.hpp"
#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <span>
#include <vector>

namespace opensn
{

/**
 * Fixed source for one evaluation.
 * A nonzero revision and its key identify the values. Revision zero means unknown.
 */
struct FixedSource
{
  /// Values to send.
  std::span<const double> values;
  std::uint64_t revision = 0;
  std::size_t key = 0;
};

/// Content of the most recent upload to one fixed-source device buffer.
class FixedSourceTransfer
{
public:
  /**
   * Check whether the device copy is current.
   * For revision zero, compare the values with the saved host copy.
   * With assertions enabled, also check the device values for a matching nonzero revision.
   */
  bool IsCurrent(const FixedSource& source, [[maybe_unused]] const double* device) const
  {
    const auto values = source.values;
    if (source.revision != revision_ or values.size() != size_)
      return false;
    if (source.revision == 0)
      return std::ranges::equal(sent_, values);
    if (source.key != key_)
      return false;
#ifndef NDEBUG
    if (not values.empty())
    {
      std::vector<double> device_values(values.size());
      caribou::copy_d2h(device_values.data(), device, values.size());
      OpenSnLogicalErrorIf(
        not std::ranges::equal(device_values, values),
        "The device fixed source has the revision of the host values, but other values. "
        "A mutable reference was used after a later token read.");
    }
#endif
    return true;
  }

  /// Record the values after a successful upload.
  void Record(const FixedSource& source)
  {
    size_ = std::numeric_limits<std::size_t>::max();
    if (source.revision == 0)
      sent_.assign(source.values.begin(), source.values.end());
    else
      sent_.clear();
    revision_ = source.revision;
    key_ = source.key;
    size_ = source.values.size();
  }

private:
  std::uint64_t revision_ = 0;
  std::size_t key_ = 0;
  std::size_t size_ = std::numeric_limits<std::size_t>::max();
  std::vector<double> sent_;
};

} // namespace opensn
