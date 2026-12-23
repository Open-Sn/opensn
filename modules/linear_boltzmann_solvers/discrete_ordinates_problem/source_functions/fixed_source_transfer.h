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
  /// Source revision, or zero to compare the uploaded values directly.
  std::uint64_t revision = 0;
  /// Key that identifies the layout used for the upload.
  std::size_t key = 0;
};

/// Content of the most recent upload to one fixed-source device buffer.
class FixedSourceTransfer
{
public:
  /**
   * Upload stale values and record them only after the upload succeeds.
   *
   * \param source Fixed source of the evaluation.
   * \param device Device buffer that holds the last upload.
   * \param upload Callable that copies the values to the device buffer.
   */
  template <typename Upload>
  void UploadIfNeeded(const FixedSource& source, const double* device, const Upload& upload)
  {
    if (not IsCurrent(source, device))
      UploadAndRecord(source, upload);
  }

  /**
   * Record the source prefix after an unconditional upload of that prefix or of a larger buffer.
   *
   * \param source Fixed source of the evaluation.
   * \param upload Callable that copies at least the source values to the device buffer.
   */
  template <typename Upload>
  void UploadAndRecord(const FixedSource& source, const Upload& upload)
  {
    // The upload can replace or partially overwrite the device buffer before throwing.
    size_ = std::numeric_limits<std::size_t>::max();
    upload();
    Record(source);
  }

private:
  /**
   * Check whether the device copy is current.
   * For revision zero, compare the values with the saved host copy.
   * With assertions enabled, also check the device values for a matching nonzero revision.
   *
   * \param source Fixed source of the evaluation.
   * \param device Device buffer that holds the last upload.
   * \return True if the device buffer holds the values of the source.
   * \throw std::logic_error If the device values of a matching revision differ. Only available
   *        when `NDEBUG` is not defined.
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
      caribou::copy(device_values, device);
      OpenSnLogicalErrorIf(
        not std::ranges::equal(device_values, values),
        "The device fixed source has the revision of the host values, but other values. "
        "A mutable reference was used after a later token read.");
    }
#endif
    return true;
  }

  /**
   * Record the values after a successful upload.
   * \param source Uploaded source.
   */
  void Record(const FixedSource& source)
  {
    if (source.revision == 0)
      sent_.assign(source.values.begin(), source.values.end());
    else
      sent_.clear();
    revision_ = source.revision;
    key_ = source.key;
    size_ = source.values.size();
  }

  /// Revision of the last source uploaded.
  std::uint64_t revision_ = 0;
  /// Layout key of the last source uploaded.
  std::size_t key_ = 0;
  /// Size of the last source uploaded.
  std::size_t size_ = std::numeric_limits<std::size_t>::max();
  /// Snapshot of the source last uploaded without a revision.
  std::vector<double> sent_;
};

} // namespace opensn
