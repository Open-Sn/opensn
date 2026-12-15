// SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#pragma once

#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep/scheduler/spmd_threadpool.h"
#include <atomic>
#include <cassert>
#include <cstddef>
#include <span>
#include <vector>

namespace opensn
{

static_assert(HardwareInterferenceSize != 0 and
                (HardwareInterferenceSize & (HardwareInterferenceSize - 1)) == 0,
              "Device CBC queue alignment must be a nonzero power of two.");

/**
 * Append-only host queue with one producer and one consumer per sweep.
 * Size it for all elements in a sweep. Entries are neither overwritten nor recycled before Reset.
 *
 * \tparam T Element type.
 */
template <typename T>
class LockFreeSPSCQueue // NOLINT(clang-analyzer-optin.performance.Padding)
{
public:
  /**
   * Empty queue with a fixed capacity.
   *
   * \param capacity Maximum number of elements between resets.
   */
  explicit LockFreeSPSCQueue(std::size_t capacity) : elements_(capacity) {}

  /**
   * Remove all elements.
   * Call only while neither end is in use.
   */
  void Reset()
  {
    published_.store(0, std::memory_order_relaxed);
    consumed_ = 0;
  }

  /**
   * Append from the sole producer with capacity remaining.
   * Release-publish preceding writes.
   *
   * \param element Element to append.
   */
  void Push(const T& element)
  {
    const auto size = published_.load(std::memory_order_relaxed);
    assert(size < elements_.size());
    elements_[size] = element;
    published_.store(size + 1, std::memory_order_release);
  }

  /**
   * Borrow unused entries for the sole producer until its next publication.
   *
   * \return All entries after the last published entry.
   */
  std::span<T> GetAppendSpace()
  {
    return std::span<T>(elements_).subspan(published_.load(std::memory_order_relaxed));
  }

  /**
   * Publish the producer's writes through the entry before end.
   *
   * \param end One past the last written entry of the append space.
   */
  void PublishThrough(const T* end)
  {
    assert(end >= elements_.data() + published_.load(std::memory_order_relaxed) and
           end <= elements_.data() + elements_.size());
    published_.store(static_cast<std::size_t>(end - elements_.data()), std::memory_order_release);
  }

  /**
   * Acquire entries published since the sole consumer's previous call, with preceding producer
   * writes.
   *
   * \return Borrowed entries, valid until Reset or destruction.
   */
  std::span<const T> Take()
  {
    const auto size = published_.load(std::memory_order_acquire);
    const std::span<const T> ready(elements_.data() + consumed_, size - consumed_);
    consumed_ = size;
    return ready;
  }

  /**
   * Check for unread entries at this snapshot.
   * Only the consumer may call this.
   *
   * \return True if the consumer has taken every published entry.
   */
  bool IsEmpty() const { return published_.load(std::memory_order_acquire) == consumed_; }

private:
  /// Storage shared by the single producer and the single consumer.
  std::vector<T> elements_;
  /// Number of published entries, written by the producer.
  alignas(HardwareInterferenceSize) std::atomic<std::size_t> published_{0};
  /// Number of entries that the consumer has taken.
  alignas(HardwareInterferenceSize) std::size_t consumed_ = 0;
};

} // namespace opensn
