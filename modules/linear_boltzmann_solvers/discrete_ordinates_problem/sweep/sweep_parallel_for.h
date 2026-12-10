// SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#pragma once

#include "framework/gpu/device_binding.h"
#include <algorithm>
#include <atomic>
#include <cstddef>
#include <exception>
#include <thread>
#include <vector>

namespace opensn
{

/**
 * Return the number of threads for `count` independent setup items.
 *
 * Setup code takes the thread count from its caller and does not read a global.
 *
 * \param max_threads Requested number of threads. Zero requests one thread.
 * \param count Number of independent items.
 * \return max(max_threads, 1), limited to `count`. Zero when `count` is zero.
 */
inline std::size_t
SetupThreadCount(std::size_t max_threads, std::size_t count)
{
  return std::min(std::max<std::size_t>(max_threads, 1), count);
}

/**
 * Return the number of items that one claim of ParallelFor takes.
 *
 * The rule is factoring with a factor of two (S. F. Hummel, E. Schonberg and L. E. Flynn,
 * "Factoring: a method for scheduling parallel loops", Commun. ACM 35(8), 90-101, 1992), applied
 * at each claim: a claim takes ceil(R / (2 n)) of the R unclaimed items. A worker that shares
 * its core with one other worker runs at about half speed. Its first chunk then takes about as
 * long as R / n items on a full-speed core, which is the balanced share. The chunks become
 * smaller as R decreases, and the last claims take one item each. A loop of N items therefore
 * makes about 2 n ln(N / (2 n)) + 2 n claims. Workers of equal speed finish within about one
 * item of each other.
 *
 * \param remaining Number of unclaimed items R.
 * \param num_threads Number of workers n. Must be positive.
 * \return ceil(remaining / (2 num_threads)). Zero when `remaining` is zero.
 */
inline std::size_t
ParallelForChunkSize(std::size_t remaining, std::size_t num_threads)
{
  const std::size_t divisor = 2 * num_threads;
  return remaining / divisor + static_cast<std::size_t>(remaining % divisor != 0);
}

/**
 * Run `function(i)` for i in [0, count) across `num_threads` threads.
 *
 * The workers claim chunks of consecutive items from one shared index (ParallelForChunkSize).
 * A worker that finishes its chunk claims the next one, so a slow or shared core does fewer
 * items. Each item runs once. The item that a worker runs depends on the timing, so `function(i)`
 * must write only the outputs of item i.
 *
 * Claims increase monotonically, and each worker runs its chunk in increasing order. When an
 * item fails, the workers claim no more chunks. They continue the items that they claimed with a
 * smaller index than the lowest failed item, and stop at the others. All items with a smaller
 * index than the lowest failed item therefore ran. The caller gets the exception of the lowest
 * failed item. This exception does not depend on the thread count or the timing.
 *
 * Each worker first calls UseBoundDevice(). If the call throws, the worker runs no items and the
 * workers claim no more chunks. The caller then
 * gets the exception of the worker with the lowest index that failed in this way.
 *
 * \param count Number of items.
 * \param num_threads Number of threads. Zero runs no items.
 * \param function Callable for one item. It runs on a worker thread and must not communicate
 * through MPI.
 */
template <typename Function>
void
ParallelFor(size_t count, size_t num_threads, Function function)
{
  struct Failure
  {
    size_t item = 0;
    std::exception_ptr exception;
  };
  std::vector<std::exception_ptr> start_failures(num_threads);
  std::vector<Failure> failures(num_threads);
  // First unclaimed item.
  std::atomic<size_t> next = 0;
  // Items at or above this index do not run. A failure lowers it to the failed item.
  std::atomic<size_t> stop = count;
  const auto lower_stop = [&stop](size_t item)
  {
    size_t current = stop.load(std::memory_order_relaxed);
    while (item < current and
           not stop.compare_exchange_weak(current, item, std::memory_order_relaxed))
    {
    }
  };
  // Claim [first, last). Return false when no items remain or an item or a worker failed.
  const auto claim = [&](size_t& first, size_t& last)
  {
    size_t start = next.load(std::memory_order_relaxed);
    while (start < count and stop.load(std::memory_order_relaxed) == count)
    {
      const size_t end = start + ParallelForChunkSize(count - start, num_threads);
      if (next.compare_exchange_weak(start, end, std::memory_order_relaxed))
      {
        first = start;
        last = end;
        return true;
      }
    }
    return false;
  };
  {
    std::vector<std::jthread> workers;
    workers.reserve(num_threads);
    for (size_t thread_id = 0; thread_id < num_threads; ++thread_id)
      workers.emplace_back(
        [&, thread_id]()
        {
          try
          {
            UseBoundDevice();
          }
          catch (...)
          {
            start_failures[thread_id] = std::current_exception();
            lower_stop(0);
            return;
          }
          size_t i = 0;
          try
          {
            size_t first = 0;
            size_t last = 0;
            while (claim(first, last))
              for (i = first; i < last and i < stop.load(std::memory_order_relaxed); ++i)
                function(i);
          }
          catch (...)
          {
            failures[thread_id] = {i, std::current_exception()};
            lower_stop(i);
          }
        });
  }

  for (const auto& exception : start_failures)
    if (exception)
      std::rethrow_exception(exception);
  const Failure* first = nullptr;
  for (const auto& failure : failures)
    if (failure.exception and (first == nullptr or failure.item < first->item))
      first = &failure;
  if (first != nullptr)
    std::rethrow_exception(first->exception);
}

} // namespace opensn
