// SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#pragma once

#include "framework/gpu/device_binding.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep/scheduler/spmd_threadpool.h"
#include <algorithm>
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
 * Run `function(i)` for i in [0, count) across `num_threads` strided workers.
 *
 * Worker t runs items t, t + num_threads, and so on. Worker 0 runs on the caller. Exceptions
 * thrown by any worker are propagated to the caller (the first in worker order wins).
 *
 * \param count Number of items.
 * \param num_threads Number of workers. Zero runs no items. One runs all items on the caller.
 * \param function Callable for one item.
 * \param pool Optional persistent workers for repeated calls. The call resizes it to
 * `num_threads - 1` workers, which the pool can cap, and leaves them running. The caller runs
 * the strides of the workers that the pool lacks. Without a pool, the call starts and joins
 * `num_threads - 1` threads. The pool must be quiescent and must not be used by `function`.
 */
template <typename Function>
void
ParallelFor(size_t count, size_t num_threads, Function function, SPMD_ThreadPool* pool = nullptr)
{
  if (count == 0 or num_threads == 0)
    return;
  if (num_threads == 1)
  {
    UseBoundDevice();
    for (size_t i = 0; i < count; ++i)
      function(i);
    return;
  }

  std::vector<std::exception_ptr> exceptions(num_threads);
  const auto work = [&](size_t thread_id)
  {
    try
    {
      UseBoundDevice();
      for (size_t i = thread_id; i < count; i += num_threads)
        function(i);
    }
    catch (...)
    {
      exceptions[thread_id] = std::current_exception();
    }
  };
  if (pool != nullptr)
  {
    // `work` catches all exceptions.
    pool->Resize(num_threads - 1);
    const size_t pool_workers = pool->GetSize();
    pool->AssignTask([&work](size_t worker) { work(worker + 1); });
    for (size_t worker = 0; worker < pool_workers; ++worker)
      pool->Run(worker);
    work(0);
    for (size_t thread_id = pool_workers + 1; thread_id < num_threads; ++thread_id)
      work(thread_id);
    pool->WaitAll();
  }
  else
  {
    std::vector<std::jthread> workers;
    workers.reserve(num_threads - 1);
    for (size_t thread_id = 1; thread_id < num_threads; ++thread_id)
      workers.emplace_back(work, thread_id);
    work(0);
  }

  for (const auto& exception : exceptions)
    if (exception)
      std::rethrow_exception(exception);
}

} // namespace opensn
