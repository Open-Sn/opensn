// SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#pragma once

#include "framework/gpu/device_binding.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep/scheduler/spmd_threadpool.h"
#include <algorithm>
#include <atomic>
#include <cstddef>
#include <exception>
#include <limits>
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
 * Return the chunk size of one batch of ParallelFor claims.
 *
 * ParallelFor uses factoring with x_j = 2 for all batches j (FAC2). Claims are made in batches of
 * P chunks of equal size, and each batch takes about half of the items that remain. A chunk of
 * batch j has ceil((1/2)^(j+1) N / P) items, equation (6) of S. Flynn Hummel, E. Schonberg and L.
 * E. Flynn, "Factoring: A Method for Scheduling Parallel Loops", Commun. ACM 35(8), 90-101 (1992),
 * doi:10.1145/135226.135232. The authors make no assumption about the iteration times, set x_j = 2
 * in their experiment, and report that x_j = 2 for all j works quite well (p. 92). The chunk size
 * falls to one item and then stays at one item.
 *
 * \param count Number of items N.
 * \param num_threads Number of workers P. Must be positive.
 * \param batch Batch index j.
 * \return ceil(count / (num_threads 2^(batch + 1))), at least one when `count` is positive.
 */
inline std::size_t
FactoringChunkSize(std::size_t count, std::size_t num_threads, std::size_t batch)
{
  // ceil(N / (P 2^(j+1))) = ceil(ceil(N / P) / 2^(j+1)), which avoids the product P 2^(j+1).
  const std::size_t per_thread = count / num_threads + std::size_t{count % num_threads != 0};
  const std::size_t shift = batch + 1;
  if (shift >= std::numeric_limits<std::size_t>::digits or (std::size_t{1} << shift) >= per_thread)
    return std::min<std::size_t>(per_thread, 1);
  return (per_thread >> shift) + std::size_t{(per_thread & ((std::size_t{1} << shift) - 1)) != 0};
}

/**
 * Return the first item of a ParallelFor claim.
 *
 * Claim k is chunk k mod P of batch k / P (see FactoringChunkSize). One atomic counter of claims
 * identifies the batch, and each worker computes its own chunk, so no lock is needed. This is
 * mFAC2 as described in Section 2 of J. H. Müller Korndörfer et al., "A Comparative Study of
 * OpenMP Scheduling Algorithm Selection Strategies", arXiv:2507.20312 (2025). They cite its
 * proposal in J. H. Müller Korndörfer, A. Eleliemy, A. Mohammed and F. M. Ciorba, "LB4OMP: A
 * Dynamic Load Balancing Library for Multithreaded Applications", IEEE Trans. Parallel Distrib.
 * Syst. 33(4), 830-841 (2022).
 *
 * \param count Number of items N.
 * \param num_threads Number of workers P. Must be positive.
 * \param claim Claim index k.
 * \return The first item of the claim. At least `count` when the claim has no items.
 */
inline std::size_t
FactoringClaimStart(std::size_t count, std::size_t num_threads, std::size_t claim)
{
  const std::size_t batch = claim / num_threads;
  std::size_t start = 0;
  for (std::size_t j = 0; j < batch and start < count; ++j)
    start += num_threads * FactoringChunkSize(count, num_threads, j);
  if (start >= count)
    return count;
  return start + (claim % num_threads) * FactoringChunkSize(count, num_threads, batch);
}

/**
 * Run `function(i)` for i in [0, count) across `num_threads` threads.
 *
 * Workers dynamically claim consecutive chunks and run their indices in increasing order.
 * Each item runs once in a successful call. Its callable may write only that item's outputs.
 * A failure lowers the shared stop index. Work that has passed the stop check may still run.
 * All items below the lowest failing index run, and the caller gets that item's exception.
 *
 * Each worker calls UseBoundDevice() before claiming work. A startup failure sets the stop
 * index to zero. The caller gets the first startup exception in worker-index order.
 *
 * \param count Number of items.
 * \param num_threads Number of threads. Zero runs no items.
 * \param function Callable for one item. One worker runs on the caller. The callable must not use
 * MPI.
 * \param pool Optional persistent workers for repeated calls. The call resizes it to
 * `num_threads - 1` workers, which the pool can cap, and leaves them running. Without a pool, the
 * call starts and joins `num_threads - 1` threads. The pool must be quiescent and must not be used
 * by `function`.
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

  struct Failure
  {
    size_t item = 0;
    std::exception_ptr exception;
  };
  std::vector<std::exception_ptr> start_failures(num_threads);
  std::vector<Failure> failures(num_threads);
  std::atomic<size_t> next_claim = 0;
  std::atomic<size_t> stop = count;
  const auto lower_stop = [&stop](size_t item)
  {
    size_t current = stop.load(std::memory_order_relaxed);
    while (item < current and
           not stop.compare_exchange_weak(current, item, std::memory_order_relaxed))
    {
    }
  };
  const auto claim = [&](size_t& first, size_t& last)
  {
    if (stop.load(std::memory_order_relaxed) != count)
      return false;
    const size_t k = next_claim.fetch_add(1, std::memory_order_relaxed);
    first = FactoringClaimStart(count, num_threads, k);
    if (first >= count)
      return false;
    last = std::min(count, first + FactoringChunkSize(count, num_threads, k / num_threads));
    return true;
  };
  const auto work = [&](size_t thread_id)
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
  };
  if (pool != nullptr)
  {
    // The pool can hold fewer workers than requested. Claims balance the items over the
    // workers that run. `work` catches all exceptions.
    pool->Resize(num_threads - 1);
    pool->AssignTask([&work](size_t worker) { work(worker + 1); });
    for (size_t worker = 0; worker < pool->GetSize(); ++worker)
      pool->Run(worker);
    work(0);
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
