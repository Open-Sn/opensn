// SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#pragma once

#include <condition_variable>
#include <cstddef>
#include <functional>
#include <mutex>
#include <new>
#include <thread>
#include <utility>
#include <vector>

namespace opensn
{

constexpr std::size_t HardwareInterferenceSize =
#ifdef __cpp_lib_hardware_interference_size
  std::hardware_destructive_interference_size;
#else
  64;
#endif

/// State of a worker thread in the current epoch.
struct alignas(HardwareInterferenceSize) EpochState
{
  /// Number of epochs requested for this worker.
  std::size_t request;
  /// Number of invocations claimed by this worker.
  std::size_t done;

  bool IsIncomplete() const noexcept { return request > done; }
};

/**
 * Persistent workers invoke one stored callable with their worker indices.
 * Run queues one invocation. ExecuteBatch queues one per worker and waits.
 *
 * \note One controller serializes all public calls, including destruction. Worker callbacks
 * cannot call pool members. AssignTask and ExecuteBatch require a quiescent pool.
 * The callable must support concurrent invocation and handle its exceptions internally.
 * Keep borrowed task data alive until all invocations complete or Stop returns. A later
 * Run can access the callable again. Request, completion and outstanding counts must
 * fit in std::size_t between Stop calls or resizes that change the pool size.
 */
class SPMD_ThreadPool
{
public:
  SPMD_ThreadPool() = default;

  /// Constructor with a fixed number of worker threads.
  explicit SPMD_ThreadPool(std::size_t n);

  SPMD_ThreadPool(const SPMD_ThreadPool&) = delete;
  SPMD_ThreadPool& operator=(const SPMD_ThreadPool&) = delete;

  ~SPMD_ThreadPool();

  /// Return the number of persistent workers; does not synchronize concurrent Resize or Stop.
  std::size_t GetSize() const noexcept { return worker_threads_.size(); }

  /**
   * Resize the pool to a specified number of workers.
   *
   * An equal size preserves the pool. A different size stops the pool before it starts the new
   * workers.
   * A failure to allocate or create the workers leaves no live workers. Resize can be called again.
   *
   * \param n Number of workers. Zero is valid.
   */
  void Resize(std::size_t n);

  /**
   * Cancel requests not yet taken by workers and join all workers.
   * Running invocations must return cooperatively; Stop does not interrupt them.
   * Call WaitAll first if every queued invocation must execute.
   * \note Serial repeated calls are safe. Concurrent Stop and WaitAll are not supported.
   */
  void Stop();

  /**
   * Replace the stored callable without scheduling work.
   *
   * Callable construction failure leaves the stored task unchanged.
   * \pre No queued or running invocations.
   *
   * \tparam F Callable type.
   * \param task Callable that takes a worker index.
   */
  template <class F>
  void AssignTask(F&& task)
  {
    task_ = std::function<void(std::size_t)>(std::forward<F>(task));
  }
  /**
   * Queue one invocation of the stored callable for a worker.
   *
   * Repeated calls queue distinct invocations. The worker runs them serially.
   * \pre The callable is nonempty and thread_idx is less than GetSize(). Debug builds assert the
   * index bound.
   *
   * \param thread_idx Zero-based worker index.
   */
  void Run(std::size_t thread_idx);
  /**
   * Wait for all queued and running invocations.
   *
   * Return immediately if the pool has no outstanding invocations.
   * The callable remains stored. An uncaught worker exception ends the process.
   */
  void WaitAll();

  /**
   * Run a new callable once on each worker and wait for completion.
   *
   * \pre No queued or running invocations. An empty pool executes zero invocations.
   *
   * \tparam F Callable type.
   * \param task Callable that takes a worker index.
   */
  template <class F>
  void ExecuteBatch(F&& task)
  {
    AssignTask(std::forward<F>(task));
    const std::size_t n = worker_threads_.size();
    outstanding_ += n;
    {
      std::scoped_lock<std::mutex> lock(mutex_);
      for (std::size_t i = 0; i < n; ++i)
        ++epoch_states_[i].request;
    }
    cv_start_.notify_all();
    WaitAll();
  }

private:
  /// Resize the worker vector and have each thread waiting on an infinite loop.
  void Start(std::size_t n);

  /// Run an infinite loop for the current calling until disrupted.
  void InfiniteLoop(std::size_t thread_idx);

  /// Persistent worker threads owned by the pool.
  std::vector<std::thread> worker_threads_;
  /// Protects request/completion state; task publication also requires controller quiescence.
  std::mutex mutex_;
  /// Notifier that a new epoch has started or that shutdown is requested.
  std::condition_variable cv_start_;
  /// Notifier that the current epoch has completed (i.e., all workers have finished).
  std::condition_variable cv_done_;
  /// Per-worker state for the current epoch.
  std::vector<EpochState> epoch_states_;
  /// Number of queued plus running invocations, including repeated requests for one worker.
  std::size_t outstanding_ = 0;
  /// Controller-owned flag indicating that workers are started or being created.
  bool workers_initialized_ = false;
  /// Flag indicating whether workers should stop.
  bool stop_workers_ = false;

  /**
   * Callable retained after WaitAll and after Stop on a never-started empty pool.
   * Replacement, destruction, or Stop on a started pool destroys the stored callable.
   * Published by the controller before request release under mutex_.
   */
  std::function<void(std::size_t)> task_;
};

} // namespace opensn
