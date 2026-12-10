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
 * Single-Program Multiple-Data (SPMD) thread pool.
 * A persistent set of workers executes one stored callable with worker indices.
 * Run queues one invocation for one worker; ExecuteBatch queues one per worker and waits.
 *
 * \note One controlling thread must serialize all public calls, including GetSize and destruction.
 * A worker must not call this pool's public members. Serialize controller handoffs externally.
 * AssignTask and ExecuteBatch require no queued or running invocation, normally established by
 * WaitAll. The callable must support concurrent invocation for different indices and must not let
 * exceptions escape. This pool does not forward worker exceptions to the controlling thread.
 * Borrowed task data must remain alive until the invocations finish or Stop returns. A stored
 * callable may retain references after WaitAll, but they are not accessed until Run is called
 * again. Request, completion and outstanding counts must not overflow std::size_t during a pool
 * lifetime between size-changing Resize calls or Stop calls.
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

  /// Keep an equal-sized pool unchanged; otherwise Stop it and create n workers.
  /// Allocation/creation failure leaves no live worker and permits another Resize.
  /// A zero size is valid. Stop semantics apply to a size-changing Resize.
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
   * \pre No queued or running invocations, including requests not yet taken by a worker.
   * Callable construction failure leaves the previously stored task unchanged.
   */
  template <class F>
  void AssignTask(F&& task)
  {
    task_ = std::function<void(std::size_t)>(std::forward<F>(task));
  }
  /// Queue one invocation of the stored, nonempty callable for worker thread_idx.
  /// \pre thread_idx < GetSize(); bounds are asserted only in debug builds.
  /// Repeated Run calls queue distinct invocations, executed serially by that worker.
  void Run(std::size_t thread_idx);
  /// Wait for every queued and running invocation to finish; immediately returns if none exist.
  /// Does not clear the stored callable or propagate worker exceptions.
  void WaitAll();

  /// Replace the callable, queue one invocation per worker and wait for completion.
  /// \pre No queued or running invocation. An empty pool executes zero invocations.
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
