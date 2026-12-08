// SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#include <gtest/gtest.h>
#include "caribou/main.hpp"
#include <chrono>
#include <condition_variable>
#include <cstdio>
#include <cstdlib>
#include <mutex>
#include <thread>
#include <utility>

namespace
{

/// Write a value after a chain of dependent global-memory updates. The chain keeps the producer
/// running long enough that a consumer which does not wait for it reads the old value.
__CRB_GLOBAL_FUNC__ void
WriteValueLate(caribou::Index /*unused*/,
               int* destination,
               int value,
               unsigned int* delay,
               unsigned int delay_steps)
{
  volatile unsigned int* chain = delay;
  for (unsigned int i = 0; i < delay_steps; ++i)
    *chain = *chain * 3U + 1U;
  *destination = value;
}

__CRB_GLOBAL_FUNC__ void
CopyValue(caribou::Index /*unused*/, const int* source, int* destination)
{
  *destination = *source;
}

} // namespace

TEST(CaribouEvent, RecordsAndOrdersStreamWork)
{
  using namespace std::chrono_literals;
  std::mutex watchdog_mutex;
  std::condition_variable_any watchdog_wait;
  const std::jthread watchdog(
    [&](std::stop_token stop)
    {
      std::unique_lock lock(watchdog_mutex);
      watchdog_wait.wait_for(lock, stop, 30s, [] { return false; });
      if (not stop.stop_requested())
      {
        // terminal-output-ok: The watchdog reports a timeout, then exits without an MPI call.
        std::fputs("CaribouEvent timed out waiting for GPU work or cleanup\n", stderr);
        std::fflush(stderr);
        std::_Exit(EXIT_FAILURE);
      }
    });
  if (caribou::get_num_gpus() == 0)
    GTEST_SKIP() << "No GPU device available";

  caribou::Stream producer(caribou::StreamCreationFlag::NonBlocking);
  caribou::Stream consumer(caribou::StreamCreationFlag::NonBlocking);
  caribou::Event ready;
  caribou::Event consumed;
  caribou::DeviceMemory<int> value(1);
  caribou::DeviceMemory<int> result(1);
  caribou::DeviceMemory<unsigned int> delay(1);
  value.zero_fill();
  delay.zero_fill();
  // About 0.1 s or more of dependent memory traffic on current GPUs (one round trip per step).
  constexpr unsigned int delay_steps = 1U << 18U;
  caribou::Stream::get_null_stream().synchronize();

  EXPECT_TRUE(ready.is_completed());
  ready.synchronize();
  consumer.wait_event(ready);

  const caribou::Dim3 one(1);
  const caribou::KernelLauncher<WriteValueLate> write(one, one, 0, producer);
  const caribou::KernelLauncher<CopyValue> copy(one, one, 0, consumer);
  caribou::HostVector<int> host_result(1);
  for (const int expected : {19, 27})
  {
    write(value.get(), expected, delay.get(), delay_steps);
    producer.record_event(ready);

    consumer.wait_event(ready);
    copy(value.get(), result.get());
    consumer.record_event(consumed);

    consumed.synchronize();
    EXPECT_TRUE(consumed.is_completed());
    EXPECT_TRUE(ready.is_completed());
    caribou::copy(host_result, result, host_result.size());
    EXPECT_EQ(host_result.front(), expected);
  }
}

TEST(CaribouEvent, MovedFromEventIsComplete)
{
  if (caribou::get_num_gpus() == 0)
    GTEST_SKIP() << "No GPU device available";

  caribou::Stream stream(caribou::StreamCreationFlag::NonBlocking);
  caribou::Event recorded;
  stream.record_event(recorded);

  caribou::Event moved(std::move(recorded));
  // Moved-from events are complete.
  // NOLINTNEXTLINE(bugprone-use-after-move,clang-analyzer-cplusplus.Move)
  EXPECT_TRUE(recorded.is_completed());
  recorded.synchronize();
  moved.synchronize();
  EXPECT_TRUE(moved.is_completed());

  caribou::Event assigned;
  assigned = std::move(moved);
  // Moved-from events are complete.
  // NOLINTNEXTLINE(bugprone-use-after-move,clang-analyzer-cplusplus.Move)
  EXPECT_TRUE(moved.is_completed());
  EXPECT_TRUE(assigned.is_completed());
}
