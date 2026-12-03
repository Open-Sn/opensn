// SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#pragma once

#include "framework/runtime.h"
#include <algorithm>
#include <array>
#include <cstddef>
#include <cstdint>
#include <cstring>
#include <exception>
#include <optional>
#include <stdexcept>
#include <string>
#include <string_view>
#include <utility>

namespace opensn
{

/// The error message for a thrown object that is not a std::exception.
inline constexpr const char* non_standard_exception_message =
  "an exception that is not a std::exception";

/// The message of `error`, or a placeholder if it has none, so that a failure is never empty.
inline std::string
DescribeError(const std::exception& error)
{
  std::string message = error.what();
  return message.empty() ? std::string("an error without a message") : message;
}

/**
 * Run `function`, which makes no MPI calls, and return the message of anything it throws: the
 * message of a std::exception (never empty), a fixed message for any other thrown object, or an
 * empty string if it returns normally. Pass the result to ThrowIfAnyRankFailed so that a failure on
 * one rank, including std::bad_alloc, is raised on every rank.
 */
template <typename Function>
std::string
CaptureError(const Function& function)
{
  try
  {
    function();
  }
  catch (const std::exception& exception)
  {
    return DescribeError(exception);
  }
  catch (...)
  {
    return non_standard_exception_message;
  }
  return {};
}

/**
 * Runs rank-local work and returns the message of the exception it throws, or no value if it
 * succeeds. It makes no MPI calls. A collective caller can carry the failure in a reduction it
 * makes anyway and call ThrowLocalErrorOnEveryRank when some rank failed, so that reporting the
 * error costs nothing when no rank fails.
 */
template <typename Function>
std::optional<std::string>
CaptureLocalError(const Function& function)
{
  try
  {
    function();
  }
  catch (const std::exception& error)
  {
    return std::string(error.what());
  }
  catch (...)
  {
    // A C++ callback can throw a type that does not derive from std::exception.
    return std::string("unknown exception");
  }
  return std::nullopt;
}

/// The longest error message, in bytes, that FindFirstRankError passes between ranks.
inline constexpr std::size_t max_collective_error_length = 4096;

/**
 * Find the lowest rank of `comm` whose `local_error` is not empty. Returns that rank and its error
 * on every rank, or nullopt on every rank if no rank failed. Collective. The message is passed in
 * a fixed-size buffer and cut to max_collective_error_length bytes, so no rank allocates memory
 * until every rank has finished communicating; `local_error` is a view, so passing a string literal
 * allocates nothing either. Building the returned message allocates, so a caller makes no MPI call
 * after a failure is returned.
 */
inline std::optional<std::pair<int, std::string>>
FindFirstRankError(const mpi::Communicator& comm, const std::string_view local_error)
{
  const int comm_size = comm.size();
  int failure_rank = local_error.empty() ? comm_size : comm.rank();
  comm.all_reduce(failure_rank, mpi::op::min<int>());
  if (failure_rank == comm_size)
    return std::nullopt;

  std::array<char, max_collective_error_length> buffer{};
  int length = 0;
  if (comm.rank() == failure_rank)
  {
    length = static_cast<int>(std::min(local_error.size(), buffer.size()));
    std::memcpy(buffer.data(), local_error.data(), static_cast<std::size_t>(length));
  }
  comm.broadcast(length, failure_rank);
  if (length > 0)
    comm.broadcast(buffer.data(), length, failure_rank);
  return std::make_pair(failure_rank, std::string(buffer.data(), static_cast<std::size_t>(length)));
}

/**
 * Throw `Exception` on every rank of `comm` if any rank's `local_error` is not empty. The message,
 * "<operation> failed on rank <r>: <error>", names the lowest failing rank and its error on every
 * rank. Collective.
 */
template <typename Exception = std::runtime_error>
void
ThrowIfAnyRankFailed(const mpi::Communicator& comm,
                     const std::string_view local_error,
                     const std::string_view operation)
{
  const auto failure = FindFirstRankError(comm, local_error);
  if (failure.has_value())
    throw Exception(std::string(operation) + " failed on rank " + std::to_string(failure->first) +
                    ": " + failure->second);
}

/**
 * Throws Exception, std::runtime_error by default, on every rank with the error of the lowest rank
 * whose `local_error` has a value. Call it on every rank, and only after a reduction has shown that
 * some rank failed. Collective.
 */
template <typename Exception = std::runtime_error>
[[noreturn]] void
ThrowLocalErrorOnEveryRank(const std::optional<std::string>& local_error)
{
  const int comm_size = mpi_comm.size();
  const int local_failure_rank = local_error ? mpi_comm.rank() : comm_size;
  int failure_rank = comm_size;
  mpi_comm.all_reduce(local_failure_rank, failure_rank, mpi::op::min<int>());
  std::string message = local_error.value_or("");
  int length = static_cast<int>(message.size());
  mpi_comm.broadcast(length, failure_rank);
  message.resize(length);
  mpi_comm.broadcast(message.data(), length, failure_rank);
  throw Exception("Rank " + std::to_string(failure_rank) + ": " + message);
}

/**
 * Runs rank-local work that makes no MPI calls and propagates a failure to every rank. If the work
 * throws on any rank, every rank throws Exception, std::runtime_error by default, with the message
 * from the lowest failing rank, so no rank is left waiting in a later collective. It costs one
 * reduction when no rank fails. A function that makes a reduction anyway can avoid that cost with
 * CaptureLocalError and ThrowLocalErrorOnEveryRank. Collective.
 */
template <typename Exception = std::runtime_error, typename Function>
void
RunWithCollectiveErrors(const Function& function)
{
  const auto local_error = CaptureLocalError(function);
  bool any_failed = local_error.has_value();
  mpi_comm.all_reduce(any_failed, mpi::op::logical_or<bool>());
  if (any_failed)
    ThrowLocalErrorOnEveryRank<Exception>(local_error);
}

} // namespace opensn
