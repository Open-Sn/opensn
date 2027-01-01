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
 * succeeds. It makes no MPI calls. The message is that of CaptureError, so it is never empty. A
 * collective caller can carry the failure in a reduction it makes anyway and call
 * ThrowLocalErrorOnEveryRank when some rank failed, so that reporting the error costs nothing when
 * no rank fails.
 */
template <typename Function>
std::optional<std::string>
CaptureLocalError(const Function& function)
{
  auto error = CaptureError(function);
  if (error.empty())
    return std::nullopt;
  return error;
}

/// The longest error message, in bytes, that FindFirstRankError passes between ranks.
inline constexpr std::size_t max_collective_error_length = 4096;

/// The end of a message that FindFirstRankError has cut.
inline constexpr std::string_view cut_error_notice = "... (message cut)";

/**
 * Find the lowest rank of `comm` whose `local_error` is not empty. Returns that rank and its error
 * on every rank, or nullopt on every rank if no rank failed. Collective. The message is passed in
 * a fixed-size buffer and, on more than one rank, cut to at most max_collective_error_length bytes,
 * which then end in cut_error_notice after a whole UTF-8 character, so no rank allocates memory
 * until every rank has finished communicating; `local_error` is a view, so passing a string literal
 * allocates nothing either. Building the returned message allocates. If that fails on one rank, a
 * caller that makes further MPI calls after a failure is returned leaves the other ranks waiting.
 */
inline std::optional<std::pair<int, std::string>>
FindFirstRankError(const mpi::Communicator& comm, const std::string_view local_error)
{
  const int comm_size = comm.size();
  int failure_rank = local_error.empty() ? comm_size : comm.rank();
  comm.all_reduce(failure_rank, mpi::op::min<int>());
  if (failure_rank == comm_size)
    return std::nullopt;
  if (comm_size == 1)
    return std::make_pair(0, std::string(local_error));

  std::array<char, max_collective_error_length> buffer{};
  int length = 0;
  if (comm.rank() == failure_rank)
  {
    length = static_cast<int>(std::min(local_error.size(), buffer.size()));
    std::memcpy(buffer.data(), local_error.data(), static_cast<std::size_t>(length));
    if (local_error.size() > buffer.size())
    {
      // Bytes 10xxxxxx continue a UTF-8 character, which Python could not decode in part.
      auto cut = buffer.size() - cut_error_notice.size();
      while (cut > 0 and (static_cast<unsigned char>(buffer[cut]) & 0xC0U) == 0x80U)
        --cut;
      std::memcpy(&buffer[cut], cut_error_notice.data(), cut_error_notice.size());
      length = static_cast<int>(cut + cut_error_notice.size());
    }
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

/// The message "Rank <r>: <error>" of the lowest failing rank `failure`, as returned by
/// FindFirstRankError.
inline std::string
DescribeRankError(const std::pair<int, std::string>& failure)
{
  return "Rank " + std::to_string(failure.first) + ": " + failure.second;
}

/**
 * Throws Exception, std::runtime_error by default, on every rank with the message
 * "Rank <r>: <error>" of the lowest rank whose `local_error` has a value (see FindFirstRankError).
 * Call it on every rank, and only after a reduction has shown that some rank failed; if no rank
 * has an error, every rank throws Exception saying so. Collective.
 */
template <typename Exception = std::runtime_error>
[[noreturn]] void
ThrowLocalErrorOnEveryRank(const std::optional<std::string>& local_error)
{
  // An error without a message still counts as a failure.
  const std::string_view error =
    not local_error.has_value()
      ? std::string_view()
      : (local_error->empty() ? std::string_view("an error without a message")
                              : std::string_view(*local_error));
  const auto failure = FindFirstRankError(mpi_comm, error);
  if (not failure.has_value())
    throw Exception("ThrowLocalErrorOnEveryRank was called, but no rank reported an error.");
  throw Exception(DescribeRankError(*failure));
}

/**
 * Runs rank-local work that makes no MPI calls and propagates a failure to every rank. If the work
 * throws on any rank, every rank throws Exception, std::runtime_error by default, with the message
 * "Rank <r>: <error>" of the lowest failing rank, so no rank is left waiting in a later
 * collective. It costs one reduction when no rank fails. A function that makes a reduction anyway
 * can avoid that cost with CaptureLocalError and ThrowLocalErrorOnEveryRank, and one that can name
 * its operation can use CaptureError and ThrowIfAnyRankFailed. Collective.
 */
template <typename Exception = std::runtime_error, typename Function>
void
RunWithCollectiveErrors(const Function& function)
{
  const auto failure = FindFirstRankError(mpi_comm, CaptureError(function));
  if (failure.has_value())
    throw Exception(DescribeRankError(*failure));
}

} // namespace opensn
