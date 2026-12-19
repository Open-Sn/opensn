// SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#pragma once

#include "framework/runtime.h"
#include <exception>
#include <optional>
#include <stdexcept>
#include <string>

namespace opensn
{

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

/// Return the lowest failing rank, or the communicator size if every rank succeeded. Collective.
inline int
FindFirstFailingRank(bool local_failed, const mpi::Communicator& comm)
{
  const int comm_size = comm.size();
  const int local_failure_rank = local_failed ? comm.rank() : comm_size;
  int failure_rank = comm_size;
  comm.all_reduce(local_failure_rank, failure_rank, mpi::op::min<int>());
  return failure_rank;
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
  const int failure_rank = FindFirstFailingRank(local_error.has_value(), mpi_comm);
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
