// SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#pragma once

#include "framework/runtime.h"
#include "framework/logging/log.h"
#include <algorithm>
#include <array>
#include <concepts>
#include <exception>
#include <stdexcept>
#include <string>
#include <string_view>

namespace opensn::detail
{

class SweepSetupError : public std::logic_error
{
public:
  using std::logic_error::logic_error;
};

// Call on_failure inside the catch block.
template <typename Function, typename OnFailure>
void
RunSweepSetupStep(const Function& function, const OnFailure& on_failure)
{
  try
  {
    function();
  }
  catch (const std::exception& error)
  {
    const std::string_view message = error.what();
    if (message.empty())
      on_failure("An unknown error occurred.");
    else
      on_failure(message);
  }
  catch (...)
  {
    on_failure("An unknown error occurred.");
  }
}

// Report failures from local work to all ranks. The local work must make no MPI calls.
template <typename Function, std::invocable DescribeFailure>
void
RunSweepSetupCollectively(const Function& function,
                          const DescribeFailure& describe_failure,
                          const mpi::Communicator& comm = mpi_comm)
{
  // Record a local failure without allocating memory. Format the error after ranks agree.
  constexpr std::size_t diagnostic_buffer_capacity = 2048;
  bool local_failed = false;
  std::array<char, diagnostic_buffer_capacity> error_buffer{};
  RunSweepSetupStep(function,
                    [&](std::string_view message)
                    {
                      local_failed = true;
                      std::copy_n(message.begin(),
                                  std::min(message.size(), error_buffer.size() - 1),
                                  error_buffer.begin());
                    });

  const int comm_size = comm.size();
  const int local_failure_rank = local_failed ? comm.rank() : comm_size;
  int failure_rank = comm_size;
  comm.all_reduce(local_failure_rank, failure_rank, mpi::op::min<int>());
  if (failure_rank == comm_size)
    return;

  comm.broadcast(error_buffer.data(), static_cast<int>(error_buffer.size()), failure_rank);
  throw SweepSetupError(describe_failure() + " on rank " + std::to_string(failure_rank) + ": " +
                        error_buffer.data());
}

template <typename Function>
void
RunSweepSetupCollectively(const Function& function,
                          std::string_view sweep_type,
                          const mpi::Communicator& comm = mpi_comm)
{
  RunSweepSetupCollectively(
    function, [sweep_type] { return std::string(sweep_type) + " sweep setup failed"; }, comm);
}

/// Abort if a rank fails after its peers can enter an MPI operation.
template <typename Function>
void
RunSweepStepOrAbort(const Function& function,
                    std::string_view phase,
                    const mpi::Communicator& comm = mpi_comm,
                    std::string_view activity = {})
{
  const auto abort = [&comm]
  {
    comm.abort(1);
    std::terminate();
  };
  RunSweepSetupStep(function,
                    [&](std::string_view message)
                    {
                      try
                      {
                        log.LogAllError() << phase << " failed" << activity << ": " << message;
                      }
                      catch (...)
                      {
                        // Abort even if the log fails.
                        abort();
                      }
                      abort();
                    });
}

/// Abort if collective work fails, because peers may still be in an MPI call.
template <typename Function>
void
RunSweepCollectiveSequence(const Function& function,
                           std::string_view phase,
                           const mpi::Communicator& comm = mpi_comm)
{
  RunSweepStepOrAbort(function, phase, comm, " during MPI exchange");
}

} // namespace opensn::detail
