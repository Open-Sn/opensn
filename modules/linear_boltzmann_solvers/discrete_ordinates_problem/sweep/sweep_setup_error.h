// SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#pragma once

#include "framework/runtime.h"
#include "framework/logging/log.h"
#include <algorithm>
#include <array>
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
template <typename Function>
void
RunSweepSetupCollectively(const Function& function,
                          std::string_view sweep_type,
                          const mpi::Communicator& comm = mpi_comm)
{
  bool local_failed = false;
  std::array<char, 2048> error_buffer{};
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
  throw SweepSetupError(std::string(sweep_type) + " sweep setup failed on rank " +
                        std::to_string(failure_rank) + ": " + error_buffer.data());
}

// Abort if collective work fails, because peers may still be in an MPI call.
template <typename Function>
void
RunSweepCollectiveSequence(const Function& function,
                           std::string_view phase,
                           const mpi::Communicator& comm = mpi_comm)
{
  RunSweepSetupStep(function,
                    [&](std::string_view message)
                    {
                      try
                      {
                        log.LogAllError() << phase << " failed during MPI exchange: " << message;
                      }
                      catch (...)
                      {
                        // Abort even if the log fails.
                        comm.abort(1);
                        std::terminate();
                      }
                      comm.abort(1);
                      std::terminate();
                    });
}

} // namespace opensn::detail
