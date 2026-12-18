// SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#pragma once

#include "framework/runtime.h"
#include "framework/logging/log.h"
#include <concepts>
#include <exception>
#include <limits>
#include <new>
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

// Construct this exception before setup. A copy of logic_error does not need a new message.
inline const SweepSetupError
  sweep_setup_report_error("Sweep setup failed. No diagnostic is available.");

// Report failures from local work to all ranks. The local work must make no MPI calls.
template <typename Function, std::invocable DescribeFailure>
void
RunSweepSetupCollectively(const Function& function,
                          const DescribeFailure& describe_failure,
                          const mpi::Communicator& comm = mpi_comm)
{
  bool local_failed = false;
  std::string message;
  RunSweepSetupStep(function,
                    [&](std::string_view text)
                    {
                      local_failed = true;
                      // A zero length requests the fixed report. MPI takes an int count.
                      if (text.size() > std::numeric_limits<int>::max())
                        return;
                      try
                      {
                        message.assign(text);
                      }
                      catch (const std::exception&)
                      {
                        message.clear();
                      }
                    });

  const int comm_size = comm.size();
  const int local_failure_rank = local_failed ? comm.rank() : comm_size;
  int failure_rank = comm_size;
  comm.all_reduce(local_failure_rank, failure_rank, mpi::op::min<int>());
  if (failure_rank == comm_size)
    return;

  int length = static_cast<int>(message.size());
  comm.broadcast(length, failure_rank);
  if (length == 0)
    throw SweepSetupError(sweep_setup_report_error);

  // All ranks must have storage before the payload broadcast.
  bool preparation_failed = false;
  std::string report;
  try
  {
    report = describe_failure() + " on rank " + std::to_string(failure_rank) + ": ";
    message.resize(length);
    report.reserve(report.size() + message.size());
  }
  catch (...)
  {
    preparation_failed = true;
  }
  const int local_preparation_failure_rank = preparation_failed ? comm.rank() : comm_size;
  int preparation_failure_rank = comm_size;
  comm.all_reduce(local_preparation_failure_rank, preparation_failure_rank, mpi::op::min<int>());
  if (preparation_failure_rank != comm_size)
    throw SweepSetupError(sweep_setup_report_error);

  comm.broadcast(message.data(), length, failure_rank);
  try
  {
    throw SweepSetupError(report.append(message));
  }
  catch (const std::bad_alloc&)
  {
    throw SweepSetupError(sweep_setup_report_error);
  }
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
