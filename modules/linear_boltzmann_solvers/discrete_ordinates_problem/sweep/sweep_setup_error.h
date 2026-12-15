// SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#pragma once

#include "framework/runtime.h"
#include "framework/logging/log.h"
#include <exception>
#include <string_view>

namespace opensn::detail
{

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
