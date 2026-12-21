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

/**
 * Run a setup step and abort if a rank fails after its peers can enter an MPI operation.
 *
 * \tparam Function Setup callable type.
 * \param function Setup step to run.
 * \param phase Phase name used in the error message.
 * \param comm Communicator to abort after a failure.
 * \param activity Additional text identifying the failing activity.
 */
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

/**
 * Run collective work and abort on failure because peers may be in an MPI call.
 *
 * \tparam Function Collective callable type.
 * \param function Collective sequence to run.
 * \param phase Phase name used in the error message.
 * \param comm Communicator to abort after a failure.
 */
template <typename Function>
void
RunSweepCollectiveSequence(const Function& function,
                           std::string_view phase,
                           const mpi::Communicator& comm = mpi_comm)
{
  RunSweepStepOrAbort(function, phase, comm, " during MPI exchange");
}

} // namespace opensn::detail
