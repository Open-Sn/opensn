// SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#pragma once

#include "mpicpp-lite/mpicpp-lite.h"
#include <functional>

namespace mpi = mpicpp_lite;

namespace opensnpy
{

/**
 * Runs a console program, such as opensn or an application built on the console, and returns its
 * exit status. A program's main returns RunConsole<App>(argc, argv).
 *
 * RunConsole starts Python, checks mpi4py, initializes MPI with MPI_THREAD_MULTIPLE, selects each
 * rank's GPU, and initializes PETSc, in that order. If a start-up check fails on any rank, the
 * lowest-numbered rank that failed reports it and every rank returns a failure. Otherwise `run` is
 * called with MPI_COMM_WORLD and the command-line arguments. Python then stops, then PETSc, then
 * MPI, so that the Python objects that hold OpenSn objects are destroyed while PETSc and MPI are
 * active. Until then, an input that finalizes MPI stops the run with an error (see
 * StopRunIfInputFinalizesMPI). An exception that `run` throws is reported on its rank, and the
 * job aborts on every rank, because the other ranks may wait for that rank in a collective.
 *
 * Call it once, from main, before anything else starts Python, MPI, or PETSc.
 */
int RunConsole(int argc,
               char** argv,
               const std::function<int(const mpi::Communicator&, int, char**)>& run);

/**
 * Runs the console program whose application class is App: PyApp, or a class derived from it whose
 * constructor takes the communicator. An application that only adds classes uses PyApp and
 * registers its module with PYBIND11_EMBEDDED_MODULE.
 */
template <typename App>
int
RunConsole(int argc, char** argv)
{
  return RunConsole(argc,
                    argv,
                    [](const mpi::Communicator& comm, int app_argc, char** app_argv)
                    {
                      App app(comm);
                      return app.Run(app_argc, app_argv);
                    });
}

} // namespace opensnpy
