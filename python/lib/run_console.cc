// SPDX-FileCopyrightText: 2024 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#include "python/lib/run_console.h"
#include "python/lib/startup.h"
#include "framework/gpu/device_binding.h"
#include "framework/logging/log.h"
#include "petsc.h"
#include <pybind11/embed.h>
#include <cstdlib>
#include <exception>
#include <optional>
#include <string>

namespace py = pybind11;

namespace opensnpy
{

int
RunConsole(int argc,
           char** argv,
           const std::function<int(const mpi::Communicator&, int, char**)>& run)
{
  // Python starts before MPI, so that mpi4py is imported and checked while MPI is not initialized
  // and the import calls no MPI function that could crash. Python stops before PETSc and MPI, so
  // that the Python objects that hold OpenSn objects are destroyed while PETSc and MPI are active.
  py::initialize_interpreter();
  // Code that Python runs while it starts may initialize MPI. The console must initialize MPI
  // itself, so that it finalizes MPI after PETSc. With MPI initialized, importing mpi4py calls MPI,
  // so mpi4py is not imported.
  auto startup_error =
    mpi::Environment::is_initialized()
      ? std::string("MPI was initialized before the console initialized it, for example by "
                    "sitecustomize, usercustomize, or a .pth file that Python ran at startup")
      : ImportMPI4Py();

  std::optional<mpi::Environment> env;
  try
  {
    env.emplace(argc, argv, mpi::ThreadSupport::MULTIPLE);
  }
  catch (const std::exception&)
  {
    // MPI is initialized, without MPI_THREAD_MULTIPLE.
    opensn::log.Log0Error() << "The MPI library does not provide thread level MPI_THREAD_MULTIPLE, "
                               "which OpenSn requires";
    mpi::Communicator().abort(EXIT_FAILURE);
  }

  // The console finalizes MPI itself, after the input's objects and PETSc.
  StopRunIfInputFinalizesMPI();

  // With MPI initialized, the mpi4py that the console imported must call the library that the
  // console initialized.
  if (startup_error.empty())
    startup_error = CheckMPI4PyUsesOpenSnMPI();

  // The ranks may fail the checks differently, for example if Python starts differently on some of
  // them. Every rank takes the same path, and the lowest-numbered rank that failed reports its
  // error.
  const mpi::Communicator world;
  int first_failed = world.size();
  world.all_reduce(
    startup_error.empty() ? world.size() : world.rank(), first_failed, mpi::op::min<int>());

  int retval = EXIT_FAILURE;
  bool petsc_initialized = false;
  try
  {
    if (first_failed < world.size())
    {
      if (world.rank() == first_failed)
        opensn::log.LogAllError() << startup_error;
    }
    else
    {
      // Before PETSc, which selects its GPU while it initializes. A failure fails every rank.
      opensn::BindDevice(MPI_COMM_WORLD);
      petsc_initialized = InitializePETSc();
      if (petsc_initialized)
        retval = run(world, argc, argv);
    }
  }
  // An exception can end the program on some ranks only, while the others wait for them in a
  // collective, so every rank stops, as for an error in the input.
  catch (const std::exception& error)
  {
    opensn::log.LogAllError() << opensn::no_prefix << error.what();
    world.abort(EXIT_FAILURE);
  }
  catch (...)
  {
    opensn::log.LogAllError() << opensn::no_prefix << "Unknown fatal error";
    world.abort(EXIT_FAILURE);
  }

  py::finalize_interpreter();
  if (petsc_initialized)
    PetscFinalize();
  AllowMPIFinalize();
  return retval;
}

} // namespace opensnpy
