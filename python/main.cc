// SPDX-FileCopyrightText: 2024 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#include "python/lib/py_app.h"
#include "python/lib/startup.h"
#include "framework/gpu/device_binding.h"
#include "mpicpp-lite/mpicpp-lite.h"
#include "petsc.h"
#include <cstdlib>
#include <exception>
#include <iostream>
#include <optional>

namespace mpi = mpicpp_lite;

int
main(int argc, char** argv) // NOLINT(bugprone-exception-escape)
{
  // Python starts before MPI, so that mpi4py is imported and checked while MPI is not initialized
  // and the import calls no MPI function that could crash. Python stops before PETSc and MPI, so
  // that the Python objects that hold OpenSn objects are destroyed while PETSc and MPI are active.
  py::initialize_interpreter();
  auto startup_error = opensnpy::CheckMPI4Py();
  // Code that Python runs while it starts may initialize MPI. The console must initialize MPI
  // itself, so that it finalizes MPI after PETSc.
  if (startup_error.empty() and mpi::Environment::is_initialized())
    startup_error = "MPI was initialized before the console initialized it, for example by "
                    "sitecustomize, usercustomize, or a .pth file that Python ran at startup";

  std::optional<mpi::Environment> env;
  try
  {
    env.emplace(argc, argv, mpi::ThreadSupport::MULTIPLE);
  }
  catch (const std::exception&)
  {
    // MPI is initialized, without MPI_THREAD_MULTIPLE.
    if (mpi::Communicator().rank() == 0)
      std::cerr << "The MPI library does not provide thread level MPI_THREAD_MULTIPLE, which "
                   "OpenSn requires"
                << std::endl;
    mpi::Communicator().abort(EXIT_FAILURE);
  }

  int retval = EXIT_FAILURE;
  bool petsc_initialized = false;
  try
  {
    if (not startup_error.empty())
    {
      if (mpi::Communicator().rank() == 0)
        std::cerr << startup_error << std::endl;
    }
    else
    {
      // Before PETSc, which selects its GPU while it initializes. A failure fails every rank.
      opensn::BindDevice(MPI_COMM_WORLD);
      petsc_initialized = opensnpy::InitializePETSc();
      if (petsc_initialized)
      {
        opensnpy::PyApp app(MPI_COMM_WORLD); // NOLINT(bugprone-casting-through-void)
        retval = app.Run(argc, argv);
      }
    }
  }
  catch (const std::exception& error)
  {
    std::cerr << error.what() << '\n';
  }
  catch (...)
  {
    std::cerr << "Unknown fatal error\n";
  }

  py::finalize_interpreter();
  if (petsc_initialized)
    PetscFinalize();
  return retval;
}
