// SPDX-FileCopyrightText: 2025 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#include "python/lib/py_env.h"
#include "python/lib/startup.h"
#include "framework/logging/log.h"
#include "framework/runtime.h"
#include "framework/gpu/device_binding.h"
#include "framework/utils/memory.h"
#include "framework/utils/timer.h"
#include "framework/utils/error.h"
#include "mpi4py/mpi4py.h"
#include "petscsys.h"
#include <mpi.h>
#include <cstdlib>
#include <sstream>
#include <stdexcept>

namespace opensn
{

PyEnv::PyEnv()
{
  // check if environment is already initialized
  if (PyEnv::p_default_env)
  {
    return;
  }
  // import mpi4py and get the communicator
  ::import_mpi4py();
  py::object mpi_module = py::module::import("mpi4py.MPI");
  py::object comm_world = mpi_module.attr("COMM_WORLD");
  const auto mismatch = opensnpy::MPI4PyMismatchMessage(
    "mpi4py (" + py::module::import("mpi4py").attr("__file__").cast<std::string>() +
    ") was built with a different MPI library than OpenSn");
  OpenSnRuntimeErrorIf(not opensnpy::MPI4PyUsesOpenSnMPI(mpi_module), mismatch);
  // mpi4py uses OpenSn's MPI library, so these calls through mpi4py are safe.
  OpenSnRuntimeErrorIf(not mpi_module.attr("Is_initialized")().cast<bool>(),
                       "pyopensn: MPI is not initialized. Leave mpi4py.rc.initialize set to True, "
                       "or call MPI.Init_thread(MPI.THREAD_MULTIPLE) before importing pyopensn.");
  OpenSnRuntimeErrorIf(mpi_module.attr("Is_finalized")().cast<bool>(),
                       "pyopensn: MPI was finalized before pyopensn was imported.");
  // An mpi4py built with another library of the same ABI may have initialized that library
  // instead of OpenSn's.
  OpenSnRuntimeErrorIf(not mpi::Environment::is_initialized(), mismatch);
  mpi_comm = mpi::Communicator(*(::PyMPIComm_Get(comm_world.ptr())));
  // An exception that ends the script on one rank would leave the other ranks waiting for it, and
  // this rank waiting for them in Finalize. Report it and abort every rank, as the console does.
  const auto sys = py::module_::import("sys");
  sys.attr("excepthook") = py::cpp_function(
    [previous = py::object(sys.attr("excepthook")),
     sys](const py::object& type, const py::object& value, const py::object& traceback)
    {
      if (mpi_comm.size() == 1)
      {
        previous(type, value, traceback);
        return;
      }
      // Every rank aborts even if reporting the exception fails. If the previous hook fails,
      // Python's default hook reports the exception, as Python does when sys.excepthook raises.
      const auto attempt = [](const char* what, const auto& call)
      {
        try
        {
          call();
          return true;
        }
        catch (const std::exception& error)
        {
          log.LogAllError() << what << " failed: " << error.what();
          return false;
        }
      };
      if (not attempt("sys.excepthook", [&] { previous(type, value, traceback); }))
        attempt("sys.__excepthook__", [&] { sys.attr("__excepthook__")(type, value, traceback); });
      attempt("Flushing sys.stderr", [&] { sys.attr("stderr").attr("flush")(); });
      mpi_comm.abort(EXIT_FAILURE);
    });
  log.Log() << no_prefix << program << " version " << GetVersionStr() << "\n"
            << Timer::GetLocalDateTimeString() << " Running " << program << " with "
            << mpi_comm.size() << " processes\n"
            << "MPI library: " << opensnpy::OpenSnMPILibrary() << "\n\n";
  // check MPI threading level
  auto provided = mpi::Environment::query_thread();
  OpenSnRuntimeErrorIf(provided != mpi::ThreadSupport::MULTIPLE,
                       "pyopensn: MPI must be initialized with thread_level \"multiple\". Set "
                       "mpi4py.rc.thread_level to \"multiple\".");
  // select this rank's GPU before PETSc, which selects its GPU while it initializes
  BindDevice(mpi_comm);
  // initialize PETSc and OpenSn
  OpenSnRuntimeErrorIf(not opensnpy::InitializePETSc(), "pyopensn: PETSc failed to initialize.");
  log.SetColorEnabled(false);
  Initialize();
  // Last, so that MPI_Finalize stops the run only while this environment is active.
  opensnpy::StopRunIfInputFinalizesMPI();
}

PyEnv::~PyEnv()
{
  // Finalize the run
  Finalize();
  ::PetscFinalize();
  // mpi4py finalizes MPI after Python exits.
  opensnpy::AllowMPIFinalize();
  // Flush Caliper report
  cali_mgr.flush();
  // Print memory usage and execution time
  std::ostringstream summary;
  summary << "\n";
  if (const auto total_peak_bytes = GetTotalPeakMemoryUsageBytes())
    summary << "Total peak host memory usage: " << static_cast<double>(*total_peak_bytes) / 1.0e9
            << " GB\n";
  // terminal-output-ok: the end-of-run summary prints the run time without the log prefix.
  summary << "Elapsed execution time: " << program_timer.GetTimeString() << "\n"
          << Timer::GetLocalDateTimeString() << " " << program << " finished execution";
  log.Log() << no_prefix << summary.str();
}

std::unique_ptr<PyEnv> PyEnv::p_default_env{};

} // namespace opensn
