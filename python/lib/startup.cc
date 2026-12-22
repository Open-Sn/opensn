// SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#include "python/lib/startup.h"
#include "framework/logging/log.h"
#include "framework/runtime.h"
#include "framework/utils/error.h"
#include "mpicpp-lite/mpicpp-lite.h"
#include "petscsys.h"
#ifdef OPENSN_WITH_SLEPC
#include "slepcsys.h"
#endif
#include <pybind11/eval.h>
#include <mpi.h>
#include <bit>
#include <cstdint>
#include <cstdlib>
#include <exception>
#include <string>
#include <type_traits>

namespace py = pybind11;

namespace opensnpy
{

namespace
{

/// Whether the program lets MPI_Finalize proceed.
bool&
MPIFinalizeAllowed()
{
  static bool allowed = false;
  return allowed;
}

/// Flushes Python's standard streams, if Python runs, and returns the error if that fails.
std::string
FlushPythonStreams() noexcept
{
  if (Py_IsInitialized() == 0)
    return {};
  try
  {
    py::gil_scoped_acquire gil;
    py::exec("import sys; sys.stdout.flush(); sys.stderr.flush()");
    return {};
  }
  catch (const std::exception& error)
  {
    return std::string(error.what()) + "\n";
  }
}

/// The MPI_COMM_SELF attribute delete function that StopRunIfInputFinalizesMPI registers.
int
StopRunOnMPIFinalize(MPI_Comm /*comm*/, int /*keyval*/, void* /*value*/, void* /*extra*/) noexcept
{
  if (MPIFinalizeAllowed())
    return MPI_SUCCESS;
  // The input's last output comes first.
  opensn::log.LogAllError() << FlushPythonStreams()
                            << "The input finalized MPI, for example with MPI.Finalize(). OpenSn "
                               "finalizes MPI itself, after it destroys the input's objects and "
                               "finalizes PETSc, which need MPI. Remove the call from the input.";
  AbortRun();
  return MPI_SUCCESS;
}

/// An MPI handle as an integer, as mpi4py reports handles. MPICH-derived libraries define handles
/// as integers, Open MPI as pointers.
template <typename Handle>
std::uintptr_t
HandleValue(Handle handle)
{
  if constexpr (std::is_pointer_v<Handle>)
    return std::bit_cast<std::uintptr_t>(handle);
  else
    return static_cast<std::uintptr_t>(handle);
}

/// OpenSn's MPI_Get_library_version, which may be called before MPI is initialized.
std::string
LibraryVersion()
{
  std::string version(MPI_MAX_LIBRARY_VERSION_STRING, '\0');
  int length = 0;
  // mpicpp-lite does not wrap MPI_Get_library_version, which may be called before MPI_Init.
  OpenSnMPICall(MPI_Get_library_version(version.data(), &length));
  version.resize(length);
  return version;
}

/// The first line of an MPI_Get_library_version string, which names the library and its version.
/// Some MPI libraries count the terminating null character in the version length.
std::string
FirstLine(const std::string& version)
{
  return version.substr(0, version.find_first_of(std::string("\n\0", 2)));
}

/// The error message for an mpi4py that does not use OpenSn's MPI library. `problem` describes the
/// mismatch, without a final period. The message adds the MPI library that OpenSn uses and how to
/// rebuild mpi4py.
std::string
MPI4PyMismatchMessage(const std::string& problem)
{
  return problem + ". OpenSn uses " + FirstLine(LibraryVersion()) +
         ".\nBuild mpi4py with the MPI that built OpenSn:\n"
         "  MPI4PY_BUILD_MPICC=/path/to/mpicc python -m pip install --no-binary=mpi4py "
         "--no-cache-dir --force-reinstall mpi4py";
}

} // namespace

void
AbortRun() noexcept
{
  if (const auto error = FlushPythonStreams(); not error.empty())
    opensn::log.LogAllError() << "Flushing Python's output failed: " << error;
  opensn::AbortRun(EXIT_FAILURE);
}

std::string
ImportMPI4Py()
{
  // Code that Python runs while it starts can import mpi4py.MPI. mpi4py has then read its options,
  // so the settings below come too late, and by default it has initialized MPI and finalizes it
  // before PETSc.
  if (py::module_::import("sys").attr("modules").contains("mpi4py.MPI"))
    return "mpi4py.MPI was imported before the console imported it, for example by sitecustomize, "
           "usercustomize, or a .pth file that Python ran at startup. The console initializes and "
           "finalizes MPI, and must import mpi4py first";

  // mpi4py reads MPI4PY_RC_<NAME> when mpi4py.MPI is imported, and a variable that is set overrides
  // the rc attribute of that name. The console initializes and finalizes MPI, so these variables
  // are removed while mpi4py.MPI is imported and restored afterwards for the processes the input
  // starts.
  const py::object environ = py::module_::import("os").attr("environ");
  py::dict saved;
  for (const char* name : {"MPI4PY_RC_INITIALIZE", "MPI4PY_RC_FINALIZE", "MPI4PY_RC_ERRORS"})
    if (environ.contains(name))
      saved[name] = environ.attr("pop")(name);
  const auto restore = [&environ, &saved] { environ.attr("update")(saved); };

  std::string path;
  try
  {
    const auto mpi4py = py::module_::import("mpi4py");
    const py::object rc = mpi4py.attr("rc");
    rc.attr("initialize") = false;
    rc.attr("finalize") = false;
    // mpi4py leaves the error handlers alone. PETSc sets MPI_ERRORS_RETURN on MPI_COMM_WORLD, and
    // MPI_COMM_SELF keeps MPI_ERRORS_ARE_FATAL.
    rc.attr("errors") = "default";
    path = mpi4py.attr("__file__").cast<std::string>();
    py::module_::import("mpi4py.MPI");
    restore();
    return {};
  }
  catch (const py::error_already_set& error)
  {
    restore();
    // Without mpi4py, or with an mpi4py.MPI that cannot be loaded, an input that imports it reports
    // why.
    if (error.matches(PyExc_ImportError))
      return {};
    return "Importing mpi4py" + (path.empty() ? std::string() : " (" + path + ")") +
           " failed: " + error.what();
  }
}

std::string
CheckMPI4PyUsesOpenSnMPI()
{
  std::string path;
  try
  {
    const py::object modules = py::module_::import("sys").attr("modules");
    if (not modules.contains("mpi4py.MPI"))
      return {};
    const py::object mpi4py_mpi = modules["mpi4py.MPI"];
    path = py::module_::import("mpi4py").attr("__file__").cast<std::string>();
    const auto mismatch = [&path](const std::string& problem)
    { return MPI4PyMismatchMessage("mpi4py (" + path + ") " + problem); };

    // The MPI_COMM_WORLD handle is a constant that mpi4py was compiled with. It differs for a
    // library of another ABI, and for another Open MPI library, whose handles are addresses in the
    // library. Reading it calls no MPI function. Comm.handle is new in mpi4py 4.0. MPI._handleof,
    // in 3.1 and later, reads the same value.
    const py::object comm_world = mpi4py_mpi.attr("COMM_WORLD");
    const py::object handle = py::hasattr(comm_world, "handle")
                                ? comm_world.attr("handle")
                                : mpi4py_mpi.attr("_handleof")(comm_world);
    if (handle.cast<std::uintptr_t>() != HandleValue(MPI_COMM_WORLD))
      return mismatch("was built with a different MPI library than OpenSn");

    // The calls below take no handle, so they are safe with any library. With one MPI library in
    // the process, mpi4py's calls reach it, and mpi4py and OpenSn get the same answers, whatever
    // release of the library mpi4py was built with.
    const auto version = mpi4py_mpi.attr("Get_library_version")().cast<std::string>();
    if (version != LibraryVersion())
      return mismatch("calls a second MPI library, " + FirstLine(version));
    const bool initialized = mpi4py_mpi.attr("Is_initialized")().cast<bool>();
    if (initialized != mpicpp_lite::Environment::is_initialized())
      return mismatch(
        initialized ? "calls a second MPI library, which is initialized, while OpenSn's is not"
                    : "calls a second MPI library, which is not initialized, while OpenSn's is");
    return {};
  }
  catch (const std::exception& error)
  {
    return "Checking mpi4py" + (path.empty() ? std::string() : " (" + path + ")") +
           " failed: " + error.what();
  }
}

bool
InitializePETSc()
{
  if (PetscOptionsSetValue(nullptr, "-options_left", "0") != PETSC_SUCCESS or
      PetscOptionsInsertString(nullptr, "-no_signal_handler") != PETSC_SUCCESS)
    return false;
#ifdef OPENSN_WITH_SLEPC
  // SLEPc initializes PETSc, and SlepcFinalize finalizes it.
  return SlepcInitializeNoArguments() == PETSC_SUCCESS;
#else
  return PetscInitializeNoArguments() == PETSC_SUCCESS;
#endif
}

void
FinalizePETSc()
{
#ifdef OPENSN_WITH_SLEPC
  SlepcFinalize();
#else
  PetscFinalize();
#endif
}

void
StopRunIfInputFinalizesMPI()
{
  // MPI deletes the attributes of MPI_COMM_SELF first when it is finalized, which calls the delete
  // function. Freeing the key now leaves the attribute, which MPI frees when it deletes it.
  int keyval = MPI_KEYVAL_INVALID;
  OpenSnMPICall(
    MPI_Comm_create_keyval(MPI_COMM_NULL_COPY_FN, StopRunOnMPIFinalize, &keyval, nullptr));
  OpenSnMPICall(MPI_Comm_set_attr(MPI_COMM_SELF, keyval, nullptr));
  OpenSnMPICall(MPI_Comm_free_keyval(&keyval));
}

void
AllowMPIFinalize()
{
  MPIFinalizeAllowed() = true;
}

std::string
OpenSnMPILibrary()
{
  return FirstLine(LibraryVersion());
}

} // namespace opensnpy
