// SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#include "python/lib/startup.h"
#include "framework/utils/error.h"
#include "petscsys.h"
#ifdef OPENSN_WITH_SLEPC
#include "slepcsys.h"
#endif
#include <mpi.h>
#include <bit>
#include <cstdint>
#include <type_traits>

namespace py = pybind11;

namespace opensnpy
{

namespace
{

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

} // namespace

bool
MPI4PyUsesOpenSnMPI(const py::module_& mpi)
{
  // Comm.handle is new in mpi4py 4.0. MPI._handleof, in 3.1 and later, reads the same value.
  const py::object comm_world = mpi.attr("COMM_WORLD");
  const py::object handle = py::hasattr(comm_world, "handle") ? comm_world.attr("handle")
                                                              : mpi.attr("_handleof")(comm_world);
  if (handle.cast<std::uintptr_t>() != HandleValue(MPI_COMM_WORLD))
    return false;
  // MPI_Get_library_version takes no handle. In a process where OpenSn's library provides the MPI
  // functions, mpi4py's call reaches that library, and the versions are the same.
  return mpi.attr("Get_library_version")().cast<std::string>() == LibraryVersion();
}

std::string
CheckMPI4Py()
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
    const auto mpi = py::module_::import("mpi4py.MPI");
    restore();
    if (MPI4PyUsesOpenSnMPI(mpi))
      return {};
    return MPI4PyMismatchMessage("mpi4py (" + path +
                                 ") was built with a different MPI library than OpenSn");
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

std::string
OpenSnMPILibrary()
{
  // Some MPI libraries count the terminating null character in the version length.
  const auto version = LibraryVersion();
  return version.substr(0, version.find_first_of(std::string("\n\0", 2)));
}

std::string
MPI4PyMismatchMessage(const std::string& problem)
{
  return problem + ". OpenSn uses " + OpenSnMPILibrary() +
         ".\nBuild mpi4py with the MPI that built OpenSn:\n"
         "  MPI4PY_BUILD_MPICC=/path/to/mpicc python -m pip install --no-binary=mpi4py "
         "--no-cache-dir --force-reinstall mpi4py";
}

} // namespace opensnpy
