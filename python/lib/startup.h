// SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#pragma once

#include <pybind11/pybind11.h>
#include <string>

namespace opensnpy
{

/**
 * Returns whether mpi4py uses OpenSn's MPI library. `mpi` is the mpi4py.MPI module. The check
 * compares the MPI_COMM_WORLD handle that mpi4py was compiled with to OpenSn's, which differs for a
 * library of another ABI, and the MPI_Get_library_version strings that mpi4py and OpenSn get in
 * this process, which differ if mpi4py calls a second library of another version. With one library
 * in the process, both calls reach it, so an mpi4py built with another release of the library
 * passes. It calls no MPI function with a handle through mpi4py, which could crash if the ABIs
 * differ, and works before MPI is initialized. CheckMPI4PyAfterInit finds a second library of the
 * same version.
 */
bool MPI4PyUsesOpenSnMPI(const pybind11::module_& mpi);

/**
 * Imports mpi4py, if it is installed, in a program that embeds Python, and checks that it uses
 * OpenSn's MPI library. Call it after the interpreter starts and before MPI is initialized. While
 * MPI is not initialized, the import calls no MPI function with a handle, so an mpi4py built with
 * another MPI library cannot crash it. mpi4py is set up to leave MPI to the program: it does not
 * initialize or finalize MPI or set error handlers.
 *
 * Returns an error message if mpi4py cannot be used, or was imported before this call, or an empty
 * string if it can be used or is not installed. Every process returns the same result.
 */
std::string CheckMPI4Py();

/**
 * Checks, after the console initializes MPI, that the mpi4py that CheckMPI4Py imported calls the
 * MPI library that the console initialized. A second MPI library in the process reports that it is
 * not initialized. mpi4py loads one when it was built with a library that has another file name,
 * such as the build of the same MPI release for another compiler, which CheckMPI4Py cannot tell
 * apart. Whether mpi4py's calls then reach the second library depends on how the platform binds
 * symbols, and the check tests the library that they reach. MPI_Initialized takes no handle, so
 * the call is safe with any library.
 *
 * Returns an error message if mpi4py calls another library, or an empty string if it calls the
 * console's or was not imported.
 */
std::string CheckMPI4PyAfterInit();

/**
 * Initializes PETSc after MPI, in the console and in the module. PETSc installs no signal handlers,
 * which would replace Python's, and does not report unused options. Returns false if PETSc fails,
 * after PETSc reports why.
 */
bool InitializePETSc();

/**
 * Makes MPI_Finalize stop the run with an error until AllowMPIFinalize is called. The console and
 * the module finalize OpenSn, PETSc, and MPI themselves, after the input's objects are destroyed.
 * An input that finalizes MPI, for example with MPI.Finalize(), would leave those objects, PETSc,
 * and OpenSn to call MPI after it is finalized. MPI calls the check when MPI_Finalize begins, while
 * MPI still works, so every rank that finalizes MPI reports the error and the job aborts. Call it
 * once, after MPI is initialized.
 */
void StopRunIfInputFinalizesMPI();

/**
 * Aborts every rank with exit code EXIT_FAILURE after an error. The console and the module call it
 * after they report the error. It flushes Python's output and then calls opensn::AbortRun, which
 * flushes the output of C++ and C and waits before it aborts.
 */
void AbortRun() noexcept;

/// Lets MPI_Finalize proceed. A program calls it before it finalizes MPI itself.
void AllowMPIFinalize();

/// The first line of OpenSn's MPI_Get_library_version, which names the library and its version.
std::string OpenSnMPILibrary();

/**
 * The error message for an mpi4py that does not use OpenSn's MPI library. `problem` describes the
 * mismatch, without a final period. The message adds the MPI library that OpenSn uses and how to
 * rebuild mpi4py.
 */
std::string MPI4PyMismatchMessage(const std::string& problem);

} // namespace opensnpy
