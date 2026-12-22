// SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#pragma once

#include <pybind11/pybind11.h>
#include <string>

namespace opensnpy
{

/**
 * Imports mpi4py, if it is installed, in a program that embeds Python. Call it after the
 * interpreter starts and before MPI is initialized. While MPI is not initialized, the import calls
 * no MPI function with a handle, so an mpi4py built with another MPI library cannot crash it.
 * mpi4py is set up to leave MPI to the program: it does not initialize or finalize MPI or set error
 * handlers. Once the program has initialized MPI, CheckMPI4PyUsesOpenSnMPI checks mpi4py.
 *
 * Returns an error message if mpi4py.MPI was imported before this call or its import fails with an
 * error other than ImportError, or an empty string if it was imported or cannot be imported.
 */
std::string ImportMPI4Py();

/**
 * Checks that mpi4py, if mpi4py.MPI has been imported, calls OpenSn's MPI library. The console
 * calls it after it initializes MPI, and the module when it is imported, after mpi4py initializes
 * MPI. It compares, in this order:
 *
 * - the MPI_COMM_WORLD handle that mpi4py was compiled with to OpenSn's, which differs for a
 *   library of another ABI,
 * - the MPI_Get_library_version strings that mpi4py and OpenSn get, which differ if mpi4py calls a
 *   second library of another version, and
 * - whether mpi4py and OpenSn report MPI as initialized, which differs if mpi4py calls a second
 *   library of the same version.
 *
 * With one MPI library in the process, mpi4py's calls reach it, so an mpi4py built with another
 * release of the library passes. A second library is loaded when mpi4py was built with a library
 * of another file name, such as the build of the same MPI release for another compiler. Whether
 * mpi4py's calls then reach it depends on how the platform binds symbols, and the check tests the
 * library that they reach. It calls no MPI function with a handle through mpi4py, which could crash
 * if the ABIs differ. Call it when MPI is initialized in at least one of the libraries, so that the
 * last comparison can find a second library.
 *
 * Returns an error message that names the mpi4py, the problem, and the MPI library that OpenSn
 * uses, or an empty string if mpi4py calls OpenSn's library or was not imported.
 */
std::string CheckMPI4PyUsesOpenSnMPI();

/**
 * Initializes PETSc after MPI, in the console and in the module, and SLEPc in a build with SLEPc.
 * PETSc installs no signal handlers, which would replace Python's, and does not report unused
 * options. Returns false if PETSc or SLEPc fails, after it reports why.
 */
bool InitializePETSc();

/// Finalizes what InitializePETSc initialized.
void FinalizePETSc();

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

} // namespace opensnpy
