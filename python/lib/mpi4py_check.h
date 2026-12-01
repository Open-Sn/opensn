// SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#pragma once

#include <pybind11/pybind11.h>
#include <string>

namespace opensnpy
{

/**
 * Returns whether mpi4py was built with an MPI library that has OpenSn's MPI ABI. `mpi` is the
 * mpi4py.MPI module. The check compares the MPI_COMM_WORLD handle that mpi4py was compiled with to
 * OpenSn's, and calls no MPI function through mpi4py, which could crash if the ABIs differ.
 */
bool MPI4PyUsesOpenSnMPI(const pybind11::module_& mpi);

/// The first line of OpenSn's MPI_Get_library_version, which names the library and its version.
std::string OpenSnMPILibrary();

/**
 * The error message for an mpi4py that does not use OpenSn's MPI library. `problem` describes the
 * mismatch, without a final period. The message adds the MPI library that OpenSn uses and how to
 * rebuild mpi4py.
 */
std::string MPI4PyMismatchMessage(const std::string& problem);

} // namespace opensnpy
