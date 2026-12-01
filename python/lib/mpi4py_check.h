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

/**
 * The error message for an mpi4py that does not use OpenSn's MPI library. `mpi4py_path` names the
 * mpi4py installation. `import_error`, if not empty, is the error that importing mpi4py.MPI raised.
 */
std::string MPI4PyMismatchMessage(const std::string& mpi4py_path,
                                  const std::string& import_error = {});

} // namespace opensnpy
