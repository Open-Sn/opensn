// SPDX-FileCopyrightText: 2025 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#pragma once

#include <pybind11/pybind11.h>
#include <pybind11/iostream.h>

namespace py = pybind11;

namespace opensn
{

/// Environment initializer and finalizer for OpenSn.
class PyEnv
{
public:
  PyEnv();

  ~PyEnv();

  /**
   * Default environment. Only the function that the module registers with Py_AtExit destroys it.
   * It is a plain pointer because MPI_Abort may call exit(), which destroys static objects. A smart
   * pointer would then finalize the run, and so call MPI after the abort.
   */
  static PyEnv* p_default_env;
};

} // namespace opensn
