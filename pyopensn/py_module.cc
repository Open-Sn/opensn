// SPDX-FileCopyrightText: 2025 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#include "python/lib/py_wrappers.h"
#include "python/lib/py_env.h"
#include "framework/runtime.h"
#include "petsc.h"

PYBIND11_MODULE(pyopensn, pyopensn)
{
  using namespace opensn;

  // Environment
  if (not PyEnv::p_default_env)
  {
    PyEnv::p_default_env = std::make_unique<PyEnv>();
    ::Py_AtExit([]() noexcept { PyEnv::p_default_env.reset(); });
  }

  py_pyopensn(pyopensn, [] { PyEnv::p_default_env.reset(); });
}
