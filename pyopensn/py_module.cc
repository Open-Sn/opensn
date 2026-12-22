// SPDX-FileCopyrightText: 2025 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#include "python/lib/py_wrappers.h"
#include "python/lib/py_env.h"
#include "framework/runtime.h"
#include "petsc.h"
#include <memory>
#include <utility>

PYBIND11_MODULE(pyopensn, pyopensn)
{
  using namespace opensn;

  // Environment
  if (not PyEnv::p_default_env)
  {
    PyEnv::p_default_env = std::make_unique<PyEnv>().release();
    ::Py_AtExit(
      []() noexcept
      { const std::unique_ptr<PyEnv> env(std::exchange(PyEnv::p_default_env, nullptr)); });
  }

  py_pyopensn(pyopensn);
}
