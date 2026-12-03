// SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#include "python/lib/py_wrappers.h"
#include "config.h"
#include <functional>

namespace opensn
{

void
py_pyopensn(py::module& pyopensn, const std::function<void()>& finalize)
{
  pyopensn.doc() = "Python interface for OpenSn.";
  pyopensn.attr("__version__") = PROJECT_VERSION;
  py_context(pyopensn, finalize);
  py_math(pyopensn);
  py_aquad(pyopensn);
  py_mesh(pyopensn);
  py_logvol(pyopensn);
  py_source(pyopensn);
  py_xs(pyopensn);
  py_ffunc(pyopensn);
#ifdef OPENSN_WITH_PRECICE
  py_coupling(pyopensn);
#endif
  py_response(pyopensn);
  py_solver(pyopensn);
  py_post(pyopensn);
}

} // namespace opensn
