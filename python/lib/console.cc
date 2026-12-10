// SPDX-FileCopyrightText: 2025 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#include "python/lib/console.h"
#include "python/lib/py_wrappers.h"
#include "framework/utils/utils.h"
#include "framework/logging/log.h"
#include "framework/runtime.h"
#include <pybind11/stl.h>
#include <cstddef>
#include <cstdlib>
#include <functional>
#include <iostream>
#include <map>
#include <regex>
#include <sstream>
#include <stdexcept>
#include <tuple>
#include <utility>
#include <vector>

using namespace opensn;
namespace py = pybind11;

namespace opensnpy
{

// Programs that run inputs with the console, such as opensn, provide pyopensn as a built-in module,
// built from the bindings that the Python module uses, so that their inputs import OpenSn as module
// inputs do. They do not load the Python module. Python finds built-in modules before it searches
// its path, so an installed module is not imported. This registration must precede the interpreter.
// The module does not link libopensnpy, which holds the console, so it never contains it.
PYBIND11_EMBEDDED_MODULE(pyopensn, pyopensn)
{
  // The console finalizes OpenSn after the input ends, so pyopensn.context.Finalize does nothing.
  opensn::py_pyopensn(pyopensn, {});
}

Console& console = Console::GetInstance();

void
Console::DefineLegacyNames()
{
  // Earlier consoles defined these names in the input's globals, and did not provide pyopensn.
  // They are still defined, in the order those consoles defined them, so that inputs written for
  // them run. Of pyopensn.context, they defined only the logging functions. pyopensn.coupling
  // exists only in builds with preCICE.
  const auto pyopensn = py::module_::import("pyopensn");
  auto globals = py::module_::import("__main__").attr("__dict__");
  for (const char* name : {"Log", "LogWarning", "LogError"})
  {
    globals[name] = pyopensn.attr("context").attr(name);
    legacy_names_[name] = "context";
  }
  for (const char* submodule : {"math",
                                "aquad",
                                "mesh",
                                "logvol",
                                "source",
                                "xs",
                                "fieldfunc",
                                "coupling",
                                "response",
                                "solver",
                                "post"})
    if (py::hasattr(pyopensn, submodule))
      DefineLegacyNames(submodule);
  globals["opensn_console"] = true;
}

void
Console::DefineLegacyNames(const std::string& submodule)
{
  auto globals = py::module_::import("__main__").attr("__dict__");
  const py::dict members = py::module_::import("pyopensn").attr(submodule.c_str()).attr("__dict__");
  for (const auto& [key, value] : members)
  {
    const auto name = key.cast<std::string>();
    if (name.starts_with("_"))
      continue;
    globals[key] = value;
    legacy_names_[name] = submodule;
  }
}

void
Console::BindModule(const std::string& submodule,
                    const std::function<void(py::module&)>& bind_function)
{
  auto pyopensn = py::module_::import("pyopensn");
  auto module = py::hasattr(pyopensn, submodule.c_str())
                  ? pyopensn.attr(submodule.c_str()).cast<py::module_>()
                  : pyopensn.def_submodule(submodule.c_str());
  bind_function(module);
  DefineLegacyNames(submodule);
}

void
Console::BindModule(const std::function<void(py::module&)>& bind_function)
{
  py::module main = py::module::import("__main__");
  bind_function(main);
}

void
Console::WarnDeprecatedUse(const std::string& input_filename) const
{
  // Names that the input loads but never binds, by assignment, import, definition, or parameter,
  // can only come from the globals that DefineLegacyNames defines. A star import binds names that
  // cannot be listed, so the names are not checked then.
  static const char* const finder = R"(
import ast

def find(path, names):
    with open(path, encoding="utf-8") as source:
        tree = ast.parse(source.read(), path)
    checks_console = False
    star_import = False
    loaded = set()
    bound = set()
    for node in ast.walk(tree):
        if isinstance(node, ast.Name):
            checks_console = checks_console or node.id == "opensn_console"
            (loaded if isinstance(node.ctx, ast.Load) else bound).add(node.id)
        elif isinstance(node, ast.Constant):
            checks_console = checks_console or node.value == "opensn_console"
        elif isinstance(node, (ast.Import, ast.ImportFrom)):
            for alias in node.names:
                star_import = star_import or alias.name == "*"
                bound.add(alias.asname or alias.name.split(".")[0])
        elif isinstance(node, (ast.FunctionDef, ast.AsyncFunctionDef, ast.ClassDef)):
            bound.add(node.name)
        elif isinstance(node, ast.arg):
            bound.add(node.arg)
        elif isinstance(node, ast.ExceptHandler) and node.name:
            bound.add(node.name)
    unimported = [] if star_import else sorted((loaded - bound) & set(names))
    return checks_console, unimported
)";
  bool checks_console = false;
  std::vector<std::string> unimported;
  try
  {
    py::dict scope;
    py::exec(finder, scope);
    py::list names;
    for (const auto& [name, submodule] : legacy_names_)
      names.append(name);
    std::tie(checks_console, unimported) =
      scope["find"](input_filename, names).cast<std::pair<bool, std::vector<std::string>>>();
  }
  catch (const py::error_already_set&)
  {
    // The input does not parse, or cannot be read. Running it reports the error.
    return;
  }
  if (checks_console)
    opensn::log.Log0Warning()
      << "The input checks for opensn_console, which is deprecated. The console provides "
         "pyopensn, so inputs import from pyopensn in the console as in the module, without the "
         "check. The console will stop defining opensn_console in a future release.";
  if (not unimported.empty())
  {
    std::map<std::string, std::vector<std::string>> imports;
    for (const auto& name : unimported)
      imports[legacy_names_.at(name)].push_back(name);
    std::ostringstream message;
    message << "The input uses OpenSn names without importing them, which is deprecated. Import "
               "them from pyopensn, as in the module:";
    for (const auto& [submodule, names] : imports)
    {
      message << "\n  from pyopensn." << submodule << " import ";
      for (std::size_t i = 0; i < names.size(); ++i)
        message << (i == 0 ? "" : ", ") << names[i];
    }
    message << "\nThe console will stop defining these names in a future release.";
    opensn::log.Log0Warning() << message.str();
  }
}

void
Console::ExitIfMPIFinalized(bool root, const char* error)
{
  if (not mpi::Environment::is_finalized())
    return;
  // std::_Exit does not flush Python's streams, so the input's last output is flushed first.
  std::ostringstream message;
  try
  {
    py::exec("import sys; sys.stdout.flush(); sys.stderr.flush();");
  }
  catch (const py::error_already_set& flush_error)
  {
    message << flush_error.what() << "\n";
  }
  std::cout << std::flush;
  if (error != nullptr)
    message << error << "\n";
  if (root)
    message << "The input finalized MPI, for example with MPI.Finalize(). The console finalizes "
               "MPI after the input ends, and after it destroys the input's objects and "
               "finalizes PETSc, which need MPI. Remove the call from the input.\n";
  // terminal-output-ok: MPI is finalized, and the logger calls MPI.
  std::cerr << message.str() << std::flush;
  std::_Exit(EXIT_FAILURE);
}

void
Console::InitConsole()
{
  assert(Py_IsInitialized());

  for (const auto& command : command_buffer_)
  {
    try
    {
      py::exec(command);
      py::exec("import sys; sys.stdout.flush(); sys.stderr.flush();");
      std::cout << std::flush;
      std::cerr << std::flush;
    }
    catch (const py::error_already_set& e)
    {
      opensn::log.LogAllError() << e.what();
      opensn::mpi_comm.abort(EXIT_FAILURE);
    }
  }
}

void
Console::ExecuteFile(const std::string& input_filename) const
{
  const bool root = opensn::mpi_comm.rank() == 0;
  if (root)
    WarnDeprecatedUse(input_filename);
  try
  {
    py::eval_file(input_filename);
    py::exec("import sys; sys.stdout.flush(); sys.stderr.flush();");
    std::cout << std::flush;
    std::cerr << std::flush;
    ExitIfMPIFinalized(root);
    ReleaseInputObjects();
  }
  catch (const py::error_already_set& e)
  {
    // The logger and the abort call MPI, so an error after the input finalized MPI is reported
    // without them.
    ExitIfMPIFinalized(root, e.what());
    opensn::log.LogAllError() << e.what();
    opensn::mpi_comm.abort(EXIT_FAILURE);
  }
}

void
Console::ReleaseInputObjects()
{
  // An object the input creates can keep a Python callable in C++, such as the strength function of
  // a source. The callable refers to the input's globals, which refer to the object. Python's
  // collector cannot follow the reference held in C++, so this cycle is never collected and the
  // interpreter never destroys these objects. Deleting the input's names breaks every such cycle.
  // The names are deleted in the order the input created them, so every rank destroys its objects
  // in the same order, and while OpenSn, PETSc, and MPI are still initialized.
  auto globals = py::globals();
  const py::list names(globals.attr("keys")());
  for (const auto& name : names)
    if (not name.cast<std::string>().starts_with("__"))
      globals.attr("pop")(name);
  py::module_::import("gc").attr("collect")();
}

} // namespace opensnpy
