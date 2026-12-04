// SPDX-FileCopyrightText: 2025 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#pragma once

#include "framework/utils/utils.h"
#include "mpicpp-lite/mpicpp-lite.h"
#include <functional>
#include <map>
#include <vector>
#include <string>
#include <Python.h>
#include <pybind11/embed.h>

namespace mpi = mpicpp_lite;
namespace py = pybind11;

namespace opensnpy
{

class Console
{
public:
  static Console& GetInstance() noexcept
  {
    static Console singleton;
    return singleton;
  }

  std::vector<std::string>& GetCommandBuffer() { return command_buffer_; }
  void InitConsole();
  void ExecuteFile(const std::string& input_filename) const;

  /**
   * Defines opensn_console, and the classes and functions of pyopensn's submodules, in the main
   * module's globals, as earlier consoles did. Deprecated: inputs import them from pyopensn, as in
   * the module.
   */
  void DefineLegacyNames();

  /**
   * Binds an application's classes and functions in the submodule pyopensn.<submodule>, which is
   * created if it does not exist, so that inputs import them as they import OpenSn's. Like
   * DefineLegacyNames, it also defines them in the main module's globals, which is deprecated.
   */
  void BindModule(const std::string& submodule,
                  const std::function<void(py::module&)>& bind_function);

  /**
   * Binds an application's classes and functions in the main module's globals, as earlier consoles
   * did. Inputs cannot import them from pyopensn. Use the overload that takes a submodule.
   */
  static void BindModule(const std::function<void(py::module&)>& bind_function);

  Console() noexcept = default;
  Console(const Console&) = delete;
  Console& operator=(const Console&) = delete;

private:
  /// Defines the classes and functions of pyopensn.<submodule> in the main module's globals.
  void DefineLegacyNames(const std::string& submodule);

  /**
   * Warns, on rank 0, when the input checks for opensn_console or uses a name that
   * DefineLegacyNames defines without importing it. The input's source is checked before it runs.
   */
  void WarnDeprecatedUse(const std::string& input_filename) const;

  /**
   * If the input finalized MPI, reports it on rank 0 and exits every rank without further MPI or
   * PETSc calls, which would fail with MPI finalized. Python's streams are flushed first, so the
   * input's output is not lost. An error that the input raised, if given, is printed on every rank.
   */
  static void ExitIfMPIFinalized(bool root, const char* error = nullptr);

  /**
   * Deletes the names the input defined in the main module's globals, in the order it defined them,
   * and runs Python's garbage collector. Collective: every rank destroys the input's objects.
   */
  static void ReleaseInputObjects();

  std::vector<std::string> command_buffer_;
  /// The submodule of each name that DefineLegacyNames defines.
  std::map<std::string, std::string> legacy_names_;
};

extern Console& console;

} // namespace opensnpy
