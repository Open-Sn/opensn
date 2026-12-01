// SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#include "python/lib/mpi4py_check.h"
#include <mpi.h>
#include <bit>
#include <cstdint>
#include <type_traits>

namespace py = pybind11;

namespace opensnpy
{

namespace
{

/// An MPI handle as an integer, as mpi4py reports handles. MPICH-derived libraries define handles
/// as integers, Open MPI as pointers.
template <typename Handle>
std::uintptr_t
HandleValue(Handle handle)
{
  if constexpr (std::is_pointer_v<Handle>)
    return std::bit_cast<std::uintptr_t>(handle);
  else
    return static_cast<std::uintptr_t>(handle);
}

} // namespace

bool
MPI4PyUsesOpenSnMPI(const py::module_& mpi)
{
  return mpi.attr("COMM_WORLD").attr("handle").cast<std::uintptr_t>() ==
         HandleValue(MPI_COMM_WORLD);
}

std::string
MPI4PyMismatchMessage(const std::string& mpi4py_path, const std::string& import_error)
{
  std::string version(MPI_MAX_LIBRARY_VERSION_STRING, '\0');
  int length = 0;
  MPI_Get_library_version(version.data(), &length);
  version.resize(length);
  version = version.substr(0, version.find('\n'));
  const auto cause =
    import_error.empty()
      ? "mpi4py (" + mpi4py_path + ") was built with a different MPI library than OpenSn"
      : "Importing mpi4py.MPI (" + mpi4py_path + ") failed: " + import_error +
          "\nmpi4py was probably built with a different MPI library than OpenSn";
  return cause + ", which uses " + version +
         ".\nBuild mpi4py with the MPI that built OpenSn:\n"
         "  MPI4PY_BUILD_MPICC=/path/to/mpicc python -m pip install --no-binary=mpi4py "
         "--no-cache-dir --force-reinstall mpi4py";
}

} // namespace opensnpy
