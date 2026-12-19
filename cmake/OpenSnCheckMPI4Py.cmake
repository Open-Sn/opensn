# SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
# SPDX-License-Identifier: MIT

# Check that the mpi4py of the Python that builds OpenSn uses the MPI library that builds OpenSn.
#
# OpenSn and mpi4py run in one process and must use one MPI library. An mpi4py built with another
# library stops OpenSn at startup, or, when the handles of the two libraries differ in kind, can
# crash it in the import of mpi4py.MPI. This check compares the two libraries before OpenSn is
# built, in separate processes, so it works with any MPI implementation:
#
# * FindMPI runs a program, built with OpenSn's MPI, that prints MPI_Get_library_version. The caller
#   sets MPI_DETERMINE_LIBRARY_VERSION before find_package(MPI) for this.
# * Python imports mpi4py.MPI without initializing MPI and prints MPI.Get_library_version(), which
#   reports the library that mpi4py loads.
#
# MPI_Get_library_version may be called before MPI_Init, so neither process initializes MPI. The
# first lines name the library and its version, for example "MPICH Version: 4.3.2" or "Open MPI
# v5.0.8", and must match. A missing mpi4py is reported but accepted, because console inputs that
# do not use mpi4py run without it. The cache option -DOPENSN_CHECK_MPI4PY=OFF skips the check.

function(opensn_check_mpi4py)
  set(opensn_mpi "${MPI_CXX_LIBRARY_VERSION_STRING}")
  if(NOT opensn_mpi)
    set(opensn_mpi "${MPI_C_LIBRARY_VERSION_STRING}")
  endif()
  if(NOT opensn_mpi)
    message(STATUS "mpi4py check skipped: FindMPI did not report the MPI library version")
    return()
  endif()
  string(REGEX REPLACE "\n.*" "" opensn_mpi "${opensn_mpi}")
  string(STRIP "${opensn_mpi}" opensn_mpi)

  execute_process(
    COMMAND "${Python3_EXECUTABLE}" -c
      "import mpi4py; mpi4py.rc.initialize = False; mpi4py.rc.finalize = False; from mpi4py import MPI; print(mpi4py.__file__); print(MPI.Get_library_version().splitlines()[0].strip())"
    RESULT_VARIABLE result
    OUTPUT_VARIABLE output
    ERROR_VARIABLE error
    OUTPUT_STRIP_TRAILING_WHITESPACE)
  if(NOT result EQUAL 0)
    message(WARNING "${Python3_EXECUTABLE} cannot import mpi4py.MPI, which inputs use for their own "
                    "MPI work and the Python module requires:\n${error}\nInstall mpi4py as the "
                    "installation guide describes.")
    return()
  endif()
  string(REPLACE "\n" ";" output "${output}")
  list(GET output 0 mpi4py_path)
  list(GET output 1 mpi4py_mpi)
  if(NOT mpi4py_mpi STREQUAL opensn_mpi)
    message(FATAL_ERROR "mpi4py (${mpi4py_path}) uses a different MPI library than OpenSn:\n"
                        "  mpi4py: ${mpi4py_mpi}\n  OpenSn: ${opensn_mpi}\n"
                        "Build mpi4py with the MPI that builds OpenSn:\n"
                        "  MPI4PY_BUILD_MPICC=${MPI_C_COMPILER} ${Python3_EXECUTABLE} -m pip install "
                        "--no-binary=mpi4py --no-cache-dir --force-reinstall mpi4py\n"
                        "or pass -DOPENSN_CHECK_MPI4PY=OFF to cmake to skip this check. CMake "
                        "ignores an environment variable of that name.")
  endif()
  message(STATUS "mpi4py (${mpi4py_path}) uses ${mpi4py_mpi}")
endfunction()
