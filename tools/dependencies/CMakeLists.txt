cmake_minimum_required(VERSION 3.20.2)
cmake_policy(SET CMP0135 NEW)
project(OpenSnDependencies)
include(ExternalProject)
include(CheckSymbolExists)

if(NOT DEFINED JOBS)
  include(ProcessorCount)
  ProcessorCount(JOBS)
  if(NOT JOBS OR JOBS EQUAL 0)
    set(JOBS 4)
  endif()
endif()

if(NOT DEFINED CMAKE_INSTALL_PREFIX OR CMAKE_INSTALL_PREFIX STREQUAL "")
  message(FATAL_ERROR "You must set CMAKE_INSTALL_PREFIX explicitly. For example:\n"
                      "  cmake -DCMAKE_INSTALL_PREFIX=/path/to/install ..")
endif()
message(STATUS "CMAKE_INSTALL_PREFIX is set to: ${CMAKE_INSTALL_PREFIX}")

set(CMAKE_MODULE_PATH "${PROJECT_SOURCE_DIR}/../../cmake")

set(OPENSN_ENV_DIR "${CMAKE_INSTALL_PREFIX}/bin")
set(ENV_SCRIPT "${OPENSN_ENV_DIR}/set_opensn_env.sh")

find_package(MPI REQUIRED)
find_package(Python3 COMPONENTS Interpreter Development REQUIRED)
find_package(mpicpp-lite 3.1.4 QUIET)

option(ENABLE_BOOST   "Install Boost"   ON)
option(ENABLE_PETSC   "Install PETSc"   ON)
option(ENABLE_HDF5    "Install HDF5"    ON)
option(ENABLE_VTK     "Install VTK"     ON)
option(ENABLE_CALIPER "Install Caliper" ON)
option(ENABLE_MPI4PY  "Install mpi4py built with the MPI that builds the dependencies" ON)
option(ENABLE_TCMALLOC "Install TCMalloc" OFF)
if(ENABLE_VTK AND NOT ENABLE_HDF5)
  message(STATUS "ENABLE_VTK=ON requires HDF5; enabling HDF5")
  set(ENABLE_HDF5 ON CACHE BOOL "" FORCE)
endif()

set(INSTALLED_DEP_COUNT 0)
set(ALL_DEP_TARGETS)

# Caliper and VTK use MPI, so, like PETSc, they are built with the MPI compiler wrappers. Some
# wrappers add libraries and paths that libmpi needs and that FindMPI does not report. Linking an
# executable without them fails, for example with Cray MPICH, whose libmpi needs Cray's libpmi2.
set(MPI_COMPILER_ARGS)
if(MPI_C_COMPILER AND MPI_CXX_COMPILER)
  set(MPI_COMPILER_ARGS -DCMAKE_C_COMPILER=${MPI_C_COMPILER} -DCMAKE_CXX_COMPILER=${MPI_CXX_COMPILER})
endif()

# A make that builds this project in parallel puts its jobserver file descriptors in MAKEFLAGS, but
# it keeps the descriptors open only for commands it recognizes as sub-makes. ExternalProject runs
# logged steps through a CMake script, which is not one. A make in a step that does not set -j
# itself still reads MAKEFLAGS, and when the named descriptors belong to other files in that process
# it stops with "read jobs pipe: Bad file descriptor". Install steps therefore run without
# MAKEFLAGS.
set(NO_JOBSERVER ${CMAKE_COMMAND} -E env --unset=MAKEFLAGS)

# mpicpp-lite install
if (TARGET mpicpp-lite::mpicpp-lite)
  message(STATUS "Found mpicpp-lite: " ${MPICPP_LITE_VERSION})
  if(NOT TARGET mpicpp-lite)
    add_custom_target(mpicpp-lite)
  endif()
  list(APPEND ALL_DEP_TARGETS mpicpp-lite)
else()
  message(STATUS "No")
  ExternalProject_Add(mpicpp-lite
    URL https://github.com/andrsd/mpicpp-lite/archive/refs/tags/v3.1.4.tar.gz
    CONFIGURE_COMMAND ${CMAKE_COMMAND}
      -S <SOURCE_DIR>
      -B <BINARY_DIR>
      -DCMAKE_INSTALL_PREFIX=${CMAKE_INSTALL_PREFIX}
      -DCMAKE_BUILD_TYPE=Release
      <SOURCE_DIR>
    BUILD_COMMAND ""
    INSTALL_COMMAND
      ${NO_JOBSERVER} ${CMAKE_COMMAND} --build <BINARY_DIR> --target install --
    LOG_DOWNLOAD  1
    LOG_UPDATE    1
    LOG_CONFIGURE 1
    LOG_BUILD     1
    LOG_INSTALL   1
    LOG_TEST      1
    LOG_OUTPUT_ON_FAILURE 1
  )
  list(APPEND ALL_DEP_TARGETS mpicpp-lite)
  math(EXPR INSTALLED_DEP_COUNT "${INSTALLED_DEP_COUNT}+1")
endif()

# Boost install (header-only)
if(ENABLE_BOOST)
  find_package(Boost 1.86 CONFIG QUIET)
  if (NOT Boost_FOUND)
    find_package(Boost 1.86 QUIET)
  endif()
  if(Boost_FOUND)
    message(STATUS "Found Boost: ${Boost_DIR}")
    if(NOT TARGET boost)
      add_custom_target(boost)
    endif()
    list(APPEND ALL_DEP_TARGETS boost)
  else()
    ExternalProject_Add(boost
      URL https://archives.boost.io/release/1.90.0/source/boost_1_90_0.tar.gz
      CONFIGURE_COMMAND ""
      BUILD_COMMAND ""
      INSTALL_COMMAND ${CMAKE_COMMAND} -E copy_directory <SOURCE_DIR>/boost ${CMAKE_INSTALL_PREFIX}/include/boost
      LOG_DOWNLOAD  1
      LOG_UPDATE    1
      LOG_CONFIGURE 1
      LOG_BUILD     1
      LOG_INSTALL   1
      LOG_TEST      1
      LOG_OUTPUT_ON_FAILURE 1
    )
    list(APPEND ALL_DEP_TARGETS boost)
    math(EXPR INSTALLED_DEP_COUNT "${INSTALLED_DEP_COUNT}+1")
  endif()
endif()

# PETSc
if(ENABLE_PETSC)
  find_package(PETSc 3.17 QUIET)
  if (PETSC_FOUND)
    check_symbol_exists(PETSC_USE_64BIT_INDICES "${PETSC_INCLUDE_DIR}/petscconf.h" PETSC_USE_64BIT_INDICES)
    check_symbol_exists(PETSC_HAVE_PTSCOTCH "${PETSC_INCLUDE_DIR}/petscconf.h" PETSC_HAVE_PTSCOTCH)
    check_symbol_exists(PETSC_HAVE_SUPERLU_DIST "${PETSC_INCLUDE_DIR}/petscconf.h" PETSC_HAVE_SUPERLU_DIST)
    if(PETSC_USE_64BIT_INDICES AND PETSC_HAVE_PTSCOTCH AND PETSC_HAVE_SUPERLU_DIST)
      message(STATUS "Found PETSc: ${PETSC_INCLUDE_DIR}")
      set(PETSC_CONFIG_OK TRUE)
      if(NOT TARGET petsc)
        add_custom_target(petsc)
      endif()
      list(APPEND ALL_DEP_TARGETS petsc)
    endif()
  endif()
  if (NOT PETSC_FOUND OR NOT PETSC_CONFIG_OK)
    ExternalProject_Add(petsc
      URL https://web.cels.anl.gov/projects/petsc/download/release-snapshots/petsc-3.26.1.tar.gz
      SOURCE_DIR ${CMAKE_BINARY_DIR}/petsc-src
      CONFIGURE_COMMAND ${CMAKE_COMMAND} -E chdir <SOURCE_DIR> ./configure --prefix=${CMAKE_INSTALL_PREFIX}
                        --download-cmake=yes --download-hypre=yes --with-ssl=no --with-debugging=no --with-pic=yes --with-fc=0
                        --with-shared-libraries=yes --download-bison=yes --download-f2cblaslapack=yes
                        --download-metis=yes --download-parmetis=yes --download-superlu_dist=yes
                        --download-ptscotch=yes --download-slepc=yes --with-cxx-dialect=C++11
                        --with-64-bit-indices=yes --CC=${MPI_C_COMPILER} --CXX=${MPI_CXX_COMPILER}
                        --CFLAGS+=-O3 --CXXFLAGS+=-O3
      BUILD_COMMAND ${CMAKE_COMMAND} -E chdir <SOURCE_DIR> make -j${JOBS}
      INSTALL_COMMAND ${NO_JOBSERVER} ${CMAKE_COMMAND} -E chdir <SOURCE_DIR> make install
      LOG_DOWNLOAD  1
      LOG_UPDATE    1
      LOG_CONFIGURE 1
      LOG_BUILD     1
      LOG_INSTALL   1
      LOG_TEST      1
      LOG_OUTPUT_ON_FAILURE 1
    )
    list(APPEND ALL_DEP_TARGETS petsc)
    math(EXPR INSTALLED_DEP_COUNT "${INSTALLED_DEP_COUNT}+1")
  endif()
endif()

# HDF5
if(ENABLE_HDF5)
  find_package(HDF5 COMPONENTS C HL QUIET)
  if (HDF5_FOUND)
    message(STATUS "Found HDF5: ${HDF5_VERSION}")
    if(NOT TARGET hdf5)
      add_custom_target(hdf5)
    endif()
    list(APPEND ALL_DEP_TARGETS hdf5)
  else()
    ExternalProject_Add(hdf5
      URL https://github.com/HDFGroup/hdf5/releases/download/2.2.0/hdf5-2.2.0.tar.gz
      SOURCE_DIR ${CMAKE_BINARY_DIR}/hdf5-src
      BINARY_DIR ${CMAKE_BINARY_DIR}/hdf5-build
      # HDF5 2 builds without zlib by default. Without it, HDF5 cannot read deflate-compressed
      # datasets, such as those in compressed Exodus meshes. HDF5 downloads and builds its own
      # static zlib, so zlib is not a system requirement.
      CMAKE_ARGS
        -DCMAKE_INSTALL_PREFIX=${CMAKE_INSTALL_PREFIX}
        -DHDF5_ENABLE_ZLIB_SUPPORT=ON
        -DZLIB_USE_EXTERNAL=ON
        -DHDF5_ALLOW_EXTERNAL_SUPPORT=TGZ
        -DHDF5_USE_ZLIB_STATIC=ON
      BUILD_COMMAND
        ${CMAKE_COMMAND} --build <BINARY_DIR> -- -j${JOBS}
      INSTALL_COMMAND
        ${NO_JOBSERVER} ${CMAKE_COMMAND} --build <BINARY_DIR> --target install
      LOG_DOWNLOAD  1
      LOG_UPDATE    1
      LOG_CONFIGURE 1
      LOG_BUILD     1
      LOG_INSTALL   1
      LOG_TEST      1
      LOG_OUTPUT_ON_FAILURE 1
    )
    list(APPEND ALL_DEP_TARGETS hdf5)
    math(EXPR INSTALLED_DEP_COUNT "${INSTALLED_DEP_COUNT}+1")
  endif()
endif()

# VTK
if(ENABLE_VTK)
  find_package(VTK COMPONENTS
               CommonCore
               CommonDataModel
               IOLegacy
               IOCore
               IOXML
               ParallelCore
               IOParallelXML
               FiltersCore
               IOEnSight
               IOExodus
               QUIET
              )
  if (VTK_FOUND)
    message(STATUS "Found VTK: ${VTK_DIR}")
    if(NOT TARGET vtk)
      add_custom_target(vtk)
    endif()
    list(APPEND ALL_DEP_TARGETS vtk)
  else()
    # VTK's HDF5 module requires HDF5_IS_PARALLEL. CMake's FindHDF5 sets it for HDF5 1, but the
    # package configuration of HDF5 2 sets HDF5_PROVIDES_PARALLEL instead, so it is passed to VTK.
    # The HDF5 built here is serial, and an installed HDF5 that sets neither is taken to be serial.
    set(VTK_HDF5_ARGS)
    if(NOT HDF5_FOUND)
      list(APPEND VTK_HDF5_ARGS -DHDF5_IS_PARALLEL=OFF)
    elseif(DEFINED HDF5_IS_PARALLEL)
      list(APPEND VTK_HDF5_ARGS -DHDF5_IS_PARALLEL=${HDF5_IS_PARALLEL})
    elseif(DEFINED HDF5_PROVIDES_PARALLEL)
      list(APPEND VTK_HDF5_ARGS -DHDF5_IS_PARALLEL=${HDF5_PROVIDES_PARALLEL})
    else()
      message(WARNING "The installed HDF5 does not say whether it is parallel. VTK will be "
                      "configured for a serial HDF5. Pass -DHDF5_IS_PARALLEL=ON if it is parallel.")
      list(APPEND VTK_HDF5_ARGS -DHDF5_IS_PARALLEL=OFF)
    endif()
    ExternalProject_Add(vtk
      URL https://www.vtk.org/files/release/9.7/VTK-9.7.0.tar.gz
      SOURCE_DIR ${CMAKE_BINARY_DIR}/vtk-src
      CONFIGURE_COMMAND ${CMAKE_COMMAND} -DCMAKE_INSTALL_PREFIX=${CMAKE_INSTALL_PREFIX}
                        ${MPI_COMPILER_ARGS}
                        -DBUILD_SHARED_LIBS=ON -DVTK_USE_MPI=ON
                        -DVTK_GROUP_ENABLE_StandAlone=WANT -DVTK_GROUP_ENABLE_Rendering=DONT_WANT
                        -DVTK_GROUP_ENABLE_Imaging=DONT_WANT -DVTK_GROUP_ENABLE_Web=DONT_WANT
                        -DVTK_GROUP_ENABLE_Qt=DONT_WANT -DVTK_MODULE_USE_EXTERNAL_VTK_hdf5=ON
                        ${VTK_HDF5_ARGS} -DCMAKE_BUILD_TYPE=Release <SOURCE_DIR>
      BUILD_COMMAND make -j${JOBS}
      INSTALL_COMMAND ${NO_JOBSERVER} make install
      DEPENDS hdf5
      LOG_DOWNLOAD  1
      LOG_UPDATE    1
      LOG_CONFIGURE 1
      LOG_BUILD     1
      LOG_INSTALL   1
      LOG_TEST      1
      LOG_OUTPUT_ON_FAILURE 1
    )
    list(APPEND ALL_DEP_TARGETS vtk)
    math(EXPR INSTALLED_DEP_COUNT "${INSTALLED_DEP_COUNT}+1")
  endif()
endif()

# Caliper
if(ENABLE_CALIPER)
  find_package(caliper QUIET)
  if(caliper_FOUND)
    message(STATUS "Found Caliper: ${caliper_DIR}")
    if(NOT TARGET caliper)
      add_custom_target(caliper)
    endif()
    list(APPEND ALL_DEP_TARGETS caliper)
  else()
    ExternalProject_Add(caliper
      URL https://github.com/LLNL/Caliper/archive/refs/tags/v2.15.0.tar.gz
      SOURCE_DIR ${CMAKE_BINARY_DIR}/caliper-src
      CONFIGURE_COMMAND ${CMAKE_COMMAND}
        -S <SOURCE_DIR>
        -B <BINARY_DIR>
        -DCMAKE_INSTALL_PREFIX=${CMAKE_INSTALL_PREFIX}
        ${MPI_COMPILER_ARGS}
        -DWITH_MPI=ON -DWITH_KOKKOS=OFF -DWITH_GOTCHA=OFF
      BUILD_COMMAND   ${CMAKE_COMMAND} --build <BINARY_DIR> -- -j${JOBS}
      INSTALL_COMMAND ${NO_JOBSERVER} ${CMAKE_COMMAND} --build <BINARY_DIR> --target install --
      LOG_DOWNLOAD  1
      LOG_UPDATE    1
      LOG_CONFIGURE 1
      LOG_BUILD     1
      LOG_INSTALL   1
      LOG_TEST      1
    )
    list(APPEND ALL_DEP_TARGETS caliper)
    math(EXPR INSTALLED_DEP_COUNT "${INSTALLED_DEP_COUNT}+1")
  endif()
endif()

# mpi4py
# OpenSn inputs use mpi4py, which must use the MPI library that builds OpenSn. An mpi4py that is
# already installed may have been built with another, so mpi4py is always built here, from source,
# with the MPI C compiler that builds the dependencies, for the Python that CMake found.
if(ENABLE_MPI4PY)
  if(NOT MPI_C_COMPILER)
    message(FATAL_ERROR "ENABLE_MPI4PY needs the MPI C compiler wrapper, and CMake did not find one. "
                        "Set MPI_C_COMPILER, or set ENABLE_MPI4PY=OFF and build mpi4py as the "
                        "installation guide describes.")
  endif()
  set(MPI4PY_DIR
      "${CMAKE_INSTALL_PREFIX}/lib/python${Python3_VERSION_MAJOR}.${Python3_VERSION_MINOR}/site-packages")
  message(STATUS "mpi4py will be built with ${MPI_C_COMPILER} for ${Python3_EXECUTABLE} in ${MPI4PY_DIR}")
  # The build depends on this file, which changes only when the configuration does.
  set(MPI4PY_CONFIG "${CMAKE_BINARY_DIR}/mpi4py.config")
  file(CONFIGURE OUTPUT "${MPI4PY_CONFIG}" CONTENT
       "${Python3_EXECUTABLE}\n${Python3_VERSION}\n${MPI_C_COMPILER}\n${MPI4PY_DIR}\n")
  set(MPI4PY_STAMP "${CMAKE_BINARY_DIR}/mpi4py.stamp")
  add_custom_command(OUTPUT "${MPI4PY_STAMP}"
    COMMAND ${CMAKE_COMMAND} -E env MPI4PY_BUILD_MPICC=${MPI_C_COMPILER}
            ${Python3_EXECUTABLE} -m pip install --no-binary=mpi4py --no-cache-dir --no-deps --upgrade
            --target ${MPI4PY_DIR} mpi4py==4.1.2
    COMMAND ${CMAKE_COMMAND} -E touch "${MPI4PY_STAMP}"
    DEPENDS "${MPI4PY_CONFIG}"
    COMMENT "Building mpi4py with ${MPI_C_COMPILER}"
    VERBATIM
  )
  add_custom_target(mpi4py DEPENDS "${MPI4PY_STAMP}")
  list(APPEND ALL_DEP_TARGETS mpi4py)
  math(EXPR INSTALLED_DEP_COUNT "${INSTALLED_DEP_COUNT}+1")
endif()

# TCMalloc (gperftools, allocator only)
if(ENABLE_TCMALLOC)
  find_library(TCMALLOC_LIBRARY NAMES tcmalloc_minimal)
  if(TCMALLOC_LIBRARY)
    message(STATUS "Found TCMalloc: ${TCMALLOC_LIBRARY}")
    if(NOT TARGET tcmalloc)
      add_custom_target(tcmalloc)
    endif()
    list(APPEND ALL_DEP_TARGETS tcmalloc)
  else()
    # CMake gives the macOS SDK to the compilers it runs, but configure runs them directly.
    set(_tcmalloc_env ${CMAKE_COMMAND} -E env)
    if(APPLE AND CMAKE_OSX_SYSROOT)
      list(APPEND _tcmalloc_env SDKROOT=${CMAKE_OSX_SYSROOT})
    endif()
    ExternalProject_Add(tcmalloc
      URL https://github.com/gperftools/gperftools/releases/download/gperftools-2.16/gperftools-2.16.tar.gz
      SOURCE_DIR ${CMAKE_BINARY_DIR}/tcmalloc-src
      CONFIGURE_COMMAND ${_tcmalloc_env} ${CMAKE_COMMAND} -E chdir <SOURCE_DIR> ./configure --prefix=${CMAKE_INSTALL_PREFIX}
                        --enable-shared --disable-static --enable-minimal
                        --disable-debugalloc --disable-deprecated-pprof
                        CC=${CMAKE_C_COMPILER} CXX=${CMAKE_CXX_COMPILER} CFLAGS=-O3 CXXFLAGS=-O3
      BUILD_COMMAND ${_tcmalloc_env} ${CMAKE_COMMAND} -E chdir <SOURCE_DIR> make -j${JOBS} libtcmalloc_minimal.la
      INSTALL_COMMAND ${_tcmalloc_env} ${CMAKE_COMMAND} -E chdir <SOURCE_DIR> make install-libLTLIBRARIES
                      install-perftoolsincludeHEADERS install-nodist_perftoolsincludeHEADERS
                      install-pkgconfigDATA
      LOG_DOWNLOAD  1
      LOG_UPDATE    1
      LOG_CONFIGURE 1
      LOG_BUILD     1
      LOG_INSTALL   1
      LOG_TEST      1
      LOG_OUTPUT_ON_FAILURE 1
    )
    list(APPEND ALL_DEP_TARGETS tcmalloc)
    math(EXPR INSTALLED_DEP_COUNT "${INSTALLED_DEP_COUNT}+1")
  endif()
endif()

if(ALL_DEP_TARGETS)
  add_custom_target(all_deps_done ALL DEPENDS ${ALL_DEP_TARGETS})
else()
  add_custom_target(all_deps_done ALL)
endif()

if(INSTALLED_DEP_COUNT EQUAL 0)
  message(STATUS "All dependencies satisfied; no package installations necessary.")
endif()

set(ENV_SCRIPT_ARGS -DCMAKE_INSTALL_PREFIX=${CMAKE_INSTALL_PREFIX})
if(ENABLE_MPI4PY)
  list(APPEND ENV_SCRIPT_ARGS -DMPI4PY_DIR=${MPI4PY_DIR})
endif()
add_custom_target(finalize ALL
  DEPENDS all_deps_done
  COMMAND ${CMAKE_COMMAND} ${ENV_SCRIPT_ARGS} -P "${CMAKE_SOURCE_DIR}/env_script.cmake"
)
