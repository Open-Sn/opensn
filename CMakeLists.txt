cmake_minimum_required(VERSION 3.29)

file(READ "${CMAKE_CURRENT_SOURCE_DIR}/VERSION.txt" OPENSN_VERSION)
string(STRIP "${OPENSN_VERSION}" OPENSN_VERSION)
if(NOT OPENSN_VERSION MATCHES "^[0-9]+\\.[0-9]+\\.[0-9]+$")
  message(FATAL_ERROR
    "VERSION.txt must contain a semantic version such as 1.2.3, not '${OPENSN_VERSION}'.")
endif()
project(opensn
    VERSION "${OPENSN_VERSION}"
    LANGUAGES C CXX
)

# Reconfigure when the version changes.
set_property(DIRECTORY APPEND PROPERTY CMAKE_CONFIGURE_DEPENDS
  "${CMAKE_CURRENT_SOURCE_DIR}/VERSION.txt")

set(CMAKE_CXX_STANDARD 20)
set(CMAKE_CXX_EXTENSIONS OFF)
set(CMAKE_EXPORT_COMPILE_COMMANDS ON)
set(CMAKE_MODULE_PATH "${PROJECT_SOURCE_DIR}/cmake")

include(CMakePackageConfigHelpers)
include(GNUInstallDirs)
include(CheckTypeSize)
include(CheckSymbolExists)
include(CheckCXXCompilerFlag)
include(CheckLinkerFlag)
include(FetchContent)

# Inherit link-time library paths into the install rpath to keep runtime
# consistent with the build MPI/GPU/toolchain stack.
set(CMAKE_INSTALL_RPATH_USE_LINK_PATH TRUE)

if (CMAKE_CXX_COMPILER_ID MATCHES "Clang|AppleClang|GNU")
  set(CMAKE_C_FLAGS_RELWITHDEBINFO   "-O3 -g -DNDEBUG" CACHE STRING "" FORCE)
  set(CMAKE_CXX_FLAGS_RELWITHDEBINFO "-O3 -g -DNDEBUG" CACHE STRING "" FORCE)
endif()

set(BuildValues "Release;Debug;RelWithDebInfo;MinSizeRel;Native")
if(NOT CMAKE_BUILD_TYPE)
  set(CMAKE_BUILD_TYPE "Release" CACHE STRING "Choose the type of build." FORCE)
  message(STATUS "Build type: " ${CMAKE_BUILD_TYPE})
endif()
set_property(CACHE CMAKE_BUILD_TYPE PROPERTY STRINGS ${BuildValues})
if (CMAKE_CONFIGURATION_TYPES)
  set(CMAKE_CONFIGURATION_TYPES "${BuildValues}" CACHE STRING "Available build types" FORCE)
endif()

function(_cxx_flag_supported OUTVAR FLAG)
  set(_save_req "${CMAKE_REQUIRED_FLAGS}")
  if (CMAKE_CXX_COMPILER_ID MATCHES "Clang")
    set(CMAKE_REQUIRED_FLAGS "${_save_req} -Werror -Werror=unknown-warning-option -Werror=unused-command-line-argument")
  elseif (CMAKE_CXX_COMPILER_ID STREQUAL "GNU")
    set(CMAKE_REQUIRED_FLAGS "${_save_req} -Werror")
  endif()

  string(MAKE_C_IDENTIFIER "OPENSN_CXX_FLAG${FLAG}" _cache_var)
  check_cxx_compiler_flag("${FLAG}" ${_cache_var})
  set(CMAKE_REQUIRED_FLAGS "${_save_req}")
  set(${OUTVAR} "${${_cache_var}}" PARENT_SCOPE)
endfunction()

function(_ld_flag_supported OUTVAR FLAG)
  set(_save_req_link "${CMAKE_REQUIRED_LINK_OPTIONS}")
  if (CMAKE_CXX_COMPILER_ID MATCHES "Clang")
    set(CMAKE_REQUIRED_LINK_OPTIONS "${_save_req_link};-Wl,-fatal_warnings")
  elseif (CMAKE_CXX_COMPILER_ID STREQUAL "GNU")
    set(CMAKE_REQUIRED_LINK_OPTIONS "${_save_req_link}")
  endif()

  string(MAKE_C_IDENTIFIER "OPENSN_LD_FLAG${FLAG}" _cache_var)
  check_linker_flag(CXX "${FLAG}" ${_cache_var})
  set(CMAKE_REQUIRED_LINK_OPTIONS "${_save_req_link}")
  set(${OUTVAR} "${${_cache_var}}" PARENT_SCOPE)
endfunction()

function(_add_cxx_cfg CFG FLAG)
  _cxx_flag_supported(_ok "${FLAG}")
  if (_ok)
    add_compile_options($<$<CONFIG:${CFG}>:${FLAG}>)
  endif()
endfunction()

function(_add_ld_cfg CFG FLAG)
  _ld_flag_supported(_ok "${FLAG}")
  if (_ok)
    add_link_options($<$<CONFIG:${CFG}>:${FLAG}>)
  endif()
endfunction()

_add_cxx_cfg(Native "-O3")
_add_cxx_cfg(Native "-march=native")
_add_cxx_cfg(Native "-mtune=native")
_add_cxx_cfg(Native "-fno-math-errno")
_add_cxx_cfg(Native "-fno-trapping-math")
_add_cxx_cfg(Native "-ffp-contract=fast")
# Native is an optimized production build, so assertions are off as in Release.
add_compile_definitions($<$<CONFIG:Native>:NDEBUG>)

# GPU acceleration
set(OPENSN_ACCELERATOR_COUNT 0)
option(OPENSN_WITH_CUDA "Enable CUDA support" OFF)
option(OPENSN_WITH_HIP "Enable HIP support" OFF)
option(OPENSN_WITH_SYCL "Enable SYCL support" OFF)
option(OPENSN_USE_GPU_AWARE_MPI "Enable GPU-aware MPI" OFF)
if(OPENSN_WITH_CUDA)
  math(EXPR OPENSN_ACCELERATOR_COUNT "${OPENSN_ACCELERATOR_COUNT} + 1")
endif()
if(OPENSN_WITH_HIP)
  math(EXPR OPENSN_ACCELERATOR_COUNT "${OPENSN_ACCELERATOR_COUNT} + 1")
endif()
if(OPENSN_WITH_SYCL)
  math(EXPR OPENSN_ACCELERATOR_COUNT "${OPENSN_ACCELERATOR_COUNT} + 1")
  set(SYCL_ARCHITECTURE "spir64_gen" CACHE STRING "SYCL target architecture")
  set(SYCL_TARGET_BACKEND "" CACHE STRING "SYCL target backend options, e.g. -device pvc")
  set(SYCL_REGISTER_ALLOC_MODE "" CACHE STRING "SYCL register allocation mode, e.g. pvc:large")
endif()
if(OPENSN_ACCELERATOR_COUNT GREATER 1)
  message(FATAL_ERROR "Cannot enable more than one of CUDA, HIP, and SYCL support at the same time")
endif()

if (OPENSN_WITH_CUDA)
  set(CMAKE_CUDA_HOST_COMPILER ${CMAKE_CXX_COMPILER})
  find_package(CUDAToolkit 12.0 REQUIRED)
  message(STATUS "CUDA support enabled")
  message(STATUS "CUDA architectures detected: ${CMAKE_CUDA_ARCHITECTURES}")
  enable_language(CUDA)
endif()
if (OPENSN_WITH_HIP)
  find_package(HIP REQUIRED)
  message(STATUS "HIP support enabled")
  message(STATUS "HIP platform: ${CMAKE_HIP_PLATFORM}")
  message(STATUS "HIP architectures detected: ${CMAKE_HIP_ARCHITECTURES}")
  enable_language(HIP)
endif()

set(OPENSN_WITH_GPU OFF)
if (OPENSN_WITH_CUDA OR OPENSN_WITH_HIP OR OPENSN_WITH_SYCL)
  set(OPENSN_WITH_GPU ON FORCE)
endif()
if(OPENSN_WITH_HIP AND CMAKE_HIP_PLATFORM STREQUAL "nvidia")
  set(HIP_ON_NVIDIA ON)
else()
  set(HIP_ON_NVIDIA OFF)
endif()
if(OPENSN_WITH_HIP AND NOT HIP_ON_NVIDIA)
  message(WARNING "Native AMD HIP builds are not covered by the OpenSn regression CI.")
endif()

# Python interface
option(OPENSN_WITH_PYTHON "Build with python support" ON)
option(OPENSN_WITH_PYTHON_MODULE "Build with python module" OFF)
option(OPENSN_CHECK_MPI4PY "Check that mpi4py uses the MPI library that builds OpenSn" ON)
option(OPENSN_WITH_PRECICE "Build the optional preCICE coupling adapter" OFF)
# Follow the standard BUILD_TESTING setting when one is provided.
if(DEFINED BUILD_TESTING)
  set(_opensn_build_testing_default ${BUILD_TESTING})
else()
  set(_opensn_build_testing_default ON)
endif()
option(OPENSN_BUILD_TESTING "Build OpenSn tests" ${_opensn_build_testing_default})
if(OPENSN_WITH_PYTHON_MODULE)
  set(OPENSN_WITH_PYTHON ON CACHE BOOL "Python support requested for building module" FORCE)
endif()

# TCMalloc for the opensn console and unit-test executables
set(OPENSN_USE_TCMALLOC AUTO CACHE STRING
    "Link the opensn console and unit tests with TCMalloc: AUTO (if found), ON, or OFF")
set_property(CACHE OPENSN_USE_TCMALLOC PROPERTY STRINGS AUTO ON OFF)

# dependencies
if((OPENSN_USE_GPU_AWARE_MPI AND OPENSN_WITH_GPU) OR (OPENSN_WITH_PYTHON AND OPENSN_CHECK_MPI4PY))
  # FindMPI then reports MPI_Get_library_version, which the GPU-aware MPI and mpi4py checks read.
  set(MPI_DETERMINE_LIBRARY_VERSION TRUE)
endif()
find_package(MPI REQUIRED)
find_package(mpicpp-lite 3.1.3 REQUIRED)
if(OPENSN_USE_GPU_AWARE_MPI)
  if(OPENSN_WITH_GPU)
    include(OpenSnGPUAwareMPI)
    opensn_check_gpu_aware_mpi()
  else()
    message(WARNING "OPENSN_USE_GPU_AWARE_MPI has no effect without CUDA, HIP, or SYCL support.")
  endif()
endif()

find_package(HDF5 REQUIRED COMPONENTS C HL)
find_package(Boost 1.86 CONFIG)
if (NOT Boost_FOUND)
  message(STATUS "Boost CONFIG not found, falling back to module mode")
  find_package(Boost 1.86 REQUIRED)
endif()

find_package(VTK QUIET)
if(VTK_VERSION VERSION_GREATER_EQUAL "9.0.0")
  find_package(VTK
        COMPONENTS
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
        REQUIRED
    )
  message(STATUS "Found VTK: ${VTK_DIR} (found version \"${VTK_VERSION}\")")
elseif(VTK_VERSION VERSION_GREATER_EQUAL "8.0.0")
  find_package(VTK
        COMPONENTS
            vtkCommonCore
            vtkCommonDataModel
            vtkIOLegacy
            vtkIOCore
            vtkIOXML
            vtkParallelCore
            vtkIOParallelXML
            vtkFiltersCore
            vtkIOEnSight
            vtkIOExodus
        REQUIRED
    )
  message(STATUS "Found VTK: ${VTK_DIR} (found version \"${VTK_VERSION}\")")
else()
  if (${VTK_DIR} STREQUAL VTK_DIR-NOTFOUND)
    message(FATAL_ERROR "Could not find VTK")
  else()
    message(FATAL_ERROR "Found unsupported version of VTK: ${VTK_DIR}, version ${VTK_VERSION}")
  endif()
endif()

find_package(PETSc 3.17 REQUIRED)
# Check PETSc uses 64bit indices
check_symbol_exists(PETSC_USE_64BIT_INDICES "${PETSC_INCLUDE_DIR}/petscconf.h" PETSC_USE_64BIT_INDICES)
if(NOT ${PETSC_USE_64BIT_INDICES} MATCHES 1)
  message(FATAL_ERROR "PETSc has not been configured with the flag --with-64-bit-indices\n")
endif()

# Check PETSc includes support for PTSCOTCH
check_symbol_exists(PETSC_HAVE_PTSCOTCH "${PETSC_INCLUDE_DIR}/petscconf.h" PETSC_HAVE_PTSCOTCH)
if(NOT ${PETSC_HAVE_PTSCOTCH} MATCHES 1)
  message(FATAL_ERROR "PETSc has not been configured with PTSCOTCH\n")
endif()

# Check PETSc includes support for SuperLU_DIST
check_symbol_exists(PETSC_HAVE_SUPERLU_DIST "${PETSC_INCLUDE_DIR}/petscconf.h" PETSC_HAVE_SUPERLU_DIST)
if(NOT ${PETSC_HAVE_SUPERLU_DIST} MATCHES 1 OR NOT PETSC_HAVE_SUPERLU_DIST)
  message(FATAL_ERROR "PETSc has not been configured with SuperLU_DIST")
endif()

# Check PetscScalar is double
check_symbol_exists(PETSC_USE_REAL_DOUBLE "${PETSC_INCLUDE_DIR}/petscconf.h" PETSC_USE_REAL_DOUBLE)
if(NOT PETSC_USE_REAL_DOUBLE)
  message(FATAL_ERROR
    "PETSc has not been configured with double precision reals.\n"
    "Reconfigure PETSc with --with-precision=double")
endif()
check_symbol_exists(PETSC_USE_COMPLEX "${PETSC_INCLUDE_DIR}/petscconf.h" PETSC_USE_COMPLEX)
if(PETSC_USE_COMPLEX)
  message(FATAL_ERROR
    "PETSc has been configured with complex scalars.\n"
    "Reconfigure PETSc with --with-scalar-type=real")
endif()

# OpenSn calls LAPACK through petscblaslapack.h, so it links the BLAS/LAPACK PETSc was built with
if(NOT TARGET PETSc::BLASLAPACK)
  message(FATAL_ERROR
    "No BLAS/LAPACK found for PETSc: PETSc's petscvariables records no BLASLAPACK_LIB and no "
    "system LAPACK was found.\n"
    "Set LAPACK_LIBRARIES (and BLA_VENDOR if needed) to the LAPACK PETSc was built with")
endif()
message(STATUS "BLAS/LAPACK: ${PETSC_BLASLAPACK_LIBRARIES}")

find_package(caliper REQUIRED)
if(caliper_FOUND)
  message(STATUS "Found Caliper: ${caliper_DIR}")
endif()

# An allocator replaces malloc only when the program loads it at startup, so only the executables
# link TCMalloc. Address, memory, and thread sanitizers replace malloc themselves.
string(TOUPPER "${OPENSN_USE_TCMALLOC}" OPENSN_USE_TCMALLOC)
if(NOT OPENSN_USE_TCMALLOC MATCHES "^(AUTO|ON|OFF)$")
  message(FATAL_ERROR "OPENSN_USE_TCMALLOC must be AUTO, ON, or OFF, not \"${OPENSN_USE_TCMALLOC}\"")
endif()
set(OPENSN_WITH_TCMALLOC OFF)
if(NOT OPENSN_USE_TCMALLOC STREQUAL "OFF")
  set(_opensn_malloc_flags "${CMAKE_CXX_FLAGS} ${CMAKE_EXE_LINKER_FLAGS}")
  if(CMAKE_BUILD_TYPE)
    string(TOUPPER "${CMAKE_BUILD_TYPE}" _config)
    string(APPEND _opensn_malloc_flags
           " ${CMAKE_CXX_FLAGS_${_config}} ${CMAKE_EXE_LINKER_FLAGS_${_config}}")
  endif()
  if(_opensn_malloc_flags MATCHES "-fsanitize=[^ ]*(address|memory|thread)")
    if(OPENSN_USE_TCMALLOC STREQUAL "ON")
      message(FATAL_ERROR "OPENSN_USE_TCMALLOC=ON cannot be used with a sanitizer that replaces malloc")
    endif()
    message(STATUS "TCMalloc: not used with a sanitizer that replaces malloc")
  else()
    find_library(TCMALLOC_LIBRARY NAMES tcmalloc_minimal tcmalloc
                 DOC "TCMalloc library for the opensn console and unit tests")
    if(TCMALLOC_LIBRARY)
      set(OPENSN_WITH_TCMALLOC ON)
      message(STATUS "Found TCMalloc: ${TCMALLOC_LIBRARY}")
    elseif(OPENSN_USE_TCMALLOC STREQUAL "ON")
      message(FATAL_ERROR
        "OPENSN_USE_TCMALLOC=ON but TCMalloc was not found. Add the gperftools install prefix to "
        "CMAKE_PREFIX_PATH or set TCMALLOC_LIBRARY to the library.")
    else()
      message(STATUS "TCMalloc: not found, using the system allocator")
    endif()
  endif()
endif()

if(OPENSN_WITH_PRECICE)
  find_package(precice 3.4 CONFIG REQUIRED)
  message(STATUS "preCICE coupling adapter enabled")
endif()

# google test
if(OPENSN_BUILD_TESTING AND OPENSN_WITH_PYTHON)
  find_package(GTest QUIET)
  if(NOT TARGET GTest::gtest_main)
    message(STATUS "System GoogleTest not found. Fetching GoogleTest via FetchContent.")
    set(INSTALL_GTEST OFF CACHE BOOL "" FORCE)
    FetchContent_Declare(
          googletest
          GIT_REPOSITORY https://github.com/google/googletest.git
          GIT_TAG v1.15.2
      )
    FetchContent_MakeAvailable(googletest)
  endif()
endif()

# compile options
set(OPENSN_CXX_FLAGS)
if(CMAKE_CXX_COMPILER_ID MATCHES ".*Clang.*")
  if (NOT OPENSN_WITH_GPU)
    list(APPEND OPENSN_CXX_FLAGS "-pedantic")
  endif()
  list(APPEND OPENSN_CXX_FLAGS "-Wall")
  list(APPEND OPENSN_CXX_FLAGS "-Wno-unused-variable")
  list(APPEND OPENSN_CXX_FLAGS "-Wno-c11-extensions")
  # Clang 19 introduced this group. Older releases warn about the unknown option.
  _cxx_flag_supported(_has_wno_c2y_extensions "-Wno-c2y-extensions")
  if (_has_wno_c2y_extensions)
    list(APPEND OPENSN_CXX_FLAGS "-Wno-c2y-extensions")
  endif()
  list(APPEND OPENSN_CXX_FLAGS "-Wno-deprecated-builtins")
  list(APPEND OPENSN_CXX_FLAGS "-Wno-deprecated-declarations")
elseif("${CMAKE_CXX_COMPILER_ID}" MATCHES "GNU")
  if (NOT OPENSN_WITH_GPU)
    list(APPEND OPENSN_CXX_FLAGS "-pedantic")
  endif()
  list(APPEND OPENSN_CXX_FLAGS "-Wall")
  list(APPEND OPENSN_CXX_FLAGS "-Wno-unused-variable")
  list(APPEND OPENSN_CXX_FLAGS "-Wno-sign-compare")
  list(APPEND OPENSN_CXX_FLAGS "-Wno-psabi")
  list(APPEND OPENSN_CXX_FLAGS "-Wno-deprecated-declarations")
  list(APPEND OPENSN_CXX_FLAGS "-Wno-interference-size")
elseif("${CMAKE_CXX_COMPILER_ID}" MATCHES "Intel")
  list(APPEND OPENSN_CXX_FLAGS "-fp-model=precise")
else()
  message(WARNING "Untested compiler : ${CMAKE_CXX_COMPILER_ID}")
endif()

# libopensn
file(GLOB_RECURSE LIBOPENSN_SRCS CONFIGURE_DEPENDS
    framework/*.cc
    modules/*.cc
)

if (OPENSN_WITH_GPU)
  file(GLOB_RECURSE LIBOPENSNGPU_SRCS CONFIGURE_DEPENDS framework/*.cu modules/*.cu)
  if (OPENSN_WITH_CUDA)
    set_source_files_properties(${LIBOPENSNGPU_SRCS} PROPERTIES LANGUAGE CUDA)
  elseif (OPENSN_WITH_HIP)
    set_source_files_properties(${LIBOPENSNGPU_SRCS} PROPERTIES LANGUAGE HIP)
  elseif (OPENSN_WITH_SYCL)
    set_source_files_properties(${LIBOPENSNGPU_SRCS} PROPERTIES LANGUAGE CXX)
  endif()
  # The GPU objects and libopensn call each other, so they are linked into libopensn
  add_library(libopensngpu OBJECT ${LIBOPENSNGPU_SRCS})
endif()

# The version that OpenSn reports comes from VERSION.txt and the git commit. It is found at every
# build, so that it follows the checked-out commit, and its source is rewritten only when it
# changes. See cmake/OpenSnBuildVersion.cmake.
find_package(Git QUIET)
set(OPENSN_BUILD_VERSION_SRC "${PROJECT_BINARY_DIR}/opensn_build_version.cc")
add_custom_target(opensn_build_version
  COMMAND "${CMAKE_COMMAND}"
          "-DSOURCE_DIR=${PROJECT_SOURCE_DIR}"
          "-DBASE_VERSION=${PROJECT_VERSION}"
          "-DGIT_EXECUTABLE=${GIT_EXECUTABLE}"
          "-DOUTPUT=${OPENSN_BUILD_VERSION_SRC}"
          -P "${PROJECT_SOURCE_DIR}/cmake/OpenSnBuildVersion.cmake"
  BYPRODUCTS "${OPENSN_BUILD_VERSION_SRC}"
  VERBATIM
)

add_library(libopensn SHARED ${LIBOPENSN_SRCS} ${OPENSN_BUILD_VERSION_SRC})
add_dependencies(libopensn opensn_build_version)

# The segment-triangle test of the material-hull tracers relies on edge functions that are exactly
# zero for a triangle seen edge-on, and the closest point of a material-hull triangle on a cross
# product that is exactly zero for a triangle of zero area; a fused multiply-add would round one of
# their products only. The uncollided problem corrects the ray-traced cells for conservation in two
# code paths, one for method = "sweep" and one for method = "ray_trace". They give the same flux,
# bit for bit, only when the compiler fuses no multiply-add, which it fuses differently in each.
# The classic Intel compiler keeps contraction under -fp-model=precise; -no-fma turns it off.
# For the oneAPI compiler, -ffp-contract=off overrides the contraction that -fp-model=precise
# allows. The override is intended, so its warning is turned off for these files.
set_source_files_properties(
  framework/mesh/raytrace/hull_segment_tracer.cc
  framework/mesh/raytrace/material_hull.cc
  modules/linear_boltzmann_solvers/uncollided_problem/uncollided_problem.cc
  PROPERTIES
  COMPILE_OPTIONS "$<$<COMPILE_LANG_AND_ID:CXX,GNU,Clang,AppleClang,IntelLLVM>:-ffp-contract=off>;$<$<COMPILE_LANG_AND_ID:CXX,IntelLLVM>:-Wno-overriding-option>;$<$<COMPILE_LANG_AND_ID:CXX,Intel>:-no-fma>")

if (OPENSN_WITH_GPU)
  if (OPENSN_WITH_CUDA)
    target_compile_features(libopensngpu PUBLIC cuda_std_20)
    set(CMAKE_CUDA_HOST_COMPILER "${CMAKE_CXX_COMPILER}")
  else ()
    set_property(TARGET libopensngpu PROPERTY HIP_STANDARD 20)
    set_property(TARGET libopensngpu PROPERTY HIP_STANDARD_REQUIRED ON)
  endif()
  if (HIP_ON_NVIDIA)
    target_compile_options(libopensngpu PRIVATE $<$<COMPILE_LANGUAGE:HIP>:-ccbin=${CMAKE_CXX_COMPILER}>)
  endif()
  if (OPENSN_WITH_CUDA OR HIP_ON_NVIDIA)
    target_compile_options(libopensngpu PRIVATE --expt-extended-lambda --expt-relaxed-constexpr)
    target_compile_options(libopensngpu PRIVATE $<BUILD_INTERFACE:-diag-suppress 1301>)
  endif()
  if(OPENSN_WITH_SYCL)
    set(OPENSN_SYCL_COMPILE_OPTIONS -fsycl -fsycl-targets=${SYCL_ARCHITECTURE})
    set(OPENSN_SYCL_LINK_OPTIONS -fsycl -fsycl-targets=${SYCL_ARCHITECTURE})
    if(SYCL_TARGET_BACKEND)
      list(APPEND OPENSN_SYCL_COMPILE_OPTIONS -Xsycl-target-backend "${SYCL_TARGET_BACKEND}")
      list(APPEND OPENSN_SYCL_LINK_OPTIONS -Xsycl-target-backend "${SYCL_TARGET_BACKEND}" )
    endif()
    if(SYCL_REGISTER_ALLOC_MODE)
      list(APPEND OPENSN_SYCL_LINK_OPTIONS -ftarget-register-alloc-mode=${SYCL_REGISTER_ALLOC_MODE})
    endif()
    target_compile_options(libopensngpu PRIVATE ${OPENSN_SYCL_COMPILE_OPTIONS})
    target_link_options(libopensngpu PUBLIC ${OPENSN_SYCL_LINK_OPTIONS})
  endif()
  target_compile_definitions(libopensngpu PRIVATE __OPENSN_WITH_GPU__)
  target_compile_definitions(libopensn PRIVATE __OPENSN_WITH_GPU__)
  if (OPENSN_USE_GPU_AWARE_MPI)
    target_compile_definitions(libopensngpu PRIVATE __OPENSN_USE_GPU_AWARE_MPI__)
    target_compile_definitions(libopensn PRIVATE __OPENSN_USE_GPU_AWARE_MPI__)
    if(OPENSN_GPU_AWARE_MPI_LINK_LIBRARIES)
      target_link_libraries(libopensn PRIVATE ${OPENSN_GPU_AWARE_MPI_LINK_LIBRARIES})
    endif()
  endif()
  set_property(TARGET libopensngpu PROPERTY POSITION_INDEPENDENT_CODE ON)
  add_subdirectory(external/caribou)
  target_link_libraries(libopensngpu PUBLIC libcaribou)
  if(CMAKE_BUILD_TYPE STREQUAL "Debug" OR CMAKE_BUILD_TYPE STREQUAL "RelWithDebInfo")
    target_compile_options(libopensngpu PRIVATE $<$<COMPILE_LANGUAGE:CUDA>:--ptxas-options=-v>)
  endif()
endif()

target_include_directories(libopensn
    PRIVATE
    $<BUILD_INTERFACE:${PROJECT_SOURCE_DIR}>
    $<BUILD_INTERFACE:${CMAKE_BINARY_DIR}>
    ${CMAKE_CURRENT_SOURCE_DIR}
    ${PROJECT_SOURCE_DIR}
    ${PROJECT_SOURCE_DIR}/external
    PUBLIC
    $<INSTALL_INTERFACE:${CMAKE_INSTALL_INCLUDEDIR}/opensn>
    $<BUILD_INTERFACE:${HDF5_INCLUDE_DIRS}>
    $<BUILD_INTERFACE:${caliper_INCLUDE_DIR}>
    $<BUILD_INTERFACE:${PETSC_INCLUDE_DIR}>
    $<BUILD_INTERFACE:${Boost_INCLUDE_DIRS}>
)

if (OPENSN_WITH_GPU)
  target_compile_options(libopensngpu PRIVATE $<BUILD_INTERFACE:${OPENSN_CXX_FLAGS}>)
  set(GPU_LANG_CONDITION $<OR:$<COMPILE_LANGUAGE:CUDA>,$<COMPILE_LANGUAGE:HIP>>)
  target_compile_options(libopensngpu PRIVATE
    $<$<AND:$<CXX_COMPILER_ID:GNU>,${GPU_LANG_CONDITION}>:
    $<BUILD_INTERFACE:-Wno-deprecated-declarations -Wno-non-template-friend -Wno-parentheses>>
  )
  target_compile_options(libopensngpu PRIVATE
    $<$<AND:$<CXX_COMPILER_ID:Clang>,${GPU_LANG_CONDITION}>:
    $<BUILD_INTERFACE:-Wno-unused-function -Wno-constant-logical-operand>>
  )
  target_include_directories(libopensngpu
      PRIVATE
      $<BUILD_INTERFACE:${PROJECT_SOURCE_DIR}>
      $<BUILD_INTERFACE:${CMAKE_BINARY_DIR}>
      ${CMAKE_CURRENT_SOURCE_DIR}
      ${PROJECT_SOURCE_DIR}
      ${PROJECT_SOURCE_DIR}/external
      ${PROJECT_SOURCE_DIR}/external/caribou
      PUBLIC
      $<INSTALL_INTERFACE:${CMAKE_INSTALL_INCLUDEDIR}/opensn>
      $<BUILD_INTERFACE:${HDF5_INCLUDE_DIRS}>
      $<BUILD_INTERFACE:${caliper_INCLUDE_DIR}>
      $<BUILD_INTERFACE:${PETSC_INCLUDE_DIR}>
      $<BUILD_INTERFACE:${Boost_INCLUDE_DIRS}>
  )
  target_link_libraries(libopensngpu PRIVATE MPI::MPI_CXX)
endif()

target_link_libraries(libopensn
    PUBLIC
    PETSc::PETSc
    ${VTK_LIBRARIES}
    caliper
    HDF5::HDF5
    Boost::headers
    mpicpp-lite::mpicpp-lite
    MPI::MPI_CXX
    PRIVATE
    PETSc::BLASLAPACK
)
if (OPENSN_WITH_GPU)
  target_link_libraries(libopensn PRIVATE libopensngpu)
endif()

if(UNIX AND NOT APPLE)
  # Keep the symbols of a static BLAS/LAPACK private to libopensn
  set(_opensn_blaslapack_archives "")
  foreach(_lib IN LISTS PETSC_BLASLAPACK_LIBRARIES)
    if(_lib MATCHES "\\.a$")
      get_filename_component(_name "${_lib}" NAME)
      list(APPEND _opensn_blaslapack_archives "${_name}")
    endif()
  endforeach()
  if(_opensn_blaslapack_archives)
    list(JOIN _opensn_blaslapack_archives ":" _opensn_blaslapack_archives)
    target_link_options(libopensn PRIVATE "LINKER:--exclude-libs,${_opensn_blaslapack_archives}")
  endif()

  # Every symbol libopensn uses must come from a library it links, as the macOS linker requires,
  # rather than from one that happens to be loaded with it. A static sanitizer runtime is linked only
  # into executables (the default of Clang-based compilers, or GCC with -static-libasan and
  # similar), so skip the check for those builds. -shared-libsan links the runtime into libopensn
  # too. A multi-configuration build skips it if any configuration uses a static runtime.
  set(_opensn_link_flags "${CMAKE_CXX_FLAGS} ${CMAKE_SHARED_LINKER_FLAGS}")
  if(CMAKE_CONFIGURATION_TYPES)
    set(_opensn_link_configs ${CMAKE_CONFIGURATION_TYPES})
  else()
    set(_opensn_link_configs ${CMAKE_BUILD_TYPE})
  endif()
  foreach(_config IN LISTS _opensn_link_configs)
    string(TOUPPER "${_config}" _config)
    string(APPEND _opensn_link_flags
           " ${CMAKE_CXX_FLAGS_${_config}} ${CMAKE_SHARED_LINKER_FLAGS_${_config}}")
  endforeach()
  set(_opensn_static_sanitizer_runtime FALSE)
  if(_opensn_link_flags MATCHES "-fsanitize=")
    if(CMAKE_CXX_COMPILER_ID MATCHES "Clang|IntelLLVM"
       AND NOT _opensn_link_flags MATCHES "-shared-libsan")
      set(_opensn_static_sanitizer_runtime TRUE)
    elseif(CMAKE_CXX_COMPILER_ID STREQUAL "GNU" AND _opensn_link_flags MATCHES "-static-lib[a-z]*san")
      set(_opensn_static_sanitizer_runtime TRUE)
    endif()
  endif()
  if(_opensn_static_sanitizer_runtime)
    message(STATUS "Static sanitizer runtime: libopensn is linked without -z defs")
  else()
    target_link_options(libopensn PRIVATE "LINKER:-z,defs")
  endif()
endif()

target_compile_options(libopensn PRIVATE ${OPENSN_CXX_FLAGS})

set_target_properties(
    libopensn
    PROPERTIES
        VERSION ${PROJECT_VERSION}
        SOVERSION ${PROJECT_VERSION_MAJOR}
        OUTPUT_NAME opensn
)
set(_opensn_rpath_extra "")
function(_opensn_add_rpath_from_lib item)
  if(TARGET "${item}")
    get_target_property(_loc "${item}" IMPORTED_LOCATION)
    if(NOT _loc)
      get_target_property(_loc "${item}" IMPORTED_LOCATION_RELEASE)
    endif()
    if(NOT _loc)
      get_target_property(_loc "${item}" IMPORTED_LOCATION_RELWITHDEBINFO)
    endif()
    if(NOT _loc)
      get_target_property(_loc "${item}" IMPORTED_LOCATION_DEBUG)
    endif()
    if(NOT _loc)
      get_target_property(_loc "${item}" LOCATION)
    endif()
    if(_loc)
      get_filename_component(_dir "${_loc}" DIRECTORY)
      list(APPEND _opensn_rpath_extra "${_dir}")
    endif()
  else()
    if(EXISTS "${item}")
      get_filename_component(_dir "${item}" DIRECTORY)
      list(APPEND _opensn_rpath_extra "${_dir}")
    endif()
  endif()
endfunction()

foreach(_lib IN LISTS PETSC_LIBRARY PETSC_BLASLAPACK_LIBRARIES HDF5_LIBRARIES VTK_LIBRARIES)
  _opensn_add_rpath_from_lib("${_lib}")
endforeach()
if(TARGET caliper)
  _opensn_add_rpath_from_lib(caliper)
endif()
list(REMOVE_DUPLICATES _opensn_rpath_extra)

# The executables find libopensn from the binary directory, relative to it, also when
# CMAKE_INSTALL_LIBDIR or CMAKE_INSTALL_BINDIR is absolute.
file(RELATIVE_PATH _opensn_bin_to_lib "${CMAKE_INSTALL_FULL_BINDIR}" "${CMAKE_INSTALL_FULL_LIBDIR}")
if (APPLE)
  list(PREPEND _opensn_rpath_extra "@loader_path")
  list(PREPEND _opensn_rpath_extra "@loader_path/${_opensn_bin_to_lib}")
elseif(UNIX)
  list(PREPEND _opensn_rpath_extra "$ORIGIN")
  list(PREPEND _opensn_rpath_extra "$ORIGIN/${_opensn_bin_to_lib}")
endif()

if(APPLE OR UNIX)
  set(_opensn_install_rpath_lib "${_opensn_rpath_extra}")
  set(_opensn_install_rpath_bin "${_opensn_rpath_extra}")
  set_target_properties(libopensn PROPERTIES INSTALL_RPATH "${_opensn_install_rpath_lib}")
endif()

set_target_properties(libopensn PROPERTIES EXPORT_NAME opensn)

if(OPENSN_WITH_PRECICE)
  add_subdirectory(adapters/precice)
endif()

if(OPENSN_WITH_PYTHON)
  add_subdirectory(python)

  if(OPENSN_BUILD_TESTING)
    add_subdirectory(test)
  endif()

  if(OPENSN_WITH_PYTHON_MODULE)
    add_subdirectory(pyopensn)
  endif()

  if(OPENSN_BUILD_TESTING)
    add_custom_target(test
      COMMAND
      ${CMAKE_BINARY_DIR}/test/opensn-unit &&
              ${CMAKE_SOURCE_DIR}/test/run_tests
              -d ${CMAKE_SOURCE_DIR}/test/python
              --exe ${CMAKE_BINARY_DIR}/python/opensn
              -w3
      WORKING_DIRECTORY ${CMAKE_SOURCE_DIR}
    )
  endif()
endif()

configure_file(config.h.in config.h)

# pyopensn is installed under the prefix, in the site-packages layout of the Python that builds it,
# so that it loads the libopensn of the same installation, which applications link too. Inputs add
# the directory to PYTHONPATH, and OpenSnConfig.cmake reports it as OpenSn_PYTHON_DIR. pip installs
# the module without these rules.
set(_opensn_config_python_dir "")
if(OPENSN_WITH_PYTHON_MODULE)
  find_package(Python3 COMPONENTS Interpreter Development REQUIRED)
  set(OPENSN_PYTHON_INSTALL_DIR
      "${CMAKE_INSTALL_LIBDIR}/python${Python3_VERSION_MAJOR}.${Python3_VERSION_MINOR}/site-packages"
      CACHE STRING "Directory in which cmake --install installs pyopensn, relative to the prefix")
  set(_opensn_config_python_dir "${OPENSN_PYTHON_INSTALL_DIR}")
endif()

# find_package(OpenSn)
configure_package_config_file(
    ${PROJECT_SOURCE_DIR}/cmake/OpenSnConfig.cmake.in
    OpenSnConfig.cmake
    INSTALL_DESTINATION ${CMAKE_INSTALL_LIBDIR}/cmake/opensn
    PATH_VARS CMAKE_INSTALL_LIBDIR CMAKE_INSTALL_INCLUDEDIR
    NO_SET_AND_CHECK_MACRO
)

write_basic_package_version_file(
    OpenSnConfigVersion.cmake
    VERSION ${PROJECT_VERSION}
    COMPATIBILITY AnyNewerVersion
)

install(
    TARGETS libopensn
    EXPORT openSnTargets
    LIBRARY DESTINATION ${CMAKE_INSTALL_LIBDIR}
    ARCHIVE DESTINATION ${CMAKE_INSTALL_LIBDIR}
    RUNTIME DESTINATION ${CMAKE_INSTALL_BINDIR}
    FRAMEWORK DESTINATION ${CMAKE_INSTALL_LIBDIR}
    BUNDLE DESTINATION ${CMAKE_INSTALL_BINDIR}
    INCLUDES DESTINATION ${CMAKE_INSTALL_INCLUDEDIR}
    PUBLIC_HEADER DESTINATION ${CMAKE_INSTALL_INCLUDEDIR}
)

if(OPENSN_WITH_GPU)
  install(
        TARGETS libcaribou
        EXPORT openSnTargets
        LIBRARY DESTINATION ${CMAKE_INSTALL_LIBDIR}
        ARCHIVE DESTINATION ${CMAKE_INSTALL_LIBDIR}
        RUNTIME DESTINATION ${CMAKE_INSTALL_BINDIR}
        INCLUDES DESTINATION ${CMAKE_INSTALL_INCLUDEDIR}
        PUBLIC_HEADER DESTINATION ${CMAKE_INSTALL_INCLUDEDIR}
    )
endif()

install(
    DIRECTORY ${CMAKE_SOURCE_DIR}/framework
    DESTINATION ${CMAKE_INSTALL_INCLUDEDIR}/opensn
    FILES_MATCHING PATTERN "*.h"
)

install(
    DIRECTORY ${CMAKE_SOURCE_DIR}/modules
    DESTINATION ${CMAKE_INSTALL_INCLUDEDIR}/opensn
    FILES_MATCHING PATTERN "*.h"
)

if(OPENSN_WITH_PRECICE)
  install(
      DIRECTORY ${CMAKE_SOURCE_DIR}/adapters/precice
      DESTINATION ${CMAKE_INSTALL_INCLUDEDIR}/opensn/adapters
      FILES_MATCHING PATTERN "*.h"
  )
endif()

install(
    DIRECTORY ${CMAKE_SOURCE_DIR}/external/mpicpp-lite
    DESTINATION ${CMAKE_INSTALL_INCLUDEDIR}/opensn
    FILES_MATCHING PATTERN "*.h"
)

install(
    EXPORT openSnTargets
    FILE OpenSnTargets.cmake
    NAMESPACE opensn::
    DESTINATION ${CMAKE_INSTALL_LIBDIR}/cmake/opensn
)

install(
    FILES
        "${CMAKE_CURRENT_BINARY_DIR}/OpenSnConfig.cmake"
        "${CMAKE_CURRENT_BINARY_DIR}/OpenSnConfigVersion.cmake"
        "${PROJECT_SOURCE_DIR}/cmake/FindPETSc.cmake"
    DESTINATION ${CMAKE_INSTALL_LIBDIR}/cmake/opensn
)

if(OPENSN_WITH_PYTHON)
  if (UNIX)
    set_target_properties(opensn PROPERTIES INSTALL_RPATH "${_opensn_install_rpath_bin}")
  endif()
  install(
        TARGETS opensn
        LIBRARY DESTINATION ${CMAKE_INSTALL_LIBDIR}
        FRAMEWORK DESTINATION ${CMAKE_INSTALL_LIBDIR}
        BUNDLE DESTINATION ${CMAKE_INSTALL_BINDIR}
        RUNTIME DESTINATION ${CMAKE_INSTALL_BINDIR}
    )
  install(
        TARGETS libopensnpy libopensnpy_bindings
        EXPORT openSnTargets
        LIBRARY DESTINATION ${CMAKE_INSTALL_LIBDIR}
        ARCHIVE DESTINATION ${CMAKE_INSTALL_LIBDIR}
        RUNTIME DESTINATION ${CMAKE_INSTALL_BINDIR}
    )
  install(
        DIRECTORY ${CMAKE_SOURCE_DIR}/python
        DESTINATION ${CMAKE_INSTALL_INCLUDEDIR}/opensn
        FILES_MATCHING PATTERN "*.h"
    )

  if(OPENSN_WITH_PYTHON_MODULE)
    set(_opensn_python_package_dir "${OPENSN_PYTHON_INSTALL_DIR}/pyopensn")
    if(APPLE OR UNIX)
      # The module finds libopensn relative to itself, so that the installation can be moved.
      if(IS_ABSOLUTE "${_opensn_python_package_dir}")
        set(_opensn_python_package_full_dir "${_opensn_python_package_dir}")
      else()
        set(_opensn_python_package_full_dir "${CMAKE_INSTALL_PREFIX}/${_opensn_python_package_dir}")
      endif()
      file(RELATIVE_PATH _opensn_python_to_lib
           "${_opensn_python_package_full_dir}" "${CMAKE_INSTALL_FULL_LIBDIR}")
      if(APPLE)
        set(_opensn_python_origin "@loader_path")
      else()
        set(_opensn_python_origin "$ORIGIN")
      endif()
      set_target_properties(__init__ PROPERTIES INSTALL_RPATH
        "${_opensn_python_origin}/${_opensn_python_to_lib};${_opensn_install_rpath_lib}")
    endif()
    install(
          TARGETS __init__
          LIBRARY DESTINATION ${_opensn_python_package_dir}
          FRAMEWORK DESTINATION ${_opensn_python_package_dir}
          BUNDLE DESTINATION ${_opensn_python_package_dir}
          RUNTIME DESTINATION ${_opensn_python_package_dir}
      )
  endif()
endif()
