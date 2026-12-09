# Find Python3
find_package(Python3 COMPONENTS Interpreter Development REQUIRED)

if(OPENSN_CHECK_MPI4PY)
  include(OpenSnCheckMPI4Py)
  opensn_check_mpi4py()
endif()

# Get pybind11 CMake directory and append it to CMake prefix path
execute_process(
    COMMAND ${Python3_EXECUTABLE} -m pybind11 --cmakedir
    OUTPUT_VARIABLE PYBIND11_CMAKE_DIR
    OUTPUT_STRIP_TRAILING_WHITESPACE
)
list(APPEND CMAKE_PREFIX_PATH "${PYBIND11_CMAKE_DIR}")

# Locate Pybind11
find_package(pybind11 CONFIG REQUIRED)

# The bindings and start-up code that the Python module and the console share. The module links
# only this library, so it never contains the console, which registers pyopensn as a built-in module
# before Python starts.
file(GLOB_RECURSE LIBOPENSN_PY_SRCS CONFIGURE_DEPENDS lib/*.cc)
set(LIBOPENSN_PY_CONSOLE_SRCS
    ${CMAKE_CURRENT_SOURCE_DIR}/lib/console.cc
    ${CMAKE_CURRENT_SOURCE_DIR}/lib/py_app.cc
    ${CMAKE_CURRENT_SOURCE_DIR}/lib/run_console.cc
)
list(REMOVE_ITEM LIBOPENSN_PY_SRCS ${LIBOPENSN_PY_CONSOLE_SRCS})
add_library(libopensnpy_bindings STATIC ${LIBOPENSN_PY_SRCS})
target_include_directories(libopensnpy_bindings
    PRIVATE
    $<INSTALL_INTERFACE:include/opensn>
    $<BUILD_INTERFACE:${PROJECT_SOURCE_DIR}>
    $<BUILD_INTERFACE:${CMAKE_BINARY_DIR}>
    ${PROJECT_SOURCE_DIR}
    ${PROJECT_SOURCE_DIR}/external
)
target_link_libraries(libopensnpy_bindings
    PUBLIC
    libopensn
    PETSc::PETSc
    MPI::MPI_CXX
    caliper
    pybind11::embed
)
if(OPENSN_WITH_PRECICE)
  target_link_libraries(libopensnpy_bindings PUBLIC opensn_precice)
  target_compile_definitions(libopensnpy_bindings PRIVATE OPENSN_WITH_PRECICE)
endif()
if(OPENSN_WITH_SLEPC)
  target_compile_definitions(libopensnpy_bindings PRIVATE OPENSN_WITH_SLEPC)
endif()
target_compile_options(libopensnpy_bindings PRIVATE ${OPENSN_CXX_FLAGS})
set_target_properties(
    libopensnpy_bindings
    PROPERTIES
        VERSION ${PROJECT_VERSION}
        SOVERSION ${PROJECT_VERSION_MAJOR}
        POSITION_INDEPENDENT_CODE ON
        INTERPROCEDURAL_OPTIMIZATION OFF
        OUTPUT_NAME opensnpy_bindings
)

# The console, which programs that run inputs, such as opensn, link.
add_library(libopensnpy STATIC ${LIBOPENSN_PY_CONSOLE_SRCS})
target_include_directories(libopensnpy
    PRIVATE
    $<INSTALL_INTERFACE:include/opensn>
    $<BUILD_INTERFACE:${PROJECT_SOURCE_DIR}>
    $<BUILD_INTERFACE:${CMAKE_BINARY_DIR}>
    ${PROJECT_SOURCE_DIR}
    ${PROJECT_SOURCE_DIR}/external
)
target_link_libraries(libopensnpy PUBLIC libopensnpy_bindings)
target_compile_options(libopensnpy PRIVATE ${OPENSN_CXX_FLAGS})
set_target_properties(
    libopensnpy
    PROPERTIES
        VERSION ${PROJECT_VERSION}
        SOVERSION ${PROJECT_VERSION_MAJOR}
        POSITION_INDEPENDENT_CODE ON
        INTERPROCEDURAL_OPTIMIZATION OFF
        OUTPUT_NAME opensnpy
)

# opensn binary
add_executable(opensn "main.cc")
target_include_directories(opensn
    PRIVATE
    $<INSTALL_INTERFACE:include/opensn>
    $<BUILD_INTERFACE:${PROJECT_SOURCE_DIR}>
    $<BUILD_INTERFACE:${CMAKE_BINARY_DIR}>
    ${PROJECT_SOURCE_DIR}/external
)
target_link_libraries(opensn
    PRIVATE
    libopensnpy
)
target_compile_options(opensn PRIVATE ${OPENSN_CXX_FLAGS})
