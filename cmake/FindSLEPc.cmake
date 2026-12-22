# Find SLEPc
#
# Once done this will define
#  SLEPC_FOUND - System has SLEPc
#  SLEPC_INCLUDE_DIR - The SLEPc include directory
#  SLEPC_CONF_INCLUDE_DIR - The directory of the generated slepcconf.h
#  SLEPC_LIBRARY - The SLEPc library
#  SLEPC_VERSION - The SLEPc version
#  SLEPc::SLEPc - Imported target for the SLEPc library and include directory

find_path(
    SLEPC_INCLUDE_DIR
        slepc.h
    PATHS
        $ENV{SLEPC_DIR}/include
        $ENV{SLEPC_DIR}/$ENV{PETSC_ARCH}/include
        $ENV{PETSC_DIR}/include
        $ENV{PETSC_DIR}/$ENV{PETSC_ARCH}/include
)

# A source-tree build of SLEPc generates slepcconf.h in $SLEPC_DIR/$PETSC_ARCH/include, apart from
# slepc.h. A prefix installation puts both in one directory.
find_path(
    SLEPC_CONF_INCLUDE_DIR
        slepcconf.h
    PATHS
        $ENV{SLEPC_DIR}/$ENV{PETSC_ARCH}/include
        $ENV{SLEPC_DIR}/include
        $ENV{PETSC_DIR}/$ENV{PETSC_ARCH}/include
        $ENV{PETSC_DIR}/include
)

find_library(
    SLEPC_LIBRARY
        slepc
    PATHS
        $ENV{SLEPC_DIR}/$ENV{PETSC_ARCH}/lib
        $ENV{SLEPC_DIR}/lib
        $ENV{PETSC_DIR}/$ENV{PETSC_ARCH}/lib
        $ENV{PETSC_DIR}/lib
)

set(SLEPC_VERSION "unknown")
if(SLEPC_INCLUDE_DIR AND EXISTS "${SLEPC_INCLUDE_DIR}/slepcversion.h")
    file(READ "${SLEPC_INCLUDE_DIR}/slepcversion.h" SLEPC_VERSION_FILE)
    string(REGEX MATCH "define[ ]+SLEPC_VERSION_MAJOR[ ]+([0-9]+)" TMP "${SLEPC_VERSION_FILE}")
    set(SLEPC_VERSION_MAJOR ${CMAKE_MATCH_1})
    string(REGEX MATCH "define[ ]+SLEPC_VERSION_MINOR[ ]+([0-9]+)" TMP "${SLEPC_VERSION_FILE}")
    set(SLEPC_VERSION_MINOR ${CMAKE_MATCH_1})
    string(REGEX MATCH "define[ ]+SLEPC_VERSION_SUBMINOR[ ]+([0-9]+)" TMP "${SLEPC_VERSION_FILE}")
    set(SLEPC_VERSION_PATCH ${CMAKE_MATCH_1})
    set(SLEPC_VERSION "${SLEPC_VERSION_MAJOR}.${SLEPC_VERSION_MINOR}.${SLEPC_VERSION_PATCH}")
endif()

# A SLEPc release works only with the PETSc release of the same major and minor version.
set(_slepc_matches_petsc TRUE)
set(_slepc_failure_message "")
if(SLEPC_VERSION MATCHES "^([0-9]+\\.[0-9]+)\\.")
    set(_slepc_release "${CMAKE_MATCH_1}")
    if(PETSC_VERSION MATCHES "^([0-9]+\\.[0-9]+)\\." AND NOT CMAKE_MATCH_1 STREQUAL _slepc_release)
        set(_slepc_matches_petsc FALSE)
        set(_slepc_failure_message
            "SLEPc ${SLEPC_VERSION} (${SLEPC_LIBRARY}) does not match PETSc ${PETSC_VERSION} (${PETSC_LIBRARY}). Build SLEPc ${CMAKE_MATCH_1} with this PETSc and set SLEPC_DIR to it.")
    endif()
endif()

include(FindPackageHandleStandardArgs)
find_package_handle_standard_args(
    SLEPc
    REQUIRED_VARS SLEPC_LIBRARY SLEPC_INCLUDE_DIR SLEPC_CONF_INCLUDE_DIR _slepc_matches_petsc
    VERSION_VAR SLEPC_VERSION
    REASON_FAILURE_MESSAGE "${_slepc_failure_message}"
)

mark_as_advanced(SLEPC_INCLUDE_DIR SLEPC_CONF_INCLUDE_DIR SLEPC_LIBRARY SLEPC_VERSION)

if(SLEPC_FOUND AND NOT TARGET SLEPc::SLEPc)
    add_library(SLEPc::SLEPc UNKNOWN IMPORTED)
    set_target_properties(SLEPc::SLEPc PROPERTIES
        IMPORTED_LOCATION "${SLEPC_LIBRARY}"
        INTERFACE_INCLUDE_DIRECTORIES "${SLEPC_INCLUDE_DIR};${SLEPC_CONF_INCLUDE_DIR}"
        INTERFACE_LINK_LIBRARIES PETSc::PETSc
    )
endif()
