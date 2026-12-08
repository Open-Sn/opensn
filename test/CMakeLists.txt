# unit test binary
file(GLOB_RECURSE UNIT_TEST_SRCS CONFIGURE_DEPENDS unit/*.cc)
add_executable(opensn-unit ${UNIT_TEST_SRCS})

if(OPENSN_WITH_GPU)
  set(CARIBOU_TESTS
    unit/framework/gpu/caribou_event_test.cu
    unit/framework/gpu/caribou_copy_query_test.cu
    unit/framework/gpu/caribou_memory_test.cu)
  target_sources(opensn-unit PRIVATE ${CARIBOU_TESTS})
  target_link_libraries(opensn-unit PRIVATE libcaribou)
  if(OPENSN_WITH_CUDA)
    set_source_files_properties(${CARIBOU_TESTS} PROPERTIES LANGUAGE CUDA)
    target_compile_features(opensn-unit PRIVATE cuda_std_20)
  elseif(OPENSN_WITH_HIP)
    set_source_files_properties(${CARIBOU_TESTS} PROPERTIES LANGUAGE HIP)
    set_target_properties(opensn-unit PROPERTIES HIP_STANDARD 20 HIP_STANDARD_REQUIRED ON)
    if(HIP_ON_NVIDIA)
      target_compile_options(opensn-unit PRIVATE $<$<COMPILE_LANGUAGE:HIP>:-ccbin=${CMAKE_CXX_COMPILER}>)
    endif()
  elseif(OPENSN_WITH_SYCL)
    set_source_files_properties(${CARIBOU_TESTS} PROPERTIES
      LANGUAGE CXX COMPILE_OPTIONS "${OPENSN_SYCL_COMPILE_OPTIONS}")
    target_link_options(opensn-unit PRIVATE ${OPENSN_SYCL_LINK_OPTIONS})
  endif()
endif()

include(GoogleTest)

target_include_directories(opensn-unit
    PRIVATE
    $<INSTALL_INTERFACE:include/opensn>
    $<BUILD_INTERFACE:${PROJECT_SOURCE_DIR}>
    $<BUILD_INTERFACE:${CMAKE_BINARY_DIR}>
    ${PROJECT_SOURCE_DIR}
    ${PROJECT_SOURCE_DIR}/external
)

target_link_libraries(opensn-unit
    PRIVATE
    libopensn
    ${PETSC_LIBRARY}
    ${HDF5_LIBRARIES}
    caliper
    MPI::MPI_CXX
    GTest::gmock_main
    GTest::gtest_main
)
if(OPENSN_WITH_GPU)
  set_property(SOURCE unit/main.cc APPEND PROPERTY COMPILE_DEFINITIONS __OPENSN_WITH_GPU__)
  set(DEVICE_PROBLEM_TESTS
    unit/modules/linear_boltzmann_solvers/mesh_carrier_layout_test.cu)
  target_sources(opensn-unit PRIVATE ${DEVICE_PROBLEM_TESTS})
  target_link_libraries(opensn-unit PRIVATE libcaribou)
  if(OPENSN_WITH_CUDA)
    set_source_files_properties(${DEVICE_PROBLEM_TESTS} PROPERTIES LANGUAGE CUDA)
    target_compile_features(opensn-unit PRIVATE cuda_std_20)
  elseif(OPENSN_WITH_HIP)
    set_source_files_properties(${DEVICE_PROBLEM_TESTS} PROPERTIES LANGUAGE HIP)
    set_target_properties(opensn-unit PROPERTIES HIP_STANDARD 20 HIP_STANDARD_REQUIRED ON)
  else()
    set_source_files_properties(${DEVICE_PROBLEM_TESTS} PROPERTIES LANGUAGE CXX)
    target_link_options(opensn-unit PRIVATE ${OPENSN_SYCL_LINK_OPTIONS})
    set_property(SOURCE ${DEVICE_PROBLEM_TESTS} APPEND PROPERTY COMPILE_OPTIONS ${OPENSN_SYCL_COMPILE_OPTIONS})
  endif()
endif()

if(OPENSN_WITH_PRECICE)
  # The exchange tests run a reference preCICE receiver beside the OpenSn participant.
  target_link_libraries(opensn-unit PRIVATE opensn_precice precice::precice)
  target_compile_definitions(opensn-unit PRIVATE OPENSN_WITH_PRECICE)
endif()

target_compile_definitions(opensn-unit
  PRIVATE
    OPENSN_TEST_ROOT="${CMAKE_CURRENT_SOURCE_DIR}"
)

if(OPENSN_WITH_PYTHON)
  target_link_libraries(opensn-unit PRIVATE libopensnpy)
  target_compile_definitions(opensn-unit PRIVATE OPENSN_WITH_PYTHON)
endif()

target_compile_options(opensn-unit PRIVATE "$<$<COMPILE_LANGUAGE:CXX>:${OPENSN_CXX_FLAGS}>")
