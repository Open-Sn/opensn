# unit test binary
file(GLOB_RECURSE UNIT_TEST_SRCS CONFIGURE_DEPENDS unit/*.cc)
add_executable(opensn-unit ${UNIT_TEST_SRCS})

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
  set_property(SOURCE unit/main.cc unit/modules/linear_boltzmann_solvers/psi_local_storage_test.cc
    APPEND PROPERTY COMPILE_DEFINITIONS __OPENSN_WITH_GPU__)
  set(arrival_test unit/modules/linear_boltzmann_solvers/cbcd_arrival_chain_test.cu)
  set(DEVICE_TESTS
    unit/caribou_test.cu
    unit/linear_boltzmann_solver/fixed_source_transfer_test.cu
    unit/modules/linear_boltzmann_solvers/aahd_delayed_bank_test.cu
    unit/modules/linear_boltzmann_solvers/cbcd_angle_set_test.cu
    ${arrival_test}
    unit/modules/linear_boltzmann_solvers/mesh_carrier_layout_test.cu
    unit/modules/linear_boltzmann_solvers/row_tile_test.cu)
  target_sources(opensn-unit PRIVATE ${DEVICE_TESTS})
  target_link_libraries(opensn-unit PRIVATE libcaribou)
  if(OPENSN_USE_GPU_AWARE_MPI)
    set_property(SOURCE ${arrival_test} APPEND PROPERTY COMPILE_DEFINITIONS
      __OPENSN_USE_GPU_AWARE_MPI__)
  endif()
  if(OPENSN_WITH_CUDA)
    set_source_files_properties(${DEVICE_TESTS} PROPERTIES LANGUAGE CUDA)
    target_compile_features(opensn-unit PRIVATE cuda_std_20)
  elseif(OPENSN_WITH_HIP)
    set_source_files_properties(${DEVICE_TESTS} PROPERTIES LANGUAGE HIP)
    set_target_properties(opensn-unit PROPERTIES HIP_STANDARD 20 HIP_STANDARD_REQUIRED ON)
    if(HIP_ON_NVIDIA)
      target_compile_options(opensn-unit PRIVATE $<$<COMPILE_LANGUAGE:HIP>:-ccbin=${CMAKE_CXX_COMPILER}>)
    endif()
  elseif(OPENSN_WITH_SYCL)
    set_source_files_properties(${DEVICE_TESTS} PROPERTIES
      LANGUAGE CXX COMPILE_OPTIONS "${OPENSN_SYCL_COMPILE_OPTIONS}")
    target_link_options(opensn-unit PRIVATE ${OPENSN_SYCL_LINK_OPTIONS})
  endif()
  if(OPENSN_WITH_CUDA OR HIP_ON_NVIDIA)
    # The device headers call constexpr standard library functions, as in libopensngpu.
    target_compile_options(opensn-unit PRIVATE
      $<$<COMPILE_LANGUAGE:CUDA,HIP>:--expt-relaxed-constexpr>)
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

target_compile_options(opensn-unit PRIVATE ${OPENSN_CXX_FLAGS})
