/*
 * Created on Sat, April 25 2026
 *
 * Copyright (c) 2026 quocdang1998
 */
#pragma once

// Load backend headers
// --------------------

#if defined(__NVCC__)
    #include <cuda_runtime.h>
#elif defined(__HIPCC__)
    #include <hip/hip_runtime.h>
#elif defined(SYCL_LANGUAGE_VERSION) && defined(__INTEL_LLVM_COMPILER)
    #include <sycl/sycl.hpp>
#else
    #error "Unsupported GPU backend"
#endif

#define BACKEND_STRINGIFY_IMPL(x) #x
#define BACKEND_STRINGIFY(x) BACKEND_STRINGIFY_IMPL(x)
// clang-format off
#if defined(__NVCC__) || defined(__HIPCC__)
    #define BACKEND(header) BACKEND_STRINGIFY(caribou/cuhip/header)
#elif defined(SYCL_LANGUAGE_VERSION) && defined(__INTEL_LLVM_COMPILER)
    #define BACKEND(header) BACKEND_STRINGIFY(caribou/sycl/header)
#endif
// clang-format on

// Device function
// ---------------

#if defined(__NVCC__) || defined(__HIPCC__)
    #define CRB_HOST_DEVICE __host__ __device__
    #define __CRB_DEVICE_FUNC__ __device__ inline
    #define __CRB_GLOBAL_FUNC__ __global__
#else
    #define CRB_HOST_DEVICE
    #define __CRB_DEVICE_FUNC__ inline
    #define __CRB_GLOBAL_FUNC__
#endif

// Kernel attributes
// -----------------

// clang-format off
/**
 * @def CRB_LAUNCH_BOUNDS(max_threads)
 * @brief Largest block size of every launch of a kernel.
 * @details CUDA and HIP: ``__launch_bounds__(max_threads)``. SYCL: no attribute.
 */
#if defined(__NVCC__) || defined(__HIPCC__)
    #define CRB_LAUNCH_BOUNDS(max_threads) __launch_bounds__(max_threads)
#else
    #define CRB_LAUNCH_BOUNDS(max_threads)
#endif

/**
 * @def CRB_MIN_WAVES_PER_EU(min_waves)
 * @brief Request a minimum number of resident waves per execution unit on AMD GPUs.
 * @details ``min_waves`` can depend on a template parameter; 1 sets no limit. CUDA and SYCL: no attribute.
 */
#if defined(__HIPCC__)
    #define CRB_MIN_WAVES_PER_EU(min_waves) __attribute__((amdgpu_waves_per_eu(min_waves)))
#else
    #define CRB_MIN_WAVES_PER_EU(min_waves)
#endif

/**
 * @def CRB_GRID_CONSTANT
 * @brief Read a by-value kernel parameter through one address for the grid, without a copy per thread.
 * @details The parameter must be const. HIP and SYCL: no attribute.
 */
#if defined(__NVCC__)
    #define CRB_GRID_CONSTANT __grid_constant__
#else
    #define CRB_GRID_CONSTANT
#endif

/**
 * @def CRB_INLINE_CALL
 * @brief Statement attribute that requires the compiler to inline the calls in the statement.
 * @details CUDA: no attribute.
 */
#if (defined(__HIPCC__) || (defined(SYCL_LANGUAGE_VERSION) && defined(__INTEL_LLVM_COMPILER))) && defined(__clang__)
    #define CRB_INLINE_CALL [[clang::always_inline]]
#else
    #define CRB_INLINE_CALL
#endif
// clang-format on

// Shared memory
// -------------

namespace caribou {

/**
 * @brief Alignment in bytes of the dynamic shared (local) memory of a kernel launch.
 * @details A kernel can place scalars and 16-byte vectors such as ``double2`` at the start of the memory.
 */
inline constexpr unsigned int shared_mem_alignment = 16;

/** @brief Element type of the dynamic shared (local) memory, so the memory has the alignment of its type.*/
struct alignas(shared_mem_alignment) SharedMemUnit {
    char bytes[shared_mem_alignment];
};

}  // namespace caribou
