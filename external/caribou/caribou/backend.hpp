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

// -----------------

// clang-format off
/**
 * @def CRB_LAUNCH_BOUNDS(max_threads)
 * @brief Largest block size of every launch of a kernel.
 * @details CUDA and HIP: ``__launch_bounds__(max_threads)``. The compiler uses the bound to size the register budget.
 * Without a bound, HIP Clang assumes 1024 threads per block. The second parameter of ``__launch_bounds__`` is not
 * used because it has different meanings on CUDA (minimum resident blocks per multiprocessor) and HIP (minimum warps
 * per execution unit). SYCL: no attribute.
 */
#if defined(__NVCC__) || defined(__HIPCC__)
    #define CRB_LAUNCH_BOUNDS(max_threads) __launch_bounds__(max_threads)
#else
    #define CRB_LAUNCH_BOUNDS(max_threads)
#endif

/**
 * @def CRB_MIN_WAVES_PER_EU(min_waves)
 * @brief Request a minimum number of resident waves per execution unit on AMD GPUs.
 * @details HIP: ``__attribute__((amdgpu_waves_per_eu(min_waves)))``. The compiler can constrain register usage
 * to meet the request. Other resource limits can reduce occupancy.
 * ``min_waves`` can depend on a template parameter; 1 sets no limit. CUDA and SYCL: no attribute.
 */
#if defined(__HIPCC__)
    #define CRB_MIN_WAVES_PER_EU(min_waves) __attribute__((amdgpu_waves_per_eu(min_waves)))
#else
    #define CRB_MIN_WAVES_PER_EU(min_waves)
#endif

/**
 * @def CRB_GRID_CONSTANT
 * @brief Read a by-value kernel parameter through one address for the grid, without a copy per thread.
 * @details CUDA: ``__grid_constant__`` (the parameter must be const). HIP and SYCL: empty.
 */
#if defined(__NVCC__)
    #define CRB_GRID_CONSTANT __grid_constant__
#else
    #define CRB_GRID_CONSTANT
#endif

/**
 * @def CRB_INLINE_CALL
 * @brief Statement attribute that requires the compiler to inline the calls in the statement.
 * @details Clang-based compilers (HIP Clang, icpx for SYCL): ``[[clang::always_inline]]``. nvcc: empty; mark the
 * callee ``__forceinline__`` where nvcc must inline it.
 */
#if (defined(__HIPCC__) || (defined(SYCL_LANGUAGE_VERSION) && defined(__INTEL_LLVM_COMPILER))) && defined(__clang__)
    #define CRB_INLINE_CALL [[clang::always_inline]]
#else
    #define CRB_INLINE_CALL
#endif
// clang-format on

// -------------

namespace caribou {

/**
 * @brief Alignment in bytes of the dynamic shared (local) memory of a kernel launch.
 * @details A kernel can place scalars and 16-byte vectors such as ``double2`` at the start of the memory.
 */
inline constexpr unsigned int shared_mem_alignment = 16;

/** @brief Name of the GPU backend, for messages. */
#if defined(__NVCC__)
inline constexpr const char * backend_name = "CUDA";
#elif defined(__HIPCC__)
inline constexpr const char * backend_name = "HIP";
#else
inline constexpr const char * backend_name = "SYCL";
#endif

/**
 * @brief Lanes of one warp, wavefront or sub-group that kernels can assume at compile time.
 * @details CUDA: 32. The multiprocessor executes "groups of 32 parallel threads called warps" (CUDA C++ Programming
 * Guide 13.4, section 7.1 SIMT Architecture). HIP: 64, the wavefront of CDNA GPUs, "32 (RDNA) or 64 (CDNA) threads"
 * (HIP documentation, Hardware implementation, Compute unit architecture,
 * https://rocm.docs.amd.com/projects/HIP/en/latest/understand/hardware_implementation.html). SYCL: 32, a sub-group
 * size of Intel Xe-HPC and Xe-LPG GPUs (oneAPI GPU Optimization Guide 2025-2, Thread Mapping and GPU Occupancy,
 * https://www.intel.com/content/www/us/en/docs/oneapi/optimization-guide-gpu/2025-2/thread-mapping-and-gpu-occupancy.html).
 * A kernel that relies on it checks supports_sub_group_size at run time.
 */
#if defined(__HIPCC__)
inline constexpr unsigned int wave_size = 64;
#else
inline constexpr unsigned int wave_size = 32;
#endif

/**
 * @brief True in AMD GPU device code, where HIP Clang fuses a product with the sum it feeds into one fused
 * multiply-add.
 * @details Code that must reproduce the rounding of such an expression in another form uses fma on this backend and
 * separately rounded operations on the others.
 */
#if defined(__HIP_DEVICE_COMPILE__) && defined(__AMDGCN__)
inline constexpr bool device_fuses_multiply_add = true;
#else
inline constexpr bool device_fuses_multiply_add = false;
#endif

/** @brief Add two doubles, rounded once, without contracting the sum with a product that feeds it. */
__CRB_DEVICE_FUNC__ double add_rn(double a, double b) {
#ifdef __CUDA_ARCH__
    return __dadd_rn(a, b);
#else
    #if defined(__clang__) && !defined(__NVCC__)
        #pragma clang fp contract(off)
    #endif
    return a + b;
#endif
}

/** @brief Element type of the dynamic shared (local) memory, so the memory has the alignment of its type.*/
struct alignas(shared_mem_alignment) SharedMemUnit {
    char bytes[shared_mem_alignment];
};

}  // namespace caribou
