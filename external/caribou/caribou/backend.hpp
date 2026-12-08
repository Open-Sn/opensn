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
    #define __CRB_DEVICE_FUNC__ __device__ inline
    #define __CRB_GLOBAL_FUNC__ __global__
#else
    #define __CRB_DEVICE_FUNC__ inline
    #define __CRB_GLOBAL_FUNC__
#endif

// Kernel attributes
// -----------------

// clang-format off
/**
 * @def CRB_LAUNCH_BOUNDS(max_threads)
 * @brief Largest block size of every launch of a kernel.
 * @details CUDA and HIP: ``__launch_bounds__(max_threads)``. The compiler uses the bound to size the register budget.
 * Without a bound, HIP Clang assumes 1024 threads per block. The second parameter of ``__launch_bounds__`` is not
 * used because it has different meanings on CUDA (minimum resident blocks per multiprocessor) and HIP (minimum warps
 * per execution unit). SYCL: no attribute.
 * @see https://docs.nvidia.com/cuda/cuda-programming-guide/05-appendices/cpp-language-extensions.html#launch-bounds
 * @see https://rocm.docs.amd.com/projects/HIP/en/latest/how-to/hip_cpp_language_extensions.html#max-threads-per-block
 */
#if defined(__NVCC__) || defined(__HIPCC__)
    #define CRB_LAUNCH_BOUNDS(max_threads) __launch_bounds__(max_threads)
#else
    #define CRB_LAUNCH_BOUNDS(max_threads)
#endif

/**
 * @def CRB_MIN_WAVES_PER_EU(min_waves)
 * @brief Smallest number of waves of a kernel that each execution unit (SIMD) of an AMD GPU must hold at one time.
 * @details HIP: ``__attribute__((amdgpu_waves_per_eu(min_waves)))``. The compiler limits the registers of each thread
 * so that ``min_waves`` waves fit on one execution unit and spills what does not fit to scratch memory. Use it with
 * CRB_LAUNCH_BOUNDS, which states the block size, when a kernel needs more resident waves than its block size gives.
 * ``min_waves`` can depend on a template parameter; 1 sets no limit. CUDA and SYCL: no attribute.
 * @see https://clang.llvm.org/docs/AttributeReference.html#amdgpu-waves-per-eu
 * @see https://rocm.docs.amd.com/projects/HIP/en/latest/how-to/hip_cpp_language_extensions.html#min-warps-per-execution-unit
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
 * @see https://docs.nvidia.com/cuda/cuda-programming-guide/05-appendices/cpp-language-extensions.html#grid-constant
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

// Shared memory
// -------------

namespace caribou {

/**
 * @brief Alignment in bytes of the dynamic shared (local) memory of a kernel launch.
 * @details The width of the widest built-in vector type that a kernel can load in one access (``double2``), so a
 * kernel can place any scalar or two-element vector array at the start of the memory.
 */
inline constexpr unsigned int shared_mem_alignment = 16;

/** @brief Element type of the dynamic shared (local) memory, so the memory has the alignment of its type.*/
struct alignas(shared_mem_alignment) SharedMemUnit {
    char bytes[shared_mem_alignment];
};

}  // namespace caribou
