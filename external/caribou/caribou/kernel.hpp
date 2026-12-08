/*
 * Created on Mon, November 16 2026
 *
 * Copyright (c) 2026 quocdang1998
 */
#pragma once

#include <cstddef>      // std::size_t
#include <cstdint>      // std::uint32_t
#include <type_traits>  // std::is_trivially_copyable_v, std::remove_cvref_t
#include <utility>      // std::move

#include "caribou/backend.hpp"
#include "caribou/dim3.hpp"    // caribou::Dim3
#include "caribou/index.hpp"   // caribou::Index
#include "caribou/stream.hpp"  // caribou::Stream
#include BACKEND(kernel.hpp)   // caribou::impl::KernelLauncher

namespace caribou {

/**
 * @brief Backend-agnostic launcher for a compile-time GPU kernel.
 * @details This wrapper exposes a CUDA/HIP-like launch configuration while dispatching to the active GPU backend. For
 * CUDA/HIP, ``Kernel`` is launched as a global kernel with the configured grid, block, dynamic shared memory and
 * stream. For SYCL, ``Kernel`` is invoked from a ``parallel_for`` over the equivalent ``sycl::nd_range<3>``. In all
 * backends, the launcher injects a caribou::Index value as the first kernel argument, so kernels can query local,
 * group and global indices through a unified API.
 *
 * Example:
 * @code {.cu}
 * __CRB_GLOBAL_FUNC__ void saxpy_kernel(caribou::Index index, std::uint32_t n, double alpha, const double * x,
 *                                       double * y) {
 *     const std::uint32_t i = index.get_global_id<0>();
 *     if (i < n) {
 *         y[i] += alpha * x[i];
 *     }
 * }
 *
 * void saxpy(std::uint32_t n, double alpha, const double * x, double * y, caribou::Stream & stream) {
 *     const caribou::Dim3 block(128);
 *     const caribou::Dim3 grid((n + block.x - 1) / block.x);
 *     caribou::KernelLauncher<saxpy_kernel>(grid, block, 0, stream)(n, alpha, x, y);
 * }
 * @endcode
 * @tparam Kernel Pointer to the kernel entry point. The kernel takes caribou::Index as its first argument, followed by
 * trivially-copyable user arguments.
 * @tparam SubGroupSize Sub-group size that the kernel requires, or zero for no requirement. For SYCL, a nonzero value
 * adds ``[[sycl::reqd_sub_group_size(SubGroupSize)]]`` to the kernel. The launch then fails on a device that does not
 * support this size, so check it first with caribou::supports_sub_group_size. CUDA and HIP do not use the value: the
 * warp (wavefront) size of the device applies. Check it with caribou::supports_sub_group_size too.
 * @see https://registry.khronos.org/SYCL/specs/sycl-2020/html/sycl-2020.html#table.kernel.attributes
 */
template <auto Kernel, std::uint32_t SubGroupSize = 0>
class KernelLauncher : public impl::KernelLauncher<Kernel, SubGroupSize> {
  public:
    /**
     * @brief Construct a launcher with a fixed execution configuration.
     * @param grid Grid dimensions (number of blocks) in CUDA/HIP ordering.
     * @param block Block dimensions in CUDA/HIP ordering.
     * @param dynamic_shared_mem Dynamic shared-memory size in bytes.
     * @param stream Stream or queue used for kernel submission.
     * @note For SYCL, the grid and block dimensions are converted internally to the global and local ranges of a
     * ``sycl::nd_range<3>``.
     */
    KernelLauncher(const Dim3 & grid, const Dim3 & block, std::size_t dynamic_shared_mem = 0,
                   Stream stream = Stream::get_null_stream()) :
    impl::KernelLauncher<Kernel, SubGroupSize>(dynamic_shared_mem, std::move(stream)) {
        this->set_grid_block(grid, block);
    }

    /**
     * @brief Launch the bound kernel with the stored configuration.
     * @details The launch is asynchronous with respect to the host. A caribou::Index is prepended to @p args.
     * @param args Kernel arguments forwarded to ``Kernel`` (copied by value to the device).
     */
    template <typename... Args>
    requires(std::is_trivially_copyable_v<std::remove_cvref_t<Args>> && ...)
    void operator()(const Args &... args) const {
        this->launch(args...);
    }

    /**
     * @brief Launch and check submission errors without waiting for execution.
     * @details Synchronize the stream separately to report asynchronous execution errors.
     */
    template <typename... Args>
    requires(std::is_trivially_copyable_v<std::remove_cvref_t<Args>> && ...)
    void launch_checked(const Args &... args) const {
        this->launch(args...);
        impl::check_last_launch();
    }

    /**
     * @brief Update the launch grid and block dimensions.
     * @param grid Grid dimensions (number of blocks) in CUDA/HIP ordering.
     * @param block Block dimensions in CUDA/HIP ordering.
     */
    void set_grid_block(const Dim3 & grid, const Dim3 & block) { this->set_launch_range(grid, block); }

    /**
     * @brief Set the dynamic shared-memory size used for subsequent launches.
     * @note For SYCL, nonzero dynamic shared memory is mapped to a ``sycl::local_accessor`` of 16-byte aligned elements.
     */
    void set_shared_mem(std::size_t dynamic_shared_mem) { this->dynamic_shared_mem_ = dynamic_shared_mem; }
};

#if defined(__NVCC__) || defined(__HIPCC__)
/**
 * @brief Launch a CUDA/HIP kernel without the caribou::Index argument.
 * @details The kernel receives only the given arguments, so the first of them is at offset zero of the kernel
 * arguments. Use it for kernels that read their first argument through caribou::get_kernel_argument_base. Not
 * available for SYCL.
 * @tparam Kernel CUDA/HIP kernel. Its parameters are exactly the launch arguments.
 */
template <auto Kernel>
class RawKernelLauncher : public impl::RawKernelLauncher<Kernel> {
  public:
    /**
     * @brief Constructor.
     * @param grid Grid dimensions (number of blocks).
     * @param block Block dimensions.
     * @param dynamic_shared_mem Dynamic shared memory per block in bytes.
     * @param stream Stream that receives the launch.
     */
    RawKernelLauncher(const Dim3 & grid, const Dim3 & block, std::size_t dynamic_shared_mem, Stream stream) :
    impl::RawKernelLauncher<Kernel>(grid, block, dynamic_shared_mem, std::move(stream)) {}

    /** @brief Launch the kernel and throw if the launch reports an error.*/
    template <typename... Args>
    requires(std::is_trivially_copyable_v<std::remove_cvref_t<Args>> && ...)
    void launch_checked(const Args &... args) const {
        this->launch(args...);
        impl::check_last_launch();
    }
};

/**
 * @brief Address of the first kernel argument, read from the kernel argument segment on AMD GPUs.
 * @details On AMD GPUs the first kernel argument is at offset zero of the kernel argument segment, so the kernel can
 * read it in place. Use it only in kernels launched with RawKernelLauncher whose first parameter is ``argument``,
 * and check the layout of the parameter list at compile time. Other targets return ``argument``.
 * @see https://llvm.org/docs/AMDGPUUsage.html#amdgpu-amdhsa-initial-kernel-execution-state
 */
template <typename T>
__device__ inline const T * get_kernel_argument_base(const T * argument) {
    #if defined(__HIP_DEVICE_COMPILE__) && defined(__AMDGCN__)
    (void) argument;
    return reinterpret_cast<const T *>(__builtin_amdgcn_kernarg_segment_ptr());
    #else
    return argument;
    #endif
}
#endif

}  // namespace caribou
