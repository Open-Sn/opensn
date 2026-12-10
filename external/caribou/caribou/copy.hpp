/*
 * Created on Sat, April 25 2026
 *
 * Copyright (c) 2026 quocdang1998
 */
#pragma once

#include <concepts>     // std::same_as
#include <cstddef>      // std::size_t
#include <stdexcept>    // std::invalid_argument
#include <type_traits>  // std::is_trivially_copyable, std::remove_cvref_t
#include <vector>       // std::vector

#include "caribou/backend.hpp"
#include "caribou/device_memory.hpp"  // caribou::DeviceMemory
#include "caribou/host_vector.hpp"    // caribou::HostVector, caribou::MemoryPinningManager
#include "caribou/stream.hpp"         // caribou::Stream
#include BACKEND(copy.hpp)            // caribou::impl::copy_h2d, caribou::impl::copy_d2h,
                                      // caribou::impl::copy_d2d

namespace caribou {

// Pointer copies
// --------------

/**
 * @brief Submit a copy of @p n elements from host memory @p src to device memory @p dst on @p stream.
 * @details The function returns after it submits the copy, also for the default stream. Synchronize the stream, or
 * wait for an event recorded after the copy, before the host changes @p src or a later operation that is not ordered
 * after the copy on @p stream uses @p dst. A copy of zero elements does nothing.
 * @param dst Device memory of at least @p n elements.
 * @param src Host memory of at least @p n elements. Pinned host memory lets the copy run asynchronously.
 * @param n Number of elements.
 * @param stream Stream (CUDA/HIP) or queue (SYCL) on which the copy runs.
 */
template <typename T>
requires std::is_trivially_copyable<T>::value
void copy_h2d(T * dst, const T * src, std::size_t n, Stream & stream) {
    if (n != 0) {
        impl::copy_h2d(dst, src, n, impl::get_handle(stream));
    }
}

/**
 * @brief Copy @p n elements from host memory @p src to device memory @p dst and wait until the copy is complete.
 * @details A copy of zero elements does nothing.
 */
template <typename T>
requires std::is_trivially_copyable<T>::value
void copy_h2d(T * dst, const T * src, std::size_t n) {
    if (n != 0) {
        impl::copy_h2d(dst, src, n);
    }
}

/**
 * @brief Submit a copy of @p n elements from device memory @p src to host memory @p dst on @p stream.
 * @details The function returns after it submits the copy, also for the default stream. Synchronize the stream, or
 * wait for an event recorded after the copy, before the host reads @p dst. A copy of zero elements does nothing.
 * @param dst Host memory of at least @p n elements. Pinned host memory lets the copy run asynchronously.
 * @param src Device memory of at least @p n elements.
 * @param n Number of elements.
 * @param stream Stream (CUDA/HIP) or queue (SYCL) on which the copy runs.
 */
template <typename T>
requires std::is_trivially_copyable<T>::value
void copy_d2h(T * dst, const T * src, std::size_t n, Stream & stream) {
    if (n != 0) {
        impl::copy_d2h(dst, src, n, impl::get_handle(stream));
    }
}

/**
 * @brief Copy @p n elements from device memory @p src to host memory @p dst and wait until the copy is complete.
 * @details A copy of zero elements does nothing.
 */
template <typename T>
requires std::is_trivially_copyable<T>::value
void copy_d2h(T * dst, const T * src, std::size_t n) {
    if (n != 0) {
        impl::copy_d2h(dst, src, n);
    }
}

/**
 * @brief Submit a copy of @p n elements from device memory @p src to device memory @p dst on @p stream.
 * @details The function returns after it submits the copy, also for the default stream. The ranges must not overlap.
 * A copy of zero elements does nothing.
 * @param dst Device memory of at least @p n elements.
 * @param src Device memory of at least @p n elements.
 * @param n Number of elements.
 * @param stream Stream (CUDA/HIP) or queue (SYCL) on which the copy runs.
 */
template <typename T>
requires std::is_trivially_copyable<T>::value
void copy_d2d(T * dst, const T * src, std::size_t n, Stream & stream) {
    if (n != 0) {
        impl::copy_d2d(dst, src, n, impl::get_handle(stream));
    }
}

// Container copies
// ----------------

/**
 * @brief Copy data from host to device.
 * @details Copy n elements from src+i to dst+j.
 * @note In case of using default stream, the current thread is blocked until the copy is complete.
 */
template <typename T, typename S = Stream>
requires std::is_trivially_copyable<T>::value && std::same_as<std::remove_cvref_t<S>, Stream>
void copy(DeviceMemory<T> & dst, const HostVector<T> & src, std::size_t n, std::size_t i = 0, std::size_t j = 0,
          S && stream = Stream::get_null_stream()) {
    if (i + n > src.capacity()) {
        throw std::invalid_argument("Overflown memory range on host vector.\n");
    }
    if (j + n > dst.size()) {
        throw std::invalid_argument("Overflown memory range on device vector.\n");
    }
    impl::copy_h2d(dst.get() + j, src.data() + i, n, stream);
    if (stream.is_default()) {
        stream.synchronize();
    }
}

/**
 * @brief Copy data from host to device for pinned memory.
 * @details Copy n elements from src+i to dst+j.
 * @note In case of using default stream, the current thread is blocked until the copy is complete.
 */
template <typename T, typename S = Stream>
requires std::is_trivially_copyable<T>::value && std::same_as<std::remove_cvref_t<S>, Stream>
void copy(DeviceMemory<T> & dst, MemoryPinningManager<T> & src, std::size_t n, std::size_t i = 0, std::size_t j = 0,
          S && stream = Stream::get_null_stream()) {
    if (i + n > src.size()) {
        throw std::invalid_argument("Overflown memory range on host vector.\n");
    }
    if (j + n > dst.size()) {
        throw std::invalid_argument("Overflown memory range on device vector.\n");
    }
    impl::copy_h2d(dst.get() + j, src.ptr() + i, n, stream);
    if (stream.is_default()) {
        stream.synchronize();
    }
}

/**
 * @brief Copy data from host to device for a vector.
 * @details Copy n elements from src+i to dst+j.
 */
template <typename T>
requires std::is_trivially_copyable<T>::value
void copy(DeviceMemory<T> & dst, const std::vector<T> & src, std::size_t n, std::size_t i = 0, std::size_t j = 0) {
    if (i + n > src.size()) {
        throw std::invalid_argument("Overflown memory range on host vector.\n");
    }
    if (j + n > dst.size()) {
        throw std::invalid_argument("Overflown memory range on device vector.\n");
    }
    impl::copy_h2d(dst.get() + j, src.data() + i, n);
}

/**
 * @brief Copy data from device to host.
 * @details Copy n elements from src+i to dst+j.
 * @note In case of using default stream, the current thread is blocked until the copy is complete.
 */
template <typename T, typename S = Stream>
requires std::is_trivially_copyable<T>::value && std::same_as<std::remove_cvref_t<S>, Stream>
void copy(HostVector<T> & dst, const DeviceMemory<T> & src, std::size_t n, std::size_t i = 0, std::size_t j = 0,
          S && stream = Stream::get_null_stream()) {
    if (i + n > src.size()) {
        throw std::invalid_argument("Overflown memory range on device vector.\n");
    }
    if (j + n > dst.capacity()) {
        throw std::invalid_argument("Overflown memory range on host vector.\n");
    }
    impl::copy_d2h(dst.data() + j, src.get() + i, n, stream);
    if (stream.is_default()) {
        stream.synchronize();
    }
}

/**
 * @brief Copy data from device to host.
 * @details Copy n elements from src+i to dst+j.
 * @note In case of using default stream, the current thread is blocked until the copy is complete.
 */
template <typename T, typename S = Stream>
requires std::is_trivially_copyable<T>::value && std::same_as<std::remove_cvref_t<S>, Stream>
void copy(MemoryPinningManager<T> & dst, const DeviceMemory<T> & src, std::size_t n, std::size_t i = 0,
          std::size_t j = 0, S && stream = Stream::get_null_stream()) {
    if (i + n > src.size()) {
        throw std::invalid_argument("Overflown memory range on device vector.\n");
    }
    if (j + n > dst.size()) {
        throw std::invalid_argument("Overflown memory range on host vector.\n");
    }
    impl::copy_d2h(dst.ptr() + j, src.get() + i, n, stream);
    if (stream.is_default()) {
        stream.synchronize();
    }
}

/**
 * @brief Copy data from device to host for a vector.
 * @details Copy n elements from src+i to dst+j.
 */
template <typename T>
requires std::is_trivially_copyable<T>::value
void copy(std::vector<T> & dst, const DeviceMemory<T> & src, std::size_t n, std::size_t i = 0, std::size_t j = 0) {
    if (i + n > src.size()) {
        throw std::invalid_argument("Overflown memory range on device vector.\n");
    }
    if (j + n > dst.size()) {
        throw std::invalid_argument("Overflown memory range on host vector.\n");
    }
    impl::copy_d2h(dst.data() + j, src.get() + i, n);
}

/**
 * @brief Copy data from device to device.
 * @details Copy n elements from src+i to dst+j.
 * @note In case of using default stream, the current thread is blocked until the copy is complete.
 */
template <typename T, typename S = Stream>
requires std::is_trivially_copyable<T>::value && std::same_as<std::remove_cvref_t<S>, Stream>
void copy(DeviceMemory<T> & dst, const DeviceMemory<T> & src, std::size_t n, std::size_t i = 0, std::size_t j = 0,
          S && stream = Stream::get_null_stream()) {
    if (i + n > src.size()) {
        throw std::invalid_argument("Overflown memory range on device vector.\n");
    }
    if (j + n > dst.size()) {
        throw std::invalid_argument("Overflown memory range on device vector.\n");
    }
    impl::copy_d2d(dst.get() + j, src.get() + i, n, stream);
    if (stream.is_default()) {
        stream.synchronize();
    }
}

}  // namespace caribou
