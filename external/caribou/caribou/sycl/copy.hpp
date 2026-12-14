/*
 * Created on Sun, April 26 2026
 *
 * Copyright (c) 2026 quocdang1998
 */
#pragma once

#include <cstddef>  // std::size_t

#include "caribou/backend.hpp"
#include "caribou/device_memory.hpp"
#include "caribou/sycl/stream.hpp"  // caribou::impl::StreamNativeHandle, caribou::impl::get_null_stream_handle

namespace caribou::impl {

template <typename T>
void async_copy(T * dst, const T * src, std::size_t n, StreamNativeHandle stream) {
    stream.memcpy(reinterpret_cast<void *>(dst), reinterpret_cast<const void *>(src), checked_byte_count<T>(n));
}

template <typename T>
void sync_copy(T * dst, const T * src, std::size_t n) {
    StreamNativeHandle & null_stream = get_null_stream_handle();
    null_stream.memcpy(reinterpret_cast<void *>(dst), reinterpret_cast<const void *>(src), checked_byte_count<T>(n));
    synchronize(null_stream);
}

template <typename T>
void copy_h2d(T * dst, const T * src, std::size_t n, StreamNativeHandle stream) {
    async_copy<T>(dst, src, n, stream);
}

template <typename T>
void copy_h2d(T * dst, const T * src, std::size_t n) {
    sync_copy<T>(dst, src, n);
}

template <typename T>
void copy_d2h(T * dst, const T * src, std::size_t n, StreamNativeHandle stream) {
    async_copy<T>(dst, src, n, stream);
}

template <typename T>
void copy_d2h(T * dst, const T * src, std::size_t n) {
    sync_copy<T>(dst, src, n);
}

template <typename T>
void copy_d2d(T * dst, const T * src, std::size_t n, StreamNativeHandle stream) {
    async_copy<T>(dst, src, n, stream);
}

}  // namespace caribou::impl
