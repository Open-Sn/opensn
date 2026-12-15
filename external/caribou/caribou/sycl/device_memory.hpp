/*
 * Created on Sun, April 26 2026
 *
 * Copyright (c) 2026 quocdang1998
 */
#pragma once

#include <cstddef>  // std::size_t
#include <new>      // std::bad_alloc

#include "caribou/backend.hpp"
#include "caribou/sycl/stream.hpp"  // caribou::impl::get_null_stream_handle, caribou::impl::get_owner_stream_handle

namespace caribou::impl {

inline void memset_device(void * ptr, std::size_t bytes, StreamNativeHandle stream) { stream.memset(ptr, 0, bytes); }

template <typename T>
T * malloc_device(std::size_t count) {
    if (count == 0) {
        return nullptr;
    }
    Stream & null_stream = get_null_stream_handle();
    T * result = ::sycl::aligned_alloc_device<T>(256, count, null_stream);
    if (result == nullptr) {
        throw std::bad_alloc();
    }
    return result;
}

template <typename T>
void memset_device(T * ptr, std::size_t count) {
    Stream & null_stream = get_null_stream_handle();
    null_stream.memset(ptr, 0, count * sizeof(T));
    synchronize(null_stream);
}

template <typename T>
void free_device(T * ptr) {
    if (ptr == nullptr) {
        return;
    }
    Stream & owner_stream = get_owner_stream_handle(ptr);
    owner_stream.wait();
    sycl::free(ptr, owner_stream);
}

}  // namespace caribou::impl
