/*
 * Created on Sun, April 26 2026
 *
 * Copyright (c) 2026 quocdang1998
 */
#pragma once

#include "caribou/backend.hpp"
#include "caribou/cuhip/api.hpp"        // GPU_API
#include "caribou/cuhip/exception.hpp"  // caribou::impl::check_error
#include "caribou/cuhip/stream.hpp"     // caribou::impl::StreamNativeHandle

namespace caribou::impl {

inline void zero_device_memory(void * ptr, std::size_t bytes, StreamNativeHandle stream) {
    check_error(::GPU_API(MemsetAsync)(ptr, 0, bytes, stream));
}

template <typename T>
T * malloc_device(std::size_t count) {
    T * result;
    check_error(::GPU_API(Malloc)(&result, count * sizeof(T)));
    return result;
}

template <typename T>
void memset_device(T * ptr, std::size_t count) {
    check_error(::GPU_API(Memset)(ptr, 0, count * sizeof(T)));
    // A memset of device memory can return before the device completes it. Wait for the default stream, so that
    // later work on a non-blocking stream cannot run before the clear.
    check_error(::GPU_API(StreamSynchronize)(0));
}

template <typename T>
void free_device(T * ptr) {
    check_error(::GPU_API(Free)(reinterpret_cast<void *>(ptr)));
}

}  // namespace caribou::impl
