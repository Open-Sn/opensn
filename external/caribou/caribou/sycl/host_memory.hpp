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

// Host allocator
// --------------

template <typename T>
class HostAllocator {
  public:
    using value_type = T;

    HostAllocator() noexcept = default;
    template <class U>
    HostAllocator(const impl::HostAllocator<U> & src) noexcept {}

    T * allocate(std::size_t n) {
        if (n == 0) {
            return nullptr;
        }
        StreamNativeHandle & null_stream = get_null_stream_handle();
        T * result = ::sycl::malloc_host<T>(n, null_stream);
        null_stream.wait_and_throw();
        if (result == nullptr) {
            throw std::bad_alloc();
        }
        return result;
    }
    void deallocate(T * ptr, std::size_t n) noexcept {
        if (ptr) {
            StreamNativeHandle & owner_stream = get_owner_stream_handle(ptr);
            sycl::free(ptr, owner_stream);
            owner_stream.wait_and_throw();
        }
    }

    template <class U, class... Args>
    void construct(U * p, Args &&... args) {
        ::new (reinterpret_cast<void *>(p)) U(std::forward<Args>(args)...);
    }
    template <class U>
    void destroy(U * p) {
        p->~U();
    }

    template <class U>
    constexpr bool operator==(const impl::HostAllocator<U> & other) const noexcept {
        return true;
    }
    template <class U>
    constexpr bool operator!=(const impl::HostAllocator<U> & other) const noexcept {
        return false;
    }
};

template <typename T>
using PageLockedHostAllocator = HostAllocator<T>;
template <typename T>
using MappedHostAllocator = HostAllocator<T>;

// Mmemory pin
// -----------

template <typename T>
void pin_memory(T * ptr, std::size_t capacity) {}

template <typename T>
void unpin_memory(T * ptr) {}

}  // namespace caribou::impl
