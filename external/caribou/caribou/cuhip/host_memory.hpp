/*
 * Created on Sun, April 26 2026
 *
 * Copyright (c) 2026 quocdang1998
 */
#pragma once

#include <cstddef>  // std::size_t
#include <limits>   // std::numeric_limits
#include <new>      // std::bad_array_new_length

#include "caribou/backend.hpp"
#include "caribou/cuhip/api.hpp"          // GPU_API
#include "caribou/cuhip/exception.hpp"    // caribou::impl::check_error
#include "caribou/cuhip/memory_info.hpp"  // caribou::impl::get_allocation_device
#include "caribou/device_memory_usage.hpp"

namespace caribou::impl {

// Host allocator
// --------------

template <typename T, typename Flag>
class HostAllocator {
  public:
    using value_type = T;

    HostAllocator() noexcept = default;
    template <class U, typename F>
    HostAllocator(const impl::HostAllocator<U, F> & src) noexcept {}

    /** @brief Allocate page-locked memory. The bytes count as pinned host memory in the current category.*/
    T * allocate(std::size_t n) {
        if (n == 0) {
            return nullptr;
        }
        if (n > std::numeric_limits<std::size_t>::max() / sizeof(T)) {
            throw std::bad_array_new_length();
        }
        MemoryReservationGuard guard(MemoryKind::pinned_host, get_allocation_device(), n * sizeof(T));
        T * result = nullptr;
        check_error(::GPU_API(HostAlloc)(reinterpret_cast<void **>(&result), n * sizeof(T), Flag::value));
        track_host_memory(result, guard);
        return result;
    }
    void deallocate(T * ptr, std::size_t n) noexcept {
        if (ptr) {
            // Remove the record before the free, because another thread can get the same address after it.
            untrack_host_memory(ptr);
            static_cast<void>(::GPU_API(FreeHost)(ptr));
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

    template <class U, typename F>
    constexpr bool operator==(const impl::HostAllocator<U, F> & other) const noexcept {
        return true;
    }
    template <class U, typename F>
    constexpr bool operator!=(const impl::HostAllocator<U, F> & other) const noexcept {
        return false;
    }
};

template <typename T>
using PageLockedHostAllocator = HostAllocator<T, std::integral_constant<unsigned int, GPU_API(HostAllocDefault)>>;
template <typename T>
using MappedHostAllocator = HostAllocator<T, std::integral_constant<unsigned int, GPU_API(HostAllocMapped)>>;

// Mmemory pin
// -----------

template <typename T>
void pin_memory(T * ptr, std::size_t capacity) {
    MemoryReservationGuard guard(MemoryKind::registered_host, get_allocation_device(), capacity * sizeof(T));
    check_error(::GPU_API(HostRegister)(ptr, capacity * sizeof(T), GPU_API(HostRegisterDefault)));
    track_host_memory(ptr, guard);
}

template <typename T>
void unpin_memory(T * ptr) {
    if (ptr) {
        untrack_host_memory(ptr);
        static_cast<void>(::GPU_API(HostUnregister)(ptr));
    }
}

}  // namespace caribou::impl
