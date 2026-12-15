/*
 * Created on Sun, April 26 2026
 *
 * Copyright (c) 2026 quocdang1998
 */
#pragma once

#include <atomic>   // std::atomic
#include <cassert>  // assert
#include <cstdint>  // std::uint64_t
#include <limits>   // std::numeric_limits
#include <new>      // std::bad_alloc
#include <utility>  // std::exchange

#include <cstddef>
#include <memory>

namespace caribou::impl {

/**
 * @brief Counter of requested live device bytes and their high-water mark across host threads.
 * @details Reserve the bytes before the backend call. Release them after the free or after a failed allocation. A
 * successful allocation commits the reserved total that its reservation saw. The peak is then an upper bound on the
 * live requested bytes, also when backend calls on different threads overlap.
 *
 * All members are thread safe. The operations use relaxed atomics. Synchronize the allocating and freeing host
 * threads with the reader before reading the tracked live count. The peak can include overlapping reservations,
 * including a reservation that later fails.
 *
 * A reservation that would overflow the count fails with ``std::bad_alloc``. The release method clamps the count at 0
 * if it gets more bytes than are live. Debug builds assert on this underflow.
 */
class DeviceMemoryUsage {
  public:
    /**
     * @brief Add bytes to the live count before a backend allocation.
     * @details If the sum cannot be represented, ``std::bad_alloc`` is thrown and the live count does not change.
     * @param bytes Number of bytes that the allocation requests.
     * @return Live count after this reservation. Give it to commit if the allocation succeeds.
     */
    [[nodiscard]]
    std::uint64_t reserve(std::uint64_t bytes) {
        constexpr auto max_bytes = std::numeric_limits<std::uint64_t>::max();
        auto live = live_.load(std::memory_order_relaxed);
        std::uint64_t total = 0;
        do {
            if (bytes > max_bytes - live) {
                throw std::bad_alloc();
            }
            total = live + bytes;
        } while (!live_.compare_exchange_weak(live, total, std::memory_order_relaxed));
        return total;
    }

    /**
     * @brief Record the live count of a successful allocation in the peak.
     * @param reserved_total Value that reserve returned for this allocation.
     */
    void commit(std::uint64_t reserved_total) noexcept {
        auto peak = peak_.load(std::memory_order_relaxed);
        while (reserved_total > peak && !peak_.compare_exchange_weak(peak, reserved_total, std::memory_order_relaxed)) {
        }
    }

    /**
     * @brief Remove bytes from the live count after a free or a failed allocation.
     * @details The live count does not go below 0. Debug builds assert when @p bytes is larger than the live count.
     * @param bytes Number of bytes that a matching reserve added.
     */
    void release(std::uint64_t bytes) noexcept {
        auto live = live_.load(std::memory_order_relaxed);
        std::uint64_t remaining = 0;
        do {
            assert(bytes <= live && "device memory count released more bytes than are live");
            remaining = bytes > live ? 0 : live - bytes;
        } while (!live_.compare_exchange_weak(live, remaining, std::memory_order_relaxed));
    }

    /**
     * @brief Get the high-water mark of the committed live counts, in bytes.
     * @details The value is an upper bound on the peak live requested bytes only after every allocating thread
     * synchronizes with the calling thread.
     */
    std::uint64_t peak_bytes() const noexcept { return peak_.load(std::memory_order_relaxed); }

    /**
     * @brief Get the live count, in bytes.
     * @details The value is exact only after every thread that reserves or releases bytes synchronizes with the calling
     * thread.
     */
    std::uint64_t live_bytes() const noexcept { return live_.load(std::memory_order_relaxed); }

  private:
    /** @brief Requested bytes that reservations or allocations hold now.*/
    std::atomic<std::uint64_t> live_{0};
    /** @brief Largest live count that a successful allocation committed.*/
    std::atomic<std::uint64_t> peak_{0};
};

/** @brief Device memory counter of this process, which caribou::DeviceMemory updates.*/
inline constinit DeviceMemoryUsage device_memory_usage;

/** @brief Guard that removes a reservation if the backend allocation fails.*/
class MemoryReservationGuard {
  public:
    explicit MemoryReservationGuard(std::uint64_t bytes) :
    bytes_(bytes), reserved_total_(device_memory_usage.reserve(bytes)) {}
    MemoryReservationGuard(const MemoryReservationGuard &) = delete;
    MemoryReservationGuard & operator=(const MemoryReservationGuard &) = delete;

    ~MemoryReservationGuard() {
        if (bytes_ != 0) {
            device_memory_usage.release(bytes_);
        }
    }

    /** @brief Commit a successful allocation and return its byte count.*/
    std::uint64_t commit() noexcept {
        device_memory_usage.commit(reserved_total_);
        return std::exchange(bytes_, 0);
    }

  private:
    std::uint64_t bytes_;
    std::uint64_t reserved_total_;
};

}  // namespace caribou::impl

namespace caribou {

/** @brief Live and peak requested bytes of one counter.*/
struct MemoryUsage {
    /** @brief Tracked requested bytes, including in-flight reservations.*/
    std::uint64_t live_bytes = 0;
    /** @brief Upper bound on the peak of tracked device allocations.*/
    std::uint64_t peak_bytes = 0;
};

/**
 * @brief Get the live and peak requested device bytes of this process, over all devices.
 * @details For a consistent result, stop all allocating and freeing host threads, for example by joining them, before
 * the call. Synchronizing a GPU stream does not synchronize the host threads.
 * @return Live and peak tracked bytes of caribou::DeviceMemory allocations.
 */
inline MemoryUsage get_device_memory_usage(void) noexcept {
    return {impl::device_memory_usage.live_bytes(), impl::device_memory_usage.peak_bytes()};
}

}  // namespace caribou

#if defined(__NVCC__) || defined(__HIPCC__) || (defined(SYCL_LANGUAGE_VERSION) && defined(__INTEL_LLVM_COMPILER))
    #include "caribou/backend.hpp"
    #include "caribou/stream.hpp"
    #include BACKEND(device_memory.hpp)

namespace caribou::impl {

// SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://opensn.github.io/>
// SPDX-License-Identifier: MIT

/** @brief Convert an element count to bytes, rejecting unrepresentable counts. */
template <typename T>
constexpr std::size_t checked_byte_count(std::size_t n) {
    if (n > std::numeric_limits<std::size_t>::max() / sizeof(T)) {
        throw std::bad_array_new_length();
    }
    return n * sizeof(T);
}

}  // namespace caribou::impl

namespace caribou {

/** @brief Deleter for ``cudaFree``, ``hipFree`` or ``sycl::free``.*/
template <typename T>
class DeviceMemoryDeleter {
  public:
    /** @brief Default constructor.*/
    constexpr DeviceMemoryDeleter(void) = default;

    /** @brief Count the allocation bytes until the memory is freed.*/
    explicit constexpr DeviceMemoryDeleter(std::uint64_t bytes) : tracked_bytes(bytes) {}

    /** @brief Copy constructor.*/
    template <class U>
    DeviceMemoryDeleter(const DeviceMemoryDeleter<U> & other) noexcept : tracked_bytes(other.tracked_bytes) {}

    /** @brief Call operator.*/
    inline void operator()(T * ptr) const {
        if (ptr) {
            impl::free_device<T>(ptr);
            release_bytes();
        }
    }

    /** @brief Remove this allocation from the device memory count of the process.*/
    void release_bytes() const noexcept {
        if (tracked_bytes != 0) {
            impl::device_memory_usage.release(tracked_bytes);
        }
    }

    /** @brief Number of bytes that this deleter removes from the device memory count.*/
    std::uint64_t tracked_bytes = 0;
};

/** @brief Implementation of device memory.*/
template <typename T>
using MemoryPtr = std::unique_ptr<T, DeviceMemoryDeleter<T>>;

/**
 * @brief Device memory.
 * @details RAII memory on the current GPU.
 */
template <typename T>
class DeviceMemory {
  public:
    /// @name Constructors
    /// @{
    /** @brief Default constructor.*/
    DeviceMemory(void) = default;
    /**
     * @brief Allocate memory for holding n elements.
     * @details The bytes count toward the process device total until freed or released.
     */
    DeviceMemory(std::size_t n) : DeviceMemory(allocate(n), n) { zero_fill(); }
    /**
     * @brief Owning a pre-allocated memory.
     * @details The memory counters do not count this memory. caribou did not allocate it, so it cannot tell if other
     * counters count it, or if @p n is the size of the allocation or of a part of it.
     */
    DeviceMemory(T * ptr, std::size_t n = 0) : memory_(ptr), size_(n) {}
    /// @}

    /// @name Copy and move
    /// @{
    /** @brief Copy constructor.*/
    DeviceMemory(const DeviceMemory & src) = delete;
    /** @brief Copy assignment.*/
    DeviceMemory & operator=(const DeviceMemory & src) = delete;
    /** @brief Move constructor.*/
    DeviceMemory(DeviceMemory && src) noexcept : memory_(std::move(src.memory_)), size_(std::exchange(src.size_, 0)) {}
    /** @brief Move assignment.*/
    DeviceMemory & operator=(DeviceMemory && src) noexcept {
        if (this != &src) {
            memory_ = std::move(src.memory_);
            size_ = std::exchange(src.size_, 0);
        }
        return *this;
    }
    /// @}

    /// @name Attributes
    /// @{
    /** @brief Borrow the device pointer.*/
    constexpr T * get() const noexcept { return memory_.get(); }
    constexpr explicit operator bool() const noexcept { return static_cast<bool>(memory_); }
    constexpr T & operator*() const noexcept { return *memory_; }
    constexpr T * operator->() const noexcept { return get(); }

    /** @brief Get number of elements.*/
    constexpr std::size_t size(void) const noexcept { return this->size_; }
    /// @}

    /// @name Action
    /// @{
    /** @brief Replace the managed memory.*/
    void reset(T * ptr = nullptr, std::size_t size = 0) noexcept {
        memory_.reset(ptr);
        memory_.get_deleter() = DeviceMemoryDeleter<T>();
        size_ = size;
    }
    /**
     * @brief Releases the ownership of the managed object.
     * @details The memory stays allocated, and the caller must free it. Release removes tracked bytes from the live
     * count. The reported peak bounds only tracked bytes.
     * @return Pointer to the memory, or a null pointer if the object has no memory.
     */
    T * release() noexcept {
        if (this->get()) {
            memory_.get_deleter().release_bytes();
        }
        memory_.get_deleter() = DeviceMemoryDeleter<T>();
        size_ = 0;
        return memory_.release();
    }
    /** @brief Transfer ownership and byte accounting to a shared owner.*/
    operator std::shared_ptr<T>() && {
        std::shared_ptr<T> shared(std::move(memory_));
        size_ = 0;
        return shared;
    }

    /** @brief Exchange allocations and their sizes.*/
    void swap(DeviceMemory & other) noexcept {
        memory_.swap(other.memory_);
        std::swap(size_, other.size_);
    }

    /** @brief Zero-fill a device range on the given stream.*/
    static void zero_fill(T * ptr, std::size_t count, Stream & stream) {
        if (count) {
            impl::memset_device(ptr, impl::checked_byte_count<T>(count), impl::get_handle(stream));
        }
    }

    /** @brief Zero-fill a device range and wait for completion.*/
    static void zero_fill(T * ptr, std::size_t count) {
        if (count) {
            impl::memset_device(ptr, count);
        }
    }

    /** @brief Zero-fill device memory with zeros.*/
    void zero_fill(void) { zero_fill(this->get(), size_); }
    /// @}

  private:
    using Allocation = std::pair<T *, DeviceMemoryDeleter<T>>;

    DeviceMemory(Allocation allocation, std::size_t n) : memory_(allocation.first, allocation.second), size_(n) {}

    static Allocation allocate(std::size_t n) {
        if (n == 0) {
            return {nullptr, DeviceMemoryDeleter<T>()};
        }
        impl::MemoryReservationGuard guard(impl::checked_byte_count<T>(n));
        T * ptr = impl::malloc_device<T>(n);
        if (!ptr) {
            throw std::bad_alloc();
        }
        return {ptr, DeviceMemoryDeleter<T>(guard.commit())};
    }

    MemoryPtr<T> memory_;
    std::size_t size_ = 0;
};

}  // namespace caribou
#endif
