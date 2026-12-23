/*
 * Created on Sun, April 26 2026
 *
 * Copyright (c) 2026 quocdang1998
 */
#pragma once

#include <atomic>   // std::atomic
#include <cstdint>  // std::uint64_t
#include <limits>   // std::numeric_limits
#include <new>      // std::bad_array_new_length
#include <utility>  // std::exchange

#include <cstddef>
#include <memory>

namespace caribou::impl {

/** @brief Requested device bytes of the live and in-flight allocations of this process.*/
inline constinit std::atomic<std::uint64_t> live_device_bytes{0};
/** @brief Largest live count that a successful allocation saw.*/
inline constinit std::atomic<std::uint64_t> peak_device_bytes{0};

}  // namespace caribou::impl

namespace caribou {

/** @brief Live and peak requested bytes.*/
struct MemoryUsage {
    /** @brief Tracked requested bytes, including allocations in progress.*/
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
inline MemoryUsage get_device_memory_usage(void) noexcept { return {impl::live_device_bytes, impl::peak_device_bytes}; }

}  // namespace caribou

#if defined(__NVCC__) || defined(__HIPCC__) || (defined(SYCL_LANGUAGE_VERSION) && defined(__INTEL_LLVM_COMPILER))
    #include "caribou/backend.hpp"
    #include "caribou/stream.hpp"
    #include BACKEND(device_memory.hpp)

namespace caribou::impl {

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
    void release_bytes() const noexcept { impl::live_device_bytes.fetch_sub(tracked_bytes, std::memory_order_relaxed); }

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
        const std::uint64_t bytes = impl::checked_byte_count<T>(n);
        // Count the bytes before the backend call. The peak is then an upper bound also when threads allocate at the
        // same time.
        const auto live = impl::live_device_bytes.fetch_add(bytes, std::memory_order_relaxed) + bytes;
        T * ptr = nullptr;
        try {
            ptr = impl::malloc_device<T>(n);
        } catch (...) {
            impl::live_device_bytes.fetch_sub(bytes, std::memory_order_relaxed);
            throw;
        }
        auto peak = impl::peak_device_bytes.load(std::memory_order_relaxed);
        while (live > peak && !impl::peak_device_bytes.compare_exchange_weak(peak, live, std::memory_order_relaxed)) {
        }
        return {ptr, DeviceMemoryDeleter<T>(bytes)};
    }

    MemoryPtr<T> memory_;
    std::size_t size_ = 0;
};

}  // namespace caribou
#endif
