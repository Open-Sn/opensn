/*
 * Created on Sun, April 26 2026
 *
 * Copyright (c) 2026 quocdang1998
 */
#pragma once

#include <cstddef>  // std::size_t
#include <cstdint>  // std::uint16_t, std::uint32_t
#include <limits>
#include <memory>   // std::unique_ptr
#include <utility>  // std::pair

#include <new>

#include "caribou/backend.hpp"
#include "caribou/device_memory_usage.hpp"
#include "caribou/stream.hpp"
#include BACKEND(device_memory.hpp)
#include BACKEND(memory_info.hpp)  // caribou::impl::get_allocation_device

namespace caribou {

/** @brief Asynchronously clear a contiguous range of device memory on the given stream. */
inline void zero_device_memory(void * ptr, std::size_t bytes, Stream & stream) {
    if (bytes != 0) {
        impl::zero_device_memory(ptr, bytes, impl::get_handle(stream));
    }
}

/**
 * @brief Clear a contiguous range of device memory and wait until the operation is complete.
 * @details Use it where no stream owns the memory, for example at setup. The operation runs on the default stream of
 * the current device (CUDA/HIP) or on the default queue of the current device (SYCL).
 */
inline void zero_device_memory(void * ptr, std::size_t bytes) {
    if (bytes != 0) {
        impl::memset_device(static_cast<unsigned char *>(ptr), bytes);
    }
}

/** @brief Deleter for ``cudaFree``, ``hipFree`` or ``sycl::free``.*/
template <typename T>
class DeviceMemoryDeleter {
  public:
    /** @brief Default constructor.*/
    constexpr DeviceMemoryDeleter(void) = default;

    /**
     * Deleter that removes the bytes of an allocation from the device memory counters when it frees memory.
     *
     * \param memory Bytes, device slot and category that the allocation added to the counters.
     */
    explicit constexpr DeviceMemoryDeleter(const impl::TrackedMemory & memory) :
    tracked_bytes(memory.bytes), tracked_device_slot(memory.device_slot), tracked_category(memory.category) {}

    /** @brief Copy constructor.*/
    template <class U>
    DeviceMemoryDeleter(const DeviceMemoryDeleter<U> & other) noexcept :
    tracked_bytes(other.tracked_bytes),
    tracked_device_slot(other.tracked_device_slot),
    tracked_category(other.tracked_category) {}

    /** @brief Call operator.*/
    inline void operator()(T * ptr) const {
        if (ptr) {
            impl::free_device<T>(ptr);
            impl::release_tracked_memory(get_tracked_memory());
        }
    }

    /// Record of the bytes that the call operator removes from the counters.
    constexpr impl::TrackedMemory get_tracked_memory(void) const noexcept {
        return {tracked_bytes, tracked_device_slot, tracked_category, MemoryKind::device};
    }

    /// Number of bytes that the call operator removes from the device memory counters.
    std::size_t tracked_bytes = 0;
    /// Device slot of the counters that the bytes go to.
    std::uint32_t tracked_device_slot = 0;
    /// Category of the counters that the bytes go to.
    std::uint16_t tracked_category = 0;
};

/** @brief Implementation of device memory.*/
template <typename T>
using MemoryPtr = std::unique_ptr<T, DeviceMemoryDeleter<T>>;

/**
 * @brief Device memory.
 * @details RAII memory on the current GPU.
 */
template <typename T>
class DeviceMemory : public MemoryPtr<T> {
  public:
    /// @name Constructors
    /// @{
    /** @brief Default constructor.*/
    DeviceMemory(void) = default;
    /**
     * @brief Allocate memory for holding n elements.
     * @details The bytes count in the current memory category of the calling thread (caribou::MemoryCategoryScope)
     * and on the current device, until the memory is freed.
     */
    DeviceMemory(std::size_t n) : DeviceMemory(allocate(n), n) { zero_fill(); }
    /**
     * @brief Owning a pre-allocated memory.
     * @details The memory counters do not count this memory. caribou did not allocate it, so it cannot tell if other
     * counters count it, or if @p n is the size of the allocation or of a part of it.
     */
    DeviceMemory(T * ptr, std::size_t n = 0) : MemoryPtr<T>(ptr), size_(n) {}
    /// @}

    /// @name Copy and move
    /// @{
    /** @brief Copy constructor.*/
    DeviceMemory(const DeviceMemory & src) = delete;
    /** @brief Copy assignment.*/
    DeviceMemory & operator=(const DeviceMemory & src) = delete;
    /** @brief Move constructor.*/
    DeviceMemory(DeviceMemory && src) = default;
    /** @brief Move assignment.*/
    DeviceMemory & operator=(DeviceMemory && src) = default;
    /// @}

    /// @name Attributes
    /// @{
    /** @brief Get number of elements.*/
    constexpr std::size_t size(void) const noexcept { return this->size_; }
    /// @}

    /// @name Action
    /// @{
    /** @brief Replace the managed memory.*/
    void reset(T * ptr = nullptr, std::size_t size = 0) noexcept {
        // The deleter frees the old memory with its own record. The new memory is not counted.
        MemoryPtr<T>::reset(ptr);
        this->get_deleter() = DeviceMemoryDeleter<T>();
        size_ = size;
    }
    /**
     * Release the ownership of the managed memory and remove its bytes from the device memory count.
     *
     * The memory stays allocated, and the caller must free it. Because the count no longer includes
     * these bytes, the reported peak is then not an upper bound on the live device bytes. To keep
     * memory in the count, keep it in a DeviceMemory object, for example through a
     * std::shared_ptr.
     *
     * \return Pointer to the memory, or a null pointer if the object has no memory.
     */
    T * release() noexcept {
        if (this->get()) {
            impl::release_tracked_memory(this->get_deleter().get_tracked_memory());
        }
        this->get_deleter() = DeviceMemoryDeleter<T>();
        size_ = 0;
        return MemoryPtr<T>::release();
    }
    /** @brief Zero-fill device memory with zeros.*/
    void zero_fill(void) {
        if (size_) {
            impl::memset_device<T>(this->get(), size_);
        }
    }
    /// @}

  protected:
    /** @brief Number of elements.*/
    std::size_t size_ = 0;

  private:
    using Allocation = std::pair<T *, DeviceMemoryDeleter<T>>;

    DeviceMemory(Allocation allocation, std::size_t n) : MemoryPtr<T>(allocation.first, allocation.second), size_(n) {}

    static Allocation allocate(std::size_t n) {
        if (n == 0) {
            return {nullptr, DeviceMemoryDeleter<T>()};
        }
        if (n > std::numeric_limits<std::size_t>::max() / sizeof(T)) {
            throw std::bad_array_new_length();
        }
        // The guard removes the reservation again if the allocation throws.
        impl::MemoryReservationGuard guard(MemoryKind::device, impl::get_allocation_device(), n * sizeof(T));
        T * ptr = impl::malloc_device<T>(n);
        if (!ptr) {
            throw std::bad_alloc();
        }
        return {ptr, DeviceMemoryDeleter<T>(guard.commit())};
    }
};

}  // namespace caribou
