// SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#pragma once

#include <array>
#include <atomic>
#include <cassert>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <mutex>
#include <optional>
#include <string>
#include <string_view>
#include <unordered_map>

namespace caribou::impl {

/**
 * Counter of requested live device bytes and their high-water mark across host threads.
 *
 * Reserve the bytes before the backend call. Release them after the free or after a failed
 * allocation. A successful allocation commits the reserved total that its reservation saw. The
 * peak is then an upper bound on the live requested bytes, also when backend calls on different
 * threads overlap.
 *
 * All members are thread safe. The operations use relaxed atomics. Thus peak_bytes() and
 * live_bytes() are exact only after every allocating thread has a happens-before link to the
 * reader. A thread join or a stream synchronization makes such a link.
 *
 * The counter is a statistic and never stops a run. reserve() saturates at the maximum value
 * instead of throwing. release() clamps the count at 0 if it gets more bytes than are live. Debug
 * builds assert on this underflow.
 */
class DeviceMemoryUsage {
  public:
    /**
     * Add bytes to the live count before a backend allocation.
     *
     * If the sum is larger than the maximum value of std::uint64_t, the live count saturates at
     * that value.
     *
     * \param bytes Number of bytes that the allocation requests.
     * \return Live count after this reservation. Give it to commit() if the allocation succeeds.
     */
    [[nodiscard]]
    std::uint64_t reserve(std::uint64_t bytes) noexcept {
        constexpr auto max_bytes = std::numeric_limits<std::uint64_t>::max();
        auto live = live_.load(std::memory_order_relaxed);
        std::uint64_t total = 0;
        do {
            total = bytes > max_bytes - live ? max_bytes : live + bytes;
        } while (!live_.compare_exchange_weak(live, total, std::memory_order_relaxed));
        return total;
    }

    /**
     * Record the live count of a successful allocation in the peak.
     *
     * \param reserved_total Value that reserve() returned for this allocation.
     */
    void commit(std::uint64_t reserved_total) noexcept {
        auto peak = peak_.load(std::memory_order_relaxed);
        while (reserved_total > peak && !peak_.compare_exchange_weak(peak, reserved_total, std::memory_order_relaxed)) {
        }
    }

    /**
     * Remove bytes from the live count after a free or a failed allocation.
     *
     * The live count does not go below 0. Debug builds assert when \p bytes is larger than the
     * live count.
     *
     * \param bytes Number of bytes that a matching reserve() added.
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
     * Get the high-water mark of the committed live counts, in bytes.
     *
     * The value is an upper bound on the peak live requested bytes only after every allocating
     * thread has a happens-before link to the calling thread.
     */
    std::uint64_t peak_bytes() const noexcept { return peak_.load(std::memory_order_relaxed); }

    /**
     * Get the live count, in bytes.
     *
     * The value is exact only after every thread that reserves or releases bytes has a
     * happens-before link to the calling thread.
     */
    std::uint64_t live_bytes() const noexcept { return live_.load(std::memory_order_relaxed); }

  private:
    /// Requested bytes that reservations or allocations hold now.
    std::atomic<std::uint64_t> live_{0};
    /// Largest live count that a successful allocation committed.
    std::atomic<std::uint64_t> peak_{0};
};

/// Device memory counter of this process, which caribou::DeviceMemory updates.
inline constinit DeviceMemoryUsage device_memory_usage;

}  // namespace caribou::impl

// Memory accounting by device, category and kind
// ----------------------------------------------

namespace caribou {

/** @brief Kind of memory that caribou allocates and counts.*/
enum class MemoryKind : std::uint8_t {
    /// Device memory of caribou::DeviceMemory.
    device = 0,
    /// Page-locked host memory of caribou::HostVector and caribou::MappedHostVector.
    pinned_host = 1,
    /// Host memory that caribou::MemoryPinningManager registers with the CUDA or HIP runtime.
    registered_host = 2,
};

/// Number of values of caribou::MemoryKind.
inline constexpr std::size_t num_memory_kinds = 3;

/// Maximum number of memory categories, with the category "other" (identifier 0).
inline constexpr std::size_t max_memory_categories = 16;

/**
 * Number of device indices with their own counters.
 *
 * The counters of a device index equal to or larger than this value go to one shared "other device" slot.
 */
inline constexpr std::uint32_t max_memory_devices = 8;

/// Device index that tells that caribou could not get the current device.
inline constexpr std::uint32_t unknown_memory_device = std::numeric_limits<std::uint32_t>::max();

/**
 * @brief Identifier of a memory category.
 * @details Get an identifier from caribou::register_memory_category. An identifier that is not registered counts as
 * the category "other".
 */
struct MemoryCategory {
    /// Index of the category in the registry. The index 0 is the category "other".
    std::uint16_t id = 0;

    constexpr bool operator==(const MemoryCategory & other) const noexcept = default;
};

/// Category of the allocations that are made outside a caribou::MemoryCategoryScope.
inline constexpr MemoryCategory other_memory_category{0};

/** @brief Live and peak requested bytes of one counter.*/
struct MemoryUsage {
    /// Requested bytes that are allocated now.
    std::uint64_t live_bytes = 0;
    /// High-water mark of the live bytes.
    std::uint64_t peak_bytes = 0;
};

/** @brief Memory of a GPU that the runtime reports.*/
struct MemoryInfo {
    /// Free bytes, or no value when the backend cannot tell.
    std::optional<std::uint64_t> free_bytes;
    /// Total bytes.
    std::uint64_t total_bytes = 0;
};

namespace impl {

/// Slot of the counters of a device index. All indices from max_memory_devices up share the last slot.
constexpr std::uint32_t memory_device_slot(std::uint32_t device) noexcept {
    return device < max_memory_devices ? device : max_memory_devices;
}

/// Number of device slots, with the shared "other device" slot.
inline constexpr std::size_t num_memory_device_slots = max_memory_devices + 1;

/// Number of registered categories, with the category "other".
inline constinit std::atomic<std::uint16_t> num_registered_memory_categories{1};

/// Category of an identifier: an identifier that is not registered goes to "other".
inline std::uint16_t accounted_memory_category(std::uint16_t id) noexcept {
    return id < num_registered_memory_categories.load(std::memory_order_acquire) ? id : 0;
}

/**
 * Current category of the calling thread.
 *
 * Each thread has its own value. A new thread starts with the category "other".
 */
inline std::uint16_t & current_memory_category_id() noexcept {
    thread_local std::uint16_t id = 0;
    return id;
}

/** @brief Names of the registered categories.*/
class MemoryCategoryRegistry {
  public:
    MemoryCategory add(std::string_view name) {
        std::lock_guard lock(mutex_);
        const auto count = num_registered_memory_categories.load(std::memory_order_relaxed);
        for (std::uint16_t id = 0; id < count; ++id) {
            if (names_[id] == name) {
                return {id};
            }
        }
        if (count == max_memory_categories) {
            return other_memory_category;
        }
        names_[count] = std::string(name);
        num_registered_memory_categories.store(static_cast<std::uint16_t>(count + 1), std::memory_order_release);
        return {count};
    }

    std::string name(MemoryCategory category) const {
        std::lock_guard lock(mutex_);
        return names_[accounted_memory_category(category.id)];
    }

  private:
    mutable std::mutex mutex_;
    std::array<std::string, max_memory_categories> names_{"other"};
};

/// Registry of this process. It is never destroyed, so it stays valid during the destruction of static objects.
inline MemoryCategoryRegistry & memory_category_registry() {
    static auto * registry = new MemoryCategoryRegistry;
    return *registry;
}

/** @brief Bytes of one allocation and the counters that they go to.*/
struct TrackedMemory {
    /// Requested bytes.
    std::uint64_t bytes = 0;
    /// Device slot of the counters.
    std::uint32_t device_slot = 0;
    /// Category of the counters.
    std::uint16_t category = 0;
    /// Kind of memory.
    MemoryKind kind = MemoryKind::device;
};

/** @brief Totals that a reservation saw. Give them to MemoryAccounting::commit.*/
struct MemoryReservation {
    std::uint64_t total = 0;
    std::uint64_t category_total = 0;
};

/**
 * Live and peak counters per (kind, device slot, category), and the totals per (kind, device slot).
 *
 * Each counter is a DeviceMemoryUsage, with its reserve/commit/release semantics. When a commit raises the peak of a
 * total, the object records the live values of all categories of that (kind, device slot) under a mutex. Allocation
 * is setup work, so the mutex is not on a hot path. When threads allocate at the same time, the snapshot shows the
 * category values at a time near the peak, and its sum can differ from the peak by the bytes of the concurrent
 * allocations.
 */
class MemoryAccounting {
  public:
    [[nodiscard]]
    MemoryReservation reserve(const TrackedMemory & memory) noexcept {
        auto & slot = get_slot(memory);
        // The category goes first: when a total reaches a peak, the categories of the threads that
        // reserved before it then normally hold their bytes.
        const auto category_total = slot.categories[memory.category].reserve(memory.bytes);
        return {slot.total.reserve(memory.bytes), category_total};
    }

    void commit(const TrackedMemory & memory, const MemoryReservation & reservation) noexcept {
        auto & slot = get_slot(memory);
        slot.categories[memory.category].commit(reservation.category_total);
        const auto previous_peak = slot.total.peak_bytes();
        slot.total.commit(reservation.total);
        if (reservation.total > previous_peak) {
            record_peak(slot, reservation.total);
        }
    }

    void release(const TrackedMemory & memory) noexcept {
        auto & slot = get_slot(memory);
        slot.total.release(memory.bytes);
        slot.categories[memory.category].release(memory.bytes);
    }

    MemoryUsage usage(MemoryKind kind, std::uint32_t device_slot) const noexcept {
        const auto & total = slots_[static_cast<std::size_t>(kind)][device_slot].total;
        return {total.live_bytes(), total.peak_bytes()};
    }

    MemoryUsage usage(MemoryKind kind, std::uint32_t device_slot, std::uint16_t category) const noexcept {
        const auto & counter = slots_[static_cast<std::size_t>(kind)][device_slot].categories[category];
        return {counter.live_bytes(), counter.peak_bytes()};
    }

    std::uint64_t live_bytes_at_peak(MemoryKind kind, std::uint32_t device_slot,
                                     std::uint16_t category) const noexcept {
        return slots_[static_cast<std::size_t>(kind)][device_slot].live_at_peak[category].load(
            std::memory_order_relaxed);
    }

  private:
    struct Slot {
        DeviceMemoryUsage total;
        std::array<DeviceMemoryUsage, max_memory_categories> categories;
        std::array<std::atomic<std::uint64_t>, max_memory_categories> live_at_peak{};
        std::uint64_t snapshot_total = 0;
    };

    Slot & get_slot(const TrackedMemory & memory) noexcept {
        return slots_[static_cast<std::size_t>(memory.kind)][memory.device_slot];
    }

    void record_peak(Slot & slot, std::uint64_t total) noexcept {
        std::lock_guard lock(snapshot_mutex_);
        // A later and larger peak may have taken its snapshot first.
        if (total <= slot.snapshot_total) {
            return;
        }
        slot.snapshot_total = total;
        for (std::size_t category = 0; category < max_memory_categories; ++category) {
            slot.live_at_peak[category].store(slot.categories[category].live_bytes(), std::memory_order_relaxed);
        }
    }

    std::array<std::array<Slot, num_memory_device_slots>, num_memory_kinds> slots_{};
    std::mutex snapshot_mutex_;
};

/// Counters of this process.
inline constinit MemoryAccounting memory_accounting;

/// Make the record of an allocation of the calling thread's current category.
inline TrackedMemory make_tracked_memory(MemoryKind kind, std::uint32_t device, std::uint64_t bytes) noexcept {
    return {bytes, memory_device_slot(device), accounted_memory_category(current_memory_category_id()), kind};
}

/**
 * Reservation of the bytes of one allocation, made before the backend call.
 *
 * Call commit() after the backend call succeeds. If the object is destroyed without commit(), for example because
 * the backend call throws, it removes the bytes from the counters again. Device memory also goes to the process
 * counter caribou::impl::device_memory_usage.
 */
class MemoryReservationGuard {
  public:
    MemoryReservationGuard(MemoryKind kind, std::uint32_t device, std::uint64_t bytes) noexcept :
    memory_(make_tracked_memory(kind, device, bytes)), reservation_(memory_accounting.reserve(memory_)) {
        if (kind == MemoryKind::device) {
            process_total_ = device_memory_usage.reserve(bytes);
        }
    }
    MemoryReservationGuard(const MemoryReservationGuard &) = delete;
    MemoryReservationGuard & operator=(const MemoryReservationGuard &) = delete;
    ~MemoryReservationGuard() {
        if (!committed_) {
            memory_accounting.release(memory_);
            if (memory_.kind == MemoryKind::device) {
                device_memory_usage.release(memory_.bytes);
            }
        }
    }

    /// Record the allocation in the peaks and return the record that its release needs.
    TrackedMemory commit() noexcept {
        committed_ = true;
        memory_accounting.commit(memory_, reservation_);
        if (memory_.kind == MemoryKind::device) {
            device_memory_usage.commit(process_total_);
        }
        return memory_;
    }

  private:
    TrackedMemory memory_;
    MemoryReservation reservation_;
    std::uint64_t process_total_ = 0;
    bool committed_ = false;
};

/// Remove the bytes of a committed allocation from the counters.
inline void release_tracked_memory(const TrackedMemory & memory) noexcept {
    if (memory.bytes == 0) {
        return;
    }
    memory_accounting.release(memory);
    if (memory.kind == MemoryKind::device) {
        device_memory_usage.release(memory.bytes);
    }
}

/**
 * Records of the host blocks that caribou allocated or registered, by address.
 *
 * The standard allocator interface gives no place to keep the category with a block, so this table keeps it. The
 * table is used only when a host block is allocated, registered, freed or unregistered.
 */
class HostMemoryTable {
  public:
    void insert(const void * ptr, const TrackedMemory & memory) {
        std::lock_guard lock(mutex_);
        blocks_.insert_or_assign(ptr, memory);
    }

    std::optional<TrackedMemory> erase(const void * ptr) noexcept {
        std::lock_guard lock(mutex_);
        const auto it = blocks_.find(ptr);
        if (it == blocks_.end()) {
            return std::nullopt;
        }
        const auto memory = it->second;
        blocks_.erase(it);
        return memory;
    }

  private:
    std::mutex mutex_;
    std::unordered_map<const void *, TrackedMemory> blocks_;
};

inline constinit std::atomic<HostMemoryTable *> active_host_memory_table{nullptr};

/// Table of this process. It is never destroyed, so a static host vector can free its block at exit.
inline HostMemoryTable & host_memory_table() {
    static auto * table = [] {
        auto * result = new HostMemoryTable;
        active_host_memory_table.store(result, std::memory_order_release);
        return result;
    }();
    return *table;
}

/**
 * Commit the reservation of a host block and record the block.
 *
 * If the record cannot be added, the function does not throw. The block then stays outside the counters.
 */
inline void track_host_memory(const void * ptr, MemoryReservationGuard & guard) noexcept {
    const auto memory = guard.commit();
    try {
        host_memory_table().insert(ptr, memory);
    } catch (...) {
        release_tracked_memory(memory);
    }
}

/// Remove a host block from the counters. Call this before the backend frees the block.
inline void untrack_host_memory(const void * ptr) noexcept {
    auto * table = active_host_memory_table.load(std::memory_order_acquire);
    if (table == nullptr) {
        return;
    }
    if (const auto memory = table->erase(ptr)) {
        release_tracked_memory(*memory);
    }
}

}  // namespace impl

/**
 * @brief Register a memory category, or get the identifier of a registered one.
 * @details Thread safe. The identifiers go up from 1 in the order of the first registration of each name. Processes
 * that register the same names in the same order get the same identifiers. When max_memory_categories categories
 * exist, a new name gets the category "other".
 * @param name Name of the category, as the memory report shows it.
 */
inline MemoryCategory register_memory_category(std::string_view name) {
    return impl::memory_category_registry().add(name);
}

/** @brief Get the name of a category. An identifier that is not registered gives "other".*/
inline std::string get_memory_category_name(MemoryCategory category) {
    return impl::memory_category_registry().name(category);
}

/** @brief Get the number of registered categories, with the category "other".*/
inline std::size_t get_num_memory_categories(void) noexcept {
    return impl::num_registered_memory_categories.load(std::memory_order_acquire);
}

/** @brief Get the current category of the calling thread.*/
inline MemoryCategory get_current_memory_category(void) noexcept { return {impl::current_memory_category_id()}; }

/**
 * @brief Set the current category of the calling thread.
 * @return The category that was current before the call.
 */
inline MemoryCategory exchange_current_memory_category(MemoryCategory category) noexcept {
    auto & current = impl::current_memory_category_id();
    const MemoryCategory previous{current};
    current = category.id;
    return previous;
}

/**
 * @brief Scope in which the allocations of the calling thread count under a category.
 * @details The constructor makes the category current for the calling thread. The destructor sets the category that
 * was current before. Scopes can nest. A scope has no effect on other threads: an allocation on a thread without a
 * scope counts as "other". Each allocation reads the current category once and keeps it until it is freed, also when
 * the memory moves to another owner. The allocations that count are those of caribou::DeviceMemory,
 * caribou::HostVector, caribou::MappedHostVector and caribou::MemoryPinningManager.
 */
class MemoryCategoryScope {
  public:
    explicit MemoryCategoryScope(MemoryCategory category) noexcept :
    previous_(exchange_current_memory_category(category)) {}
    MemoryCategoryScope(const MemoryCategoryScope &) = delete;
    MemoryCategoryScope & operator=(const MemoryCategoryScope &) = delete;
    ~MemoryCategoryScope() { exchange_current_memory_category(previous_); }

  private:
    MemoryCategory previous_;
};

/**
 * @brief Get the live and peak requested device bytes of this process, over all devices and categories.
 * @details Quiesce all allocating and freeing host threads, for example by joining them, before reading these
 * counters for a consistent result. Synchronizing a GPU stream does not synchronize host allocation threads.
 */
inline MemoryUsage get_device_memory_usage(void) noexcept {
    return {impl::device_memory_usage.live_bytes(), impl::device_memory_usage.peak_bytes()};
}

/**
 * @brief Get the live and peak requested bytes of one kind of memory on one device, over all categories.
 * @param device Device index. All indices from max_memory_devices up share one counter.
 */
inline MemoryUsage get_memory_usage(MemoryKind kind, std::uint32_t device) noexcept {
    return impl::memory_accounting.usage(kind, impl::memory_device_slot(device));
}

/**
 * @brief Get the live and peak requested bytes of one kind of memory on one device in one category.
 * @param device Device index. All indices from max_memory_devices up share one counter.
 * @param category Category. An identifier that is not registered gives the category "other".
 */
inline MemoryUsage get_memory_usage(MemoryKind kind, std::uint32_t device, MemoryCategory category) noexcept {
    return impl::memory_accounting.usage(kind, impl::memory_device_slot(device),
                                         impl::accounted_memory_category(category.id));
}

/**
 * @brief Get the live bytes of a category at the time of the peak of the total of a kind and device.
 * @details The sum over the categories equals the peak of the total when no other thread allocates or frees at the
 * time of the peak.
 */
inline std::uint64_t get_live_bytes_at_peak(MemoryKind kind, std::uint32_t device, MemoryCategory category) noexcept {
    return impl::memory_accounting.live_bytes_at_peak(kind, impl::memory_device_slot(device),
                                                      impl::accounted_memory_category(category.id));
}

}  // namespace caribou
