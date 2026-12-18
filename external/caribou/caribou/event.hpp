/*
 * Created on Tue, December 15 2026
 *
 * Copyright (c) 2026 quocdang1998
 */
#pragma once

#include <utility>  // std::move

#include "caribou/backend.hpp"
#include BACKEND(event.hpp)  // caribou::impl::Event

namespace caribou {

/**
 * @brief Abstract CUDA/HIP or SYCL event.
 * @details RAII completion event without timing. Use Stream::record_event to record or replace
 * the event's current stream position after the previous recording completes. An event that has never
 * been recorded is complete. A moved-from event is also complete. On CUDA/HIP it has no handle, so do not record it.
 *
 * One thread at a time may record, query or synchronize an event. On CUDA/HIP, is_completed and synchronize can
 * throw CudaHipException. On SYCL, is_completed reads the event status and synchronize delivers asynchronous
 * errors through the queue handler. On SYCL, recording uses the oneAPI extension sycl_ext_oneapi_enqueue_barrier.
 */
class Event : public impl::Event {
  public:
    /** @brief Construct a completed event.*/
    inline Event() { impl::create_event(*this); }

    Event(const Event &) = delete;
    Event & operator=(const Event &) = delete;
    /** @brief Move an event. The moved-from event becomes a completed event without recorded work.*/
    inline Event(Event && other) : impl::Event(std::move(static_cast<impl::Event &>(other))) {
        static_cast<impl::Event &>(other) = impl::Event();
    }

    /** @brief Move-assign an event. The moved-from event becomes a completed event without recorded work.*/
    inline Event & operator=(Event && other) {
        if (this != &other) {
            static_cast<impl::Event &>(*this) = std::move(static_cast<impl::Event &>(other));
            static_cast<impl::Event &>(other) = impl::Event();
        }
        return *this;
    }

    /**
     * @brief Query event status.
     * @return True if all work recorded by the event is complete, false otherwise.
     */
    inline bool is_completed() const { return impl::query(*this); }

    /** @brief Block the calling thread until the work recorded by this event is complete.*/
    inline void synchronize() const { impl::synchronize(*this); }
};

}  // namespace caribou
