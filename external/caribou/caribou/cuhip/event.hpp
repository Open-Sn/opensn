// SPDX-FileCopyrightText: 2025 quocdang1998
// SPDX-License-Identifier: MIT

/*
 * Created on Fri, April 11 2025
 *
 * Copyright (c) 2025 quocdang1998
 */
#pragma once

#include <memory>       // std::shared_ptr
#include <type_traits>  // std::remove_pointer_t

#include "caribou/backend.hpp"
#include "caribou/cuhip/api.hpp"        // GPU_API
#include "caribou/cuhip/exception.hpp"  // caribou::impl::check_error
#include "caribou/cuhip/stream.hpp"     // caribou::impl::Stream

namespace caribou::impl {

// Event implementation
// --------------------

using EventNativeHandle = ::GPU_API(Event_t);

using Event = std::shared_ptr<std::remove_pointer_t<EventNativeHandle>>;

// Event creation
// --------------

inline void create_event(Event & event) {
    EventNativeHandle result;
    unsigned int flags = GPU_API(EventDisableTiming);
#if defined(__HIP_PLATFORM_AMD__)
    // A system-scope release makes device writes before the event visible to the host and to other devices. GPU-aware
    // MPI and host code read sweep buffers after the event completes. See the HIP global defines,
    // hipEventReleaseToSystem:
    // https://rocm.docs.amd.com/projects/HIP/en/latest/doxygen/html/group___global_defs.html
    flags |= hipEventReleaseToSystem;
#endif
    check_error(::GPU_API(EventCreateWithFlags)(&result, flags));
    event = Event(result, ::GPU_API(EventDestroy));
}

// Event recording and waiting
// ---------------------------

inline void record_event(Stream & stream, Event & event) {
    check_error(::GPU_API(EventRecord)(event.get(), stream.get()));
}

inline void wait_event(Stream & stream, const Event & event) {
    check_error(::GPU_API(StreamWaitEvent)(stream.get(), event.get(), 0));
}

// Event synchronization
// ---------------------

// A moved-from event has no handle. It is complete, like an event that has never been recorded.
inline void synchronize(const Event & event) {
    if (event) {
        check_error(::GPU_API(EventSynchronize)(event.get()));
    }
}

inline bool query(const Event & event) {
    if (!event) {
        return true;
    }
    ::GPU_API(Error_t) status = ::GPU_API(EventQuery)(event.get());
    if (status == ::GPU_API(Success)) {
        return true;
    } else if (status == ::GPU_API(ErrorNotReady)) {
        return false;
    } else {
        check_error(status);
        return false;
    }
}

}  // namespace caribou::impl
