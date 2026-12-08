// SPDX-FileCopyrightText: 2025 quocdang1998
// SPDX-License-Identifier: MIT

/*
 * Created on Thu, November 19 2026
 *
 * Copyright (c) 2025 quocdang1998
 */
#pragma once

#include "caribou/backend.hpp"
#include "caribou/sycl/stream.hpp"  // caribou::impl::Stream

namespace caribou::impl {

// Event implementation
// --------------------


using Event = ::sycl::event;

// Event creation
// --------------

inline void create_event(Event &) {}

// Event recording and waiting
// ---------------------------

inline void record_event(Stream & stream, Event & event) { event = stream.ext_oneapi_submit_barrier(); }

inline void wait_event(Stream & stream, const Event & event) { stream.ext_oneapi_submit_barrier({event}); }

// Event synchronization
// ---------------------

inline void synchronize(Event event) { event.wait_and_throw(); }

inline bool query(const Event & event) {
    return event.get_info<::sycl::info::event::command_execution_status>() ==
           ::sycl::info::event_command_status::complete;
}

}  // namespace caribou::impl
