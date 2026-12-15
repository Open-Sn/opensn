/*
 * Created on Tue, December 15 2026
 *
 * Copyright (c) 2026 quocdang1998
 */
#pragma once

#include <optional>
#include "caribou/backend.hpp"

#include "caribou/sycl/stream.hpp"  // caribou::impl::Stream

#if defined(__linux__) && SYCL_EXT_ONEAPI_BACKEND_CUDA && __has_include(<cuda.h>)
    #include <cuda.h>
    #include <dlfcn.h>

    #include <memory>
    #include <string>
    #include <utility>
#endif

namespace caribou::impl {

// Event implementation
// --------------------

struct Event {
    std::optional<Stream> stream;
    ::sycl::event handle;
};

// Event creation
// --------------

inline void create_event(Event &) {}

// Event recording and waiting
// ---------------------------

inline void record_event(Stream & stream, Event & event) { event = {stream, stream.ext_oneapi_submit_barrier()}; }

inline void wait_event(Stream & stream, const Event & event) { stream.ext_oneapi_submit_barrier({event.handle}); }

// Event synchronization
// ---------------------

inline void synchronize(const Event & event) {
    if (event.stream) {
        auto handle = event.handle;
        handle.wait_and_throw();
        event.stream->rethrow_async_error();
    }
}

inline bool query(const Event & event) {
    if (event.handle.get_info<::sycl::info::event::command_execution_status>() ==
        ::sycl::info::event_command_status::complete) {
        return true;
    }

#if defined(__linux__) && SYCL_EXT_ONEAPI_BACKEND_CUDA && __has_include(<cuda.h>)
    if (event.handle.get_backend() == ::sycl::backend::ext_oneapi_cuda) {
        static const auto query_cuda_event = [] {
            std::unique_ptr<void, decltype(&::dlclose)> driver(
                ::dlopen("libcuda.so.1", RTLD_LAZY | RTLD_LOCAL | RTLD_NOLOAD), ::dlclose);
            const auto query = driver
                                 ? reinterpret_cast<decltype(&::cuEventQuery)>(::dlsym(driver.get(), "cuEventQuery"))
                                 : nullptr;
            if (!query) {
                throw ::sycl::exception(::sycl::make_error_code(::sycl::errc::runtime),
                                        "Could not load the CUDA driver function cuEventQuery");
            }
            return std::pair(std::move(driver), query);
        }();

        const auto native_event = ::sycl::get_native<::sycl::backend::ext_oneapi_cuda>(event.handle);
        const auto result = query_cuda_event.second(native_event);
        if (result != CUDA_SUCCESS && result != CUDA_ERROR_NOT_READY) {
            throw ::sycl::exception(::sycl::make_error_code(::sycl::errc::runtime),
                                    "cuEventQuery failed with CUDA error " + std::to_string(result));
        }
        return result == CUDA_SUCCESS;
    }
#endif

    return false;
}

}  // namespace caribou::impl
