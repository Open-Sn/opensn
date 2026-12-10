/*
 * Created on Sat, April 25 2026
 *
 * Copyright (c) 2026 quocdang1998
 */
#pragma once

#include "caribou/backend.hpp"

namespace caribou::impl {

// Atomic addition for double precision
// ------------------------------------

// The sweep kernels need only atomicity: the results are read after the kernel completes. A relaxed order is what
// CUDA and HIP atomicAdd give, and every SYCL device supports it.
inline double atomic_add(double * address, double val) {
    ::sycl::atomic_ref<double, ::sycl::memory_order::relaxed, ::sycl::memory_scope::device,
                       ::sycl::access::address_space::generic_space>
        atomic_value(*address);
    return atomic_value.fetch_add(val);
}

}  // namespace caribou::impl
