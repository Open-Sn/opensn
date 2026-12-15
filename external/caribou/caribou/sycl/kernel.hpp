/*
 * Created on Mon, November 16 2026
 *
 * Copyright (c) 2026 quocdang1998
 */
#pragma once

#include <cstddef>  // std::size_t
#include <cstdint>  // std::uint32_t
#include <limits>   // std::numeric_limits
#include <new>      // std::bad_array_new_length
#include <utility>  // std::move

#include "caribou/backend.hpp"
#include "caribou/dim3.hpp"    // caribou::Dim3
#include "caribou/index.hpp"   // caribou::Index, caribou::impl::Index
#include "caribou/stream.hpp"  // caribou::Stream

namespace caribou::impl {

inline void check_last_launch() {}

// Kernel launcher implementation
// ------------------------------

template <auto Kernel, std::uint32_t SubGroupSize>
class KernelLauncher {
  public:
    KernelLauncher(std::size_t dynamic_shared_mem, caribou::Stream stream) :
    dynamic_shared_mem_(dynamic_shared_mem), stream_(std::move(stream)) {}

    template <typename... Args>
    void launch(const Args &... args) const {
        if (this->dynamic_shared_mem_ == 0) {
            submit_kernel(this->stream_, []() -> char * { return nullptr; }, args...);
            return;
        }

        constexpr std::size_t padding = sizeof(SharedMemUnit) - 1;
        if (this->dynamic_shared_mem_ > std::numeric_limits<std::size_t>::max() - padding) {
            throw std::bad_array_new_length();
        }
        const std::size_t units = (this->dynamic_shared_mem_ + padding) / sizeof(SharedMemUnit);
        this->stream_.submit([&](::sycl::handler & handler) {
            ::sycl::local_accessor<SharedMemUnit, 1> storage(::sycl::range<1>(units), handler);
            submit_kernel(handler, [=] { return reinterpret_cast<char *>(&storage[0]); }, args...);
        });
    }

    void set_launch_range(const Dim3 & grid, const Dim3 & block) {
        this->local_ = static_cast<::sycl::range<3>>(block);
        this->global_ = static_cast<::sycl::range<3>>(grid) * this->local_;
    }

  private:
    template <class Submitter, class SharedMemory, class... Args>
    void submit_kernel(Submitter & submitter, SharedMemory shared_memory, const Args &... args) const {
        const ::sycl::nd_range<3> range(this->global_, this->local_);
        const auto invoke = [=](::sycl::nd_item<3> work_index) {
            Kernel(
                caribou::Index{
                    impl::Index{work_index, shared_memory()}
            },
                args...);
        };
        if constexpr (SubGroupSize == 0) {
            submitter.parallel_for(range, invoke);
        } else {
            submitter.parallel_for(range, [=](::sycl::nd_item<3> work_index) [[sycl::reqd_sub_group_size(SubGroupSize)]]
                                   { invoke(work_index); });
        }
    }

  protected:
    ::sycl::range<3> global_{0, 0, 0};
    ::sycl::range<3> local_{0, 0, 0};
    std::size_t dynamic_shared_mem_;
    mutable caribou::Stream stream_;
};

}  // namespace caribou::impl
