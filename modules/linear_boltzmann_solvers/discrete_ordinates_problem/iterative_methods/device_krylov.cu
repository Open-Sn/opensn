// SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/iterative_methods/device_krylov.h"
#include "caribou/main.hpp"

namespace opensn
{

void
CopyDeviceToHostArray(double* dst, const double* src, std::size_t n)
{
  caribou::impl::copy_d2h(dst, src, n);
}

void
CopyHostToDeviceArray(double* dst, const double* src, std::size_t n)
{
  caribou::impl::copy_h2d(dst, src, n);
}

void
CopyDeviceToDeviceArray(double* dst, const double* src, std::size_t n)
{
  caribou::impl::sync_copy<double, ::GPU_API(MemcpyDeviceToDevice)>(dst, src, n);
}

} // namespace opensn
