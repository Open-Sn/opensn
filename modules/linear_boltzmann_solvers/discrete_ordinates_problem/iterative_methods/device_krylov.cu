// SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/iterative_methods/device_krylov.h"
#include "caribou/main.hpp"

namespace opensn
{

void
DrainDeviceSource() noexcept
{
  auto stream = caribou::Stream::get_null_stream();
  static_cast<void>(stream.try_synchronize());
}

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
  // caribou copies within device memory only on a stream, so the copy runs on the null stream and
  // the host waits for it.
  auto stream = caribou::Stream::get_null_stream();
  caribou::impl::copy_d2d(dst, src, n, stream);
  stream.synchronize();
}

} // namespace opensn
