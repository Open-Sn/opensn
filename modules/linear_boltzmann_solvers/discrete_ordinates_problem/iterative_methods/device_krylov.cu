// SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/iterative_methods/device_krylov.h"
#include "caribou/main.hpp"

namespace opensn
{

namespace
{

__CRB_GLOBAL_FUNC__ void
TransferMomentZero(caribou::Index index,
                   double* full,
                   double* compact,
                   std::size_t count,
                   std::size_t groups,
                   std::size_t stride,
                   bool gather)
{
  const std::size_t i = index.get_global_id<0>();
  if (i >= count)
    return;
  const auto pos = (i / groups) * stride + i % groups;
  if (gather)
    compact[i] = full[pos];
  else
    full[pos] = compact[i];
}

} // namespace

void
CopyDSAEntries(Vec v,
               std::span<double> packed,
               std::size_t nodes,
               std::size_t groups,
               std::size_t node_stride,
               bool to_host)
{
  const auto count = nodes * groups;
  const auto block = nodes * node_stride;
  PetscInt n = 0;
  OpenSnPETScCall(VecGetLocalSize(v, &n));
  OpenSnLogicalErrorIf(packed.size() < count or
                         static_cast<std::size_t>(n) != block + packed.size() - count or
                         node_stride < groups,
                       "Incorrect local vector size for packed DSA.");
  if (packed.empty())
    return;
  // The caller owns a writable copy of the input, even for the gather.
  ScopedDeviceVecArray<false> array(v);
  if (count > 0)
  {
    caribou::DeviceMemory<double> buf(count);
    if (not to_host)
      CopyHostToDeviceArray(buf.get(), packed.data(), count);
    auto stream = caribou::Stream::get_null_stream();
    constexpr unsigned int width = 128;
    caribou::KernelLauncher<TransferMomentZero>(
      caribou::Dim3(1 + (count - 1) / width), caribou::Dim3(width), 0, stream)(
      array.Get(), buf.get(), count, groups, node_stride, to_host);
    stream.synchronize();
    if (to_host)
      CopyDeviceToHostArray(packed.data(), buf.get(), count);
  }
  const auto tail = packed.subspan(count);
  if (not tail.empty())
  {
    if (to_host)
      CopyDeviceToHostArray(tail.data(), array.Get() + block, tail.size());
    else
      CopyHostToDeviceArray(array.Get() + block, tail.data(), tail.size());
  }
  array.Restore();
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
