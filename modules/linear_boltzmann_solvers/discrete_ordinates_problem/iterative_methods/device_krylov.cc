// SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/iterative_methods/device_krylov.h"
#include "framework/math/petsc_utils/petsc_utils.h"
#include "framework/utils/error.h"
#include "framework/runtime.h"
#include <algorithm>
#include <cstdlib>
#include <string_view>

namespace opensn
{

bool
UseDeviceKrylovVectors(bool use_gpus)
{
#if defined(__OPENSN_WITH_GPU__) && defined(PETSC_HAVE_CUDA)
  const char* value = std::getenv("OPENSN_DEVICE_KRYLOV");
  return use_gpus and value != nullptr and std::string_view(value) == "1";
#else
  static_cast<void>(use_gpus);
  return false;
#endif
}

bool
UseDeviceSourceMoments(bool use_gpus)
{
#if defined(__OPENSN_WITH_GPU__)
  const char* value = std::getenv("OPENSN_DEVICE_SOURCE");
  return use_gpus and value != nullptr and std::string_view(value) == "1";
#else
  static_cast<void>(use_gpus);
  return false;
#endif
}

Vec
CreateDeviceVector(PetscInt local_size, PetscInt global_size)
{
  Vec v = nullptr;
#if defined(PETSC_HAVE_CUDA)
  // Without arrays, PETSc allocates the device array on first device access and the host array
  // only if host access is requested. VecSetType(VECCUDA) would allocate and zero a pinned host
  // mirror of the whole vector, which the device solve never uses.
  OpenSnPETScCall(
    VecCreateMPICUDAWithArrays(opensn::mpi_comm, 1, local_size, global_size, nullptr, nullptr, &v));
  OpenSnPETScCall(VecSetOption(v, VEC_IGNORE_NEGATIVE_INDICES, PETSC_TRUE));
#else
  OpenSnLogicalError("CreateDeviceVector: PETSc was built without CUDA.");
#endif
  return v;
}

void
SetDeviceVectorType(Mat A)
{
#if defined(PETSC_HAVE_CUDA)
  OpenSnPETScCall(MatShellSetVecType(A, VECCUDA));
#else
  OpenSnLogicalError("SetDeviceVectorType: PETSc was built without CUDA.");
#endif
}

#ifndef __OPENSN_WITH_GPU__
void
CopyDeviceToHostArray(double* /*dst*/, const double* /*src*/, std::size_t /*n*/)
{
  OpenSnLogicalError("CopyDeviceToHostArray: OpenSn was built without GPU support.");
}

void
CopyHostToDeviceArray(double* /*dst*/, const double* /*src*/, std::size_t /*n*/)
{
  OpenSnLogicalError("CopyHostToDeviceArray: OpenSn was built without GPU support.");
}

void
CopyDeviceToDeviceArray(double* /*dst*/, const double* /*src*/, std::size_t /*n*/)
{
  OpenSnLogicalError("CopyDeviceToDeviceArray: OpenSn was built without GPU support.");
}
#endif

void
CopyVecToHost(Vec v, std::span<double> head, std::span<double> tail)
{
  const PetscScalar* src = nullptr;
  PetscMemType mtype = PETSC_MEMTYPE_HOST;
  OpenSnPETScCall(VecGetArrayReadAndMemType(v, &src, &mtype));
  const bool on_device = PetscMemTypeDevice(mtype);
  std::size_t offset = 0;
  for (const auto part : {head, tail})
  {
    if (part.empty())
      continue;
    if (on_device)
      CopyDeviceToHostArray(part.data(), src + offset, part.size());
    else
      std::copy_n(src + offset, part.size(), part.data());
    offset += part.size();
  }
  OpenSnPETScCall(VecRestoreArrayReadAndMemType(v, &src));
}

void
CopyHostToVec(std::span<const double> head, std::span<const double> tail, Vec v)
{
  PetscScalar* dst = nullptr;
  PetscMemType mtype = PETSC_MEMTYPE_HOST;
  OpenSnPETScCall(VecGetArrayWriteAndMemType(v, &dst, &mtype));
  const bool on_device = PetscMemTypeDevice(mtype);
  std::size_t offset = 0;
  for (const auto part : {head, tail})
  {
    if (part.empty())
      continue;
    if (on_device)
      CopyHostToDeviceArray(dst + offset, part.data(), part.size());
    else
      std::copy_n(part.data(), part.size(), dst + offset);
    offset += part.size();
  }
  OpenSnPETScCall(VecRestoreArrayWriteAndMemType(v, &dst));
}

} // namespace opensn
