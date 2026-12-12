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
  OpenSnPETScCall(VecCreate(opensn::mpi_comm, &v));
  OpenSnPETScCall(VecSetSizes(v, local_size, global_size));
  OpenSnPETScCall(VecSetType(v, VECCUDA));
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
CopyVecToHost(Vec v, double* dst, std::size_t n)
{
  const PetscScalar* src = nullptr;
  PetscMemType mtype = PETSC_MEMTYPE_HOST;
  OpenSnPETScCall(VecGetArrayReadAndMemType(v, &src, &mtype));
  if (PetscMemTypeDevice(mtype))
    CopyDeviceToHostArray(dst, src, n);
  else
    std::copy_n(src, n, dst);
  OpenSnPETScCall(VecRestoreArrayReadAndMemType(v, &src));
}

void
CopyHostToVec(const double* src, Vec v, std::size_t n)
{
  PetscScalar* dst = nullptr;
  PetscMemType mtype = PETSC_MEMTYPE_HOST;
  OpenSnPETScCall(VecGetArrayWriteAndMemType(v, &dst, &mtype));
  if (PetscMemTypeDevice(mtype))
    CopyHostToDeviceArray(dst, src, n);
  else
    std::copy_n(src, n, dst);
  OpenSnPETScCall(VecRestoreArrayWriteAndMemType(v, &dst));
}

} // namespace opensn
