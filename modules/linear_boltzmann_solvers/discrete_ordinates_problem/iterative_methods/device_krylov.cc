// SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/iterative_methods/device_krylov.h"
#include "framework/math/petsc_utils/petsc_utils.h"
#include "framework/utils/error.h"
#include "framework/runtime.h"
#include <algorithm>
#include <string>
#include <type_traits>

namespace opensn
{

namespace
{

/**
 * Checks out the local array of a vector wherever it is (VecGetArrayReadAndMemType for reading,
 * VecGetArrayWriteAndMemType for writing) and restores it on destruction, including during stack
 * unwinding.
 */
template <bool read_only>
class ScopedVecArrayAndMemType
{
public:
  using Pointer = std::conditional_t<read_only, const PetscScalar*, PetscScalar*>;

  explicit ScopedVecArrayAndMemType(Vec vec) : vec_(vec)
  {
    if constexpr (read_only)
      OpenSnPETScCall(VecGetArrayReadAndMemType(vec_, &array_, &mtype_));
    else
      OpenSnPETScCall(VecGetArrayWriteAndMemType(vec_, &array_, &mtype_));
    checked_out_ = true;
  }

  ScopedVecArrayAndMemType(const ScopedVecArrayAndMemType&) = delete;
  ScopedVecArrayAndMemType& operator=(const ScopedVecArrayAndMemType&) = delete;
  ScopedVecArrayAndMemType(ScopedVecArrayAndMemType&&) = delete;
  ScopedVecArrayAndMemType& operator=(ScopedVecArrayAndMemType&&) = delete;

  ~ScopedVecArrayAndMemType()
  {
    // Unwinding path: an error here cannot be reported, so it is ignored.
    if (checked_out_)
      static_cast<void>(RestoreImpl());
  }

  Pointer Get() const { return array_; }

  bool OnDevice() const { return PetscMemTypeDevice(mtype_); }

  /// Restores the array, reporting a PETSc error by throwing.
  void Restore()
  {
    if (checked_out_)
      OpenSnPETScCall(RestoreImpl());
  }

private:
  PetscErrorCode RestoreImpl()
  {
    // Cleared first, so that the destructor does not restore again after a failed restore.
    checked_out_ = false;
    if constexpr (read_only)
      return VecRestoreArrayReadAndMemType(vec_, &array_);
    else
      return VecRestoreArrayWriteAndMemType(vec_, &array_);
  }

  Vec vec_;
  Pointer array_ = nullptr;
  PetscMemType mtype_ = PETSC_MEMTYPE_HOST;
  bool checked_out_ = false;
};

/// Throws if the local size of `v` is not `size`.
void
CheckLocalSize(Vec v, std::size_t size, const char* caller)
{
  PetscInt petsc_local_size = 0;
  OpenSnPETScCall(VecGetLocalSize(v, &petsc_local_size));
  const auto local_size = static_cast<std::size_t>(petsc_local_size);
  OpenSnLogicalErrorIf(local_size != size,
                       std::string(caller) + ": the host arrays have " + std::to_string(size) +
                         " entries on rank " + std::to_string(opensn::mpi_comm.rank()) +
                         ", but the vector has " + std::to_string(local_size) + ".");
}

} // namespace

bool
UseDeviceKrylovVectors(bool use_gpus)
{
  // Before PETSc 3.19, VecDuplicate of a CUDA vector also allocates a host array, so every Krylov
  // work vector would keep a host copy.
#if defined(__OPENSN_WITH_GPU__) && defined(PETSC_HAVE_CUDA) && PETSC_VERSION_GE(3, 19, 0)
  return use_gpus;
#else
  static_cast<void>(use_gpus);
  return false;
#endif
}

bool
UseDeviceSourceMoments(bool use_gpus)
{
#ifdef __OPENSN_WITH_GPU__
  return use_gpus;
#else
  static_cast<void>(use_gpus);
  return false;
#endif
}

Vec
CreateDeviceVector(PetscInt local_size, PetscInt global_size)
{
  Vec v = nullptr;
#ifdef PETSC_HAVE_CUDA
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
#ifdef PETSC_HAVE_CUDA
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
  CheckLocalSize(v, head.size() + tail.size(), "CopyVecToHost");
  ScopedVecArrayAndMemType<true> array(v);
  const PetscScalar* src = array.Get();
  const bool on_device = array.OnDevice();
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
  array.Restore();
}

void
CopyHostToVec(std::span<const double> head, std::span<const double> tail, Vec v)
{
  CheckLocalSize(v, head.size() + tail.size(), "CopyHostToVec");
  ScopedVecArrayAndMemType<false> array(v);
  PetscScalar* dst = array.Get();
  const bool on_device = array.OnDevice();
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
  array.Restore();
}

} // namespace opensn
