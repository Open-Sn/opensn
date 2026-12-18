// SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#pragma once

#include "framework/utils/error.h"
#include <petscmat.h>
#include <petscvec.h>
#include <cstddef>
#include <span>
#include <type_traits>

namespace opensn
{

/**
 * Whether the within-group Krylov vectors of a problem live in device memory. They do in every GPU
 * problem when OpenSn is built with GPU support and PETSc 3.19 or later with CUDA. Otherwise they
 * live in host memory.
 */
bool UseDeviceKrylovVectors(bool use_gpus);

/**
 * Whether the within-group operator builds its scattering and fission sources on the GPU. It does
 * in every GPU problem.
 */
bool UseDeviceSourceMoments(bool use_gpus);

/// Creates a vector of the given sizes whose storage is in device memory.
Vec CreateDeviceVector(PetscInt local_size, PetscInt global_size);

/// Makes the vectors that `A` creates, and so the Krylov vectors of a solver using it, device
/// vectors.
void SetDeviceVectorType(Mat A);

/**
 * Copies the local entries of `v` to the host: the first head.size() to `head`, and the rest to
 * `tail`. The local array is restored even if a copy throws.
 *
 * \throw std::logic_error If head.size() + tail.size() is not the local size of `v`.
 */
void CopyVecToHost(Vec v, std::span<double> head, std::span<double> tail = {});

/**
 * Copies host arrays into the local entries of `v`: `head` first, then `tail`. The local array is
 * restored even if a copy throws.
 *
 * \throw std::logic_error If head.size() + tail.size() is not the local size of `v`.
 */
void CopyHostToVec(std::span<const double> head, std::span<const double> tail, Vec v);

// GPU builds implement these in device_krylov.cu; CPU builds throw std::logic_error.
/// Copies `n` doubles from device memory to host memory.
void CopyDeviceToHostArray(double* dst, const double* src, std::size_t n);

/// Copies `n` doubles from host memory to device memory.
void CopyHostToDeviceArray(double* dst, const double* src, std::size_t n);

#ifdef __OPENSN_WITH_GPU__
/// Copy moment zero and delayed entries to or from a packed DSA vector. Higher moments
/// are untouched. The first group of the groupset is at the start of each node.
void CopyDSAEntries(Vec v,
                    std::span<double> packed,
                    std::size_t nodes,
                    std::size_t groups,
                    std::size_t node_stride,
                    bool to_host);
#endif

/// Copies `n` doubles within device memory.
void CopyDeviceToDeviceArray(double* dst, const double* src, std::size_t n);

/**
 * Checks out the local array of a device vector in device memory (VecGetArrayReadAndMemType when
 * `read_only`, VecGetArrayAndMemType otherwise) and restores it on destruction, including during
 * stack unwinding, unless Restore() already returned it.
 *
 * \throw std::logic_error If PETSc returns the array in host memory.
 */
template <bool read_only>
class ScopedDeviceVecArray
{
public:
  using Pointer = std::conditional_t<read_only, const PetscScalar*, PetscScalar*>;

  explicit ScopedDeviceVecArray(Vec vec) : vec_(vec)
  {
    PetscMemType mtype = PETSC_MEMTYPE_HOST;
    if constexpr (read_only)
      OpenSnPETScCall(VecGetArrayReadAndMemType(vec_, &array_, &mtype));
    else
      OpenSnPETScCall(VecGetArrayAndMemType(vec_, &array_, &mtype));
    checked_out_ = true;
    if (not PetscMemTypeDevice(mtype))
    {
      static_cast<void>(RestoreImpl());
      OpenSnLogicalError("ScopedDeviceVecArray: the vector array is not in device memory.");
    }
  }

  ScopedDeviceVecArray(const ScopedDeviceVecArray&) = delete;
  ScopedDeviceVecArray& operator=(const ScopedDeviceVecArray&) = delete;
  ScopedDeviceVecArray(ScopedDeviceVecArray&&) = delete;
  ScopedDeviceVecArray& operator=(ScopedDeviceVecArray&&) = delete;

  ~ScopedDeviceVecArray()
  {
    if (checked_out_)
      static_cast<void>(RestoreImpl());
  }

  /// The checked-out device array; null after Restore().
  Pointer Get() const { return array_; }

  /// Restores the array, reporting a PETSc error by throwing. Does nothing if already restored.
  void Restore()
  {
    if (checked_out_)
      OpenSnPETScCall(RestoreImpl());
  }

private:
  PetscErrorCode RestoreImpl()
  {
    checked_out_ = false;
    if constexpr (read_only)
      return VecRestoreArrayReadAndMemType(vec_, &array_);
    else
      return VecRestoreArrayAndMemType(vec_, &array_);
  }

  Vec vec_;
  Pointer array_ = nullptr;
  bool checked_out_ = false;
};

} // namespace opensn
