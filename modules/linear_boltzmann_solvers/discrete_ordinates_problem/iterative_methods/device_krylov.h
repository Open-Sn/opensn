// SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#pragma once

#include <petscmat.h>
#include <petscvec.h>
#include <cstddef>
#include <span>

namespace opensn
{

/**
 * Whether the within-group Krylov vectors of a problem live in device memory. This needs a GPU
 * problem and a PETSc built with CUDA. It is a test switch, enabled by setting the environment
 * variable OPENSN_DEVICE_KRYLOV to 1.
 */
bool UseDeviceKrylovVectors(bool use_gpus);

/**
 * Whether the within-group operator builds its scattering and fission sources on the GPU. This
 * needs a GPU problem. It is a test switch, enabled by setting the environment variable
 * OPENSN_DEVICE_SOURCE to 1.
 */
bool UseDeviceSourceMoments(bool use_gpus);

/// Creates a vector of the given sizes whose storage is in device memory.
Vec CreateDeviceVector(PetscInt local_size, PetscInt global_size);

/// Makes the vectors that `A` creates, and so the Krylov vectors of a solver using it, device
/// vectors.
void SetDeviceVectorType(Mat A);

/// Copies the first local entries of `v` to the host: the first head.size() to `head`, and the
/// next tail.size() to `tail`.
void CopyVecToHost(Vec v, std::span<double> head, std::span<double> tail = {});

/// Copies host arrays into the first local entries of `v`: `head` first, then `tail`.
void CopyHostToVec(std::span<const double> head, std::span<const double> tail, Vec v);

// GPU builds implement these in device_krylov.cu; CPU builds throw std::logic_error.
/// Copies `n` doubles from device memory to host memory.
void CopyDeviceToHostArray(double* dst, const double* src, std::size_t n);

/// Copies `n` doubles from host memory to device memory.
void CopyHostToDeviceArray(double* dst, const double* src, std::size_t n);

/// Copies `n` doubles within device memory.
void CopyDeviceToDeviceArray(double* dst, const double* src, std::size_t n);

} // namespace opensn
