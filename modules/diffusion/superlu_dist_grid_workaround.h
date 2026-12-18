// SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#pragma once

#include "framework/runtime.h"
#include "framework/utils/error.h"
#include "mpicpp-lite/mpicpp-lite.h"
#include "petscsys.h"
#include "petscversion.h"
#include <string>

/**
 * \file
 * Workaround for a defect of PETSc before 3.26.0. PETSc shares one SuperLU_DIST process grid
 * among the factorizations on a communicator. When a second factorization is set up while another
 * uses that grid, PETSc stores the second grid in place of the first, and destroying both
 * factorizations frees one grid twice. Each diffusion solver that can factor its matrix therefore
 * gets a communicator of its own.
 *
 * Once the minimum PETSc version is 3.26.0 or later, remove the workaround:
 * - delete this file and test/unit/diffusion/diffusion_superlu_dist_grid_workaround.cc,
 * - in DiffusionSolver, delete the `factorization_comm_` member and its include, and create the
 *   matrix and the KSP on opensn::mpi_comm,
 * - delete the paragraph on PETSc before 3.26.0 in doc/source/userguide/groupsets.rst.
 */

#if defined(PETSC_HAVE_SUPERLU_DIST) && PETSC_VERSION_LT(3, 26, 0)
#define OPENSN_SUPERLU_DIST_GRID_WORKAROUND
#endif

namespace opensn
{

/**
 * The communicator of the matrix and the KSP of a diffusion solver. It is opensn::mpi_comm, except
 * with the workaround for a solver that can factor its matrix, which owns a duplicate.
 */
class FactorizationCommunicator
{
public:
  FactorizationCommunicator() = default;
  ~FactorizationCommunicator();
  FactorizationCommunicator(const FactorizationCommunicator&) = delete;
  FactorizationCommunicator& operator=(const FactorizationCommunicator&) = delete;
  FactorizationCommunicator(FactorizationCommunicator&&) = delete;
  FactorizationCommunicator& operator=(FactorizationCommunicator&&) = delete;

  /**
   * Chooses the communicator. `policy_factors` tells whether the solver policy can select a
   * factorization. Options that set the KSP or PC type can select one too, so the options of the
   * solver, with the prefix `options_prefix`, must be in the global database. Collective over
   * opensn::mpi_comm. Call it before creating the matrix and the KSP. A solver that once got a
   * duplicate keeps it.
   */
  void Select(bool policy_factors, const std::string& options_prefix);

  /// The communicator chosen by Select.
  const mpi::Communicator& Get() const;

private:
#ifdef OPENSN_SUPERLU_DIST_GRID_WORKAROUND
  mpi::Communicator duplicate_ = MPI_COMM_NULL;
#endif
};

inline FactorizationCommunicator::~FactorizationCommunicator()
{
#ifdef OPENSN_SUPERLU_DIST_GRID_WORKAROUND
  if (duplicate_.is_valid() and not mpi::Environment::is_finalized())
    duplicate_.free();
#endif
}

inline void
FactorizationCommunicator::Select([[maybe_unused]] bool policy_factors,
                                  [[maybe_unused]] const std::string& options_prefix)
{
#ifdef OPENSN_SUPERLU_DIST_GRID_WORKAROUND
  if (duplicate_.is_valid())
    return;
  PetscBool pc_override = PETSC_FALSE;
  PetscBool ksp_override = PETSC_FALSE;
  OpenSnPETScCall(PetscOptionsHasName(nullptr, options_prefix.c_str(), "-pc_type", &pc_override));
  OpenSnPETScCall(PetscOptionsHasName(nullptr, options_prefix.c_str(), "-ksp_type", &ksp_override));
  if (policy_factors or pc_override == PETSC_TRUE or ksp_override == PETSC_TRUE)
    duplicate_ = opensn::mpi_comm.duplicate();
#endif
}

inline const mpi::Communicator&
FactorizationCommunicator::Get() const
{
#ifdef OPENSN_SUPERLU_DIST_GRID_WORKAROUND
  if (duplicate_.is_valid())
    return duplicate_;
#endif
  return opensn::mpi_comm;
}

} // namespace opensn
