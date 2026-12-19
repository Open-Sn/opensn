// SPDX-FileCopyrightText: 2024 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#pragma once

#include "framework/utils/error.h"
#include <petscksp.h>
#include <petscsnes.h>
#include <optional>
#include <string>
#include <type_traits>
#include <vector>

namespace opensn
{
class ParallelVector;

/// Generalized solver structure.
struct PETScSolverSetup
{
  KSP ksp{};
  PC pc{};

  std::string solver_name = "KSPSolver";

  std::string solver_type = KSPGMRES;
  std::string preconditioner_type = PCNONE;

  double relative_residual_tol = 1.0e-6;
  int maximum_iterations = 100;
};

enum class PETScSolverStatus
{
  NONE,
  ITERATING,
  CONVERGED,
  LIMIT,
  FAILED,
};

PETScSolverStatus KSPReasonToPETScSolverStatus(KSPConvergedReason reason);
PETScSolverStatus SNESReasonToPETScSolverStatus(SNESConvergedReason reason);
const char* PETScSolverStatusName(PETScSolverStatus status);

/**
 * Creates a general vector.
 *
 * This is a macro for:
 * \code
 * Vec x;
 * VecCreate(opensn::mpi_comm,&x);
 * VecSetType(x,VECMPI);
 * VecSetSizes(x, local_size, global_size);
 * VecSetOption(x,VEC_IGNORE_NEGATIVE_INDICES,PETSC_TRUE);
 *
 * return x;
 * \endcode
 */
Vec CreateVector(PetscInt local_size, PetscInt global_size);

/**
 * Creates a general vector.
 *
 * This is a function for:
 * \code
 * VecCreate(opensn::mpi_comm,&x);
 * VecSetType(x,VECMPI);
 * VecSetSizes(x, local_size, global_size);
 * VecSetOption(x,VEC_IGNORE_NEGATIVE_INDICES,PETSC_TRUE);
 * \endcode
 */
void CreateVector(Vec& x, PetscInt local_size, PetscInt global_size);

/**
 * Creates a general vector with ghost value support.
 *
 * This is a macro for:
 * \code
 * Vec x;
 * VecCreateGhost(opensn::mpi_comm,
 *                local_size,
 *                global_size,
 *                nghosts,
 *                ghost_indices.data(),
 *                &x);
 *
 * VecSetOption(x,VEC_IGNORE_NEGATIVE_INDICES,PETSC_TRUE);
 *
 * return x;
 * \endcode
 */
Vec CreateVectorWithGhosts(PetscInt local_size,
                           PetscInt global_size,
                           PetscInt nghosts,
                           const std::vector<int64_t>& ghost_indices);

/**
 * Creates a general square matrix.
 *
 * This is a function for:
 * \code
 * Mat A;
 * MatCreate(opensn::mpi_comm,&A);
 * MatSetType(A,MATMPIAIJ);
 * MatSetSizes(A,local_size, local_size,
 *               global_size, global_size);
 *
 * MatMPIAIJSetPreallocation(A,1, nullptr,
 *                           0, nullptr);
 * MatSetOption(A, MAT_NEW_NONZERO_ALLOCATION_ERR, PETSC_FALSE);
 * MatSetOption(A, MAT_IGNORE_ZERO_ENTRIES, PETSC_TRUE);
 *
 * return A;
 * \endcode
 */
Mat CreateSquareMatrix(PetscInt local_size, PetscInt global_size);

/// Creates a general square matrix, as above, on the communicator `comm`.
Mat CreateSquareMatrix(MPI_Comm comm, PetscInt local_size, PetscInt global_size);

/**
 * Creates a general square matrix.
 *
 * This is a function for:
 * \code
 * MatCreate(opensn::mpi_comm,&A);
 * MatSetType(A,MATMPIAIJ);
 * MatSetSizes(A,local_size, local_size,
 *               global_size, global_size);
 *
 * MatMPIAIJSetPreallocation(A,1, nullptr,
 *                           0, nullptr);
 * MatSetOption(A, MAT_NEW_NONZERO_ALLOCATION_ERR, PETSC_FALSE);
 * MatSetOption(A, MAT_IGNORE_ZERO_ENTRIES, PETSC_TRUE);
 * \endcode
 */
void CreateSquareMatrix(Mat& A, PetscInt local_size, PetscInt global_size);

/**
 * Initializes the sparsity pattern of a matrix.
 *
 * This is a macro for:
 * \code
 * MatSeqAIJSetPreallocation(A,0,nodal_nnz_in_diag.data());
 * MatMPIAIJSetPreallocation(A,0,nodal_nnz_in_diag.data(),
 *                             0,nodal_nnz_off_diag.data());
 * MatSetOption(A, MAT_NEW_NONZERO_ALLOCATION_ERR, PETSC_FALSE);
 * MatSetOption(A, MAT_IGNORE_ZERO_ENTRIES, PETSC_TRUE);
 * MatSetUp(A);
 * \endcode
 */
void InitMatrixSparsity(Mat& A,
                        const std::vector<int64_t>& nodal_nnz_in_diag,
                        const std::vector<int64_t>& nodal_nnz_off_diag);

/**
 * Initializes the sparsity pattern of a matrix.
 *
 * This is a macro for:
 * \code
 * MatSeqAIJSetPreallocation(A,nodal_nnz_in_diag,nullptr);
 * MatMPIAIJSetPreallocation(A,nodal_nnz_in_diag,nullptr,
 *                             nodal_nnz_off_diag,nullptr);
 * MatSetOption(A, MAT_NEW_NONZERO_ALLOCATION_ERR, PETSC_FALSE);
 * MatSetOption(A, MAT_IGNORE_ZERO_ENTRIES, PETSC_TRUE);
 * \endcode
 */
void InitMatrixSparsity(Mat& A, int64_t nodal_nnz_in_diag, int64_t nodal_nnz_off_diag);

/**
 * Creates a common Krylov-solver setup.
 *
 * This is a macro for:
 * \code
 * PETScSolverSetup setup;
 *
 * KSPCreate(opensn::mpi_comm,&setup.ksp);
 * KSPSetOperators(setup.ksp,ref_matrix,ref_matrix);
 * KSPSetType(setup.ksp,in_solver_type.c_str());
 *
 * KSPSetOptionsPrefix(setup.ksp,in_solver_name.c_str());
 *
 * KSPGetPC(setup.ksp,&setup.pc);
 * PCSetType(setup.pc,in_preconditioner_type.c_str());
 *
 * KSPSetTolerances(setup.ksp,1.e-50,
 *                  in_relative_residual_tolerance,1.0e50,
 *                  in_maximum_iterations);
 * KSPSetInitialGuessNonzero(setup.ksp,PETSC_TRUE);
 *
 * KSPMonitorSet(setup.ksp,&KSPMonitorRelativeToRHS,NULL,NULL);
 *
 * return setup;
 * \endcode
 */
PETScSolverSetup CreateCommonKrylovSolverSetup(Mat matrix,
                                               const std::string& solver_name = "KSPSolver",
                                               const std::string& solver_type = KSPGMRES,
                                               const std::string& preconditioner_type = PCNONE,
                                               double rel_tol = PETSC_DEFAULT,
                                               double abs_tol = PETSC_DEFAULT,
                                               int64_t maximum_iterations = 100);

/**
 * PETSc options that belong to one solver, the PETSc object with the options prefix of this
 * database.
 * Options inserted into the global database stay there and reach every later solver with the same
 * prefix, such as the solvers of a later problem or accelerator with the same name. The options
 * held here are in the global database only while a Scope of this object exists, so the solver
 * creates one around each of its PETSc calls that read options. Objects that PETSc creates inside
 * those calls, such as the blocks of a block Jacobi preconditioner and direct solver packages, read
 * the options too.
 */
class PETScOptionsDatabase
{
public:
  /**
   * Puts the options of a database into the global database and, when destroyed, restores the
   * values that those options had in the global database before.
   * The options therefore take precedence over those of PETSC_OPTIONS and the .petscrc files, which
   * apply to every solver. Scopes must be destroyed in the reverse order of their creation.
   */
  class Scope
  {
  public:
    explicit Scope(const PETScOptionsDatabase& database);
    ~Scope();
    Scope(const Scope&) = delete;
    Scope& operator=(const Scope&) = delete;
    Scope(Scope&&) = delete;
    Scope& operator=(Scope&&) = delete;

  private:
    struct SavedOption
    {
      std::string name;
      bool was_set = false;
      std::optional<std::string> value;
    };

    void Restore();

    std::vector<SavedOption> saved_;
  };

  /// Creates an empty database for the solver with the options prefix `prefix`.
  explicit PETScOptionsDatabase(std::string prefix);
  ~PETScOptionsDatabase();
  PETScOptionsDatabase(const PETScOptionsDatabase&) = delete;
  PETScOptionsDatabase& operator=(const PETScOptionsDatabase&) = delete;
  PETScOptionsDatabase(PETScOptionsDatabase&&) = delete;
  PETScOptionsDatabase& operator=(PETScOptionsDatabase&&) = delete;

  /**
   * Inserts options given in the form of a PETSc command line, without the options prefix, which
   * the database adds to each name. `-help` keeps its name. Later values replace earlier ones.
   */
  void Insert(const std::string& options_string);

private:
  struct Option
  {
    std::string name;
    std::optional<std::string> value;
  };

  const std::string prefix_;
  PetscOptions options_ = nullptr;
  /// The options of options_, with each name, after the prefix, and value exactly as PETSc parsed
  /// them.
  std::vector<Option> parsed_options_;
};

/// Report the residual norm supplied by PETSc divided by the 2-norm of the right-hand side.
/// If PETSc reports a zero right-hand-side norm, report the absolute residual norm instead.
PetscErrorCode KSPMonitorRelativeToRHS(KSP ksp, PetscInt n, PetscReal rnorm, void* context);

/// Copies a PETSc vector to a STL vector. Only the local portion is copied.
void CopyVecToSTLvector(Vec x, std::vector<double>& data, size_t N, bool resize_STL = true);

/// Copies a PETSc vector to a STL vector. Only the local portion is copied.
void
CopyVecToSTLvectorWithGhosts(Vec x, std::vector<double>& data, size_t N, bool resize_STL = true);

void CopySTLvectorToVec(const std::vector<double>& data, Vec x, size_t N);
void CopyParallelVectorToVec(const ParallelVector& y, Vec x);

/// Copies global values from a PETSc vector to a STL vector.
void CopyGlobalVecToSTLvector(Vec x,
                              const std::vector<int64_t>& global_indices,
                              std::vector<double>& data);

/**
 * Communicates ghost entries of a ghost vector. This operation is suitable when only a single
 * vector is communicated. When more than vector is communicated it would be more efficient to
 * "Begin" all the vectors followed by and "End" of each vector.
 */
void CommunicateGhostEntries(Vec x);

/// Simple data structure to keep track of a ghost vector's localized views.
struct GhostVecLocalRaw
{
  Vec x_localized = nullptr;
  const PetscScalar* x_localized_raw = nullptr;

  /// Returns a copy of the value at the specified index.
  double operator[](int index) const { return x_localized_raw[index]; }

  /// Returns a reference of the value at the specified index.
  PetscScalar operator()(int index) const { return x_localized_raw[index]; }
};

/// Gets a local raw view of a ghost vector.
GhostVecLocalRaw GetGhostVectorLocalViewRead(Vec x);

/// Gets a local raw view of a ghost vector.
void RestoreGhostVectorLocalViewRead(Vec x, GhostVecLocalRaw& local_data);

/// Gets the string value of a converged reason.
std::string GetPETScConvergedReasonstring(KSPConvergedReason reason);

/// Gets the string value of a converged reason.
std::string GetPETScConvergedReasonstring(SNESConvergedReason reason);

/**
 * Checks out the local array of a PETSc vector (VecGetArrayRead when `read_only`, VecGetArray
 * otherwise) and restores it on destruction, including during stack unwinding, unless Restore()
 * already returned it. A failed restore in the destructor is ignored, since it cannot be reported
 * there; call Restore() on the normal path so that a failure throws.
 *
 * Whether the array is checked out is tracked by a flag, not by the pointer: on a rank without
 * local entries PETSc may return a null array, which must still be restored.
 */
template <bool read_only>
class ScopedVecArray
{
public:
  using Pointer = std::conditional_t<read_only, const PetscScalar*, PetscScalar*>;

  explicit ScopedVecArray(Vec vec) : vec_(vec)
  {
    if constexpr (read_only)
      OpenSnPETScCall(VecGetArrayRead(vec_, &array_));
    else
      OpenSnPETScCall(VecGetArray(vec_, &array_));
    checked_out_ = true;
  }

  ScopedVecArray(const ScopedVecArray&) = delete;
  ScopedVecArray& operator=(const ScopedVecArray&) = delete;
  ScopedVecArray(ScopedVecArray&&) = delete;
  ScopedVecArray& operator=(ScopedVecArray&&) = delete;

  ~ScopedVecArray()
  {
    // Unwinding path: an error here cannot be reported, so it is ignored.
    if (checked_out_)
      (void)RestoreImpl();
  }

  /// The checked-out array; null after Restore(), and possibly null without local entries.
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
    // Cleared first, so that the destructor does not restore again after a failed restore.
    checked_out_ = false;
    if constexpr (read_only)
      return VecRestoreArrayRead(vec_, &array_);
    else
      return VecRestoreArray(vec_, &array_);
  }

  Vec vec_;
  Pointer array_ = nullptr;
  bool checked_out_ = false;
};

} // namespace opensn
