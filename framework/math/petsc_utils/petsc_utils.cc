// SPDX-FileCopyrightText: 2024 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#include "framework/math/petsc_utils/petsc_utils.h"
#include "framework/data_types/parallel_vector/parallel_vector.h"
#include "framework/logging/log_format.h"
#include "framework/runtime.h"
#include "framework/logging/log.h"
#include <algorithm>
#include <sstream>
#include <limits>
#include <utility>

namespace opensn
{
namespace
{

PetscInt
ToPetscInt(const int64_t value, const char* name)
{
  OpenSnLogicalErrorIf(value < static_cast<int64_t>(std::numeric_limits<PetscInt>::min()) or
                         value > static_cast<int64_t>(std::numeric_limits<PetscInt>::max()),
                       std::string(name) + " (" + std::to_string(value) +
                         ") is outside the range of PETSc integers.");
  return static_cast<PetscInt>(value);
}
} // namespace

PETScOptionsDatabase::PETScOptionsDatabase(std::string prefix) : prefix_(std::move(prefix))
{
  OpenSnPETScCall(PetscOptionsCreate(&options_));
}

PETScOptionsDatabase::~PETScOptionsDatabase()
{
  OpenSnPETScCall(PetscOptionsDestroy(&options_));
}

void
PETScOptionsDatabase::Insert(const std::string& options_string)
{
  OpenSnPETScCall(PetscOptionsInsertString(options_, options_string.c_str()));

  // Nothing queries this database, so every option in it is unused and listed, except -help, which
  // PETSc marks as used when it is inserted. -help is not an option of the solver, so it keeps its
  // name.
  PetscInt num_options = 0;
  char** names = nullptr;
  char** values = nullptr;
  OpenSnPETScCall(PetscOptionsLeftGet(options_, &num_options, &names, &values));
  std::vector<Option> parsed_options;
  parsed_options.reserve(num_options + 1);
  for (PetscInt i = 0; i < num_options; ++i)
    parsed_options.push_back(
      {"-" + prefix_ + names[i],
       values[i] != nullptr ? std::optional<std::string>(values[i]) : std::nullopt});
  OpenSnPETScCall(PetscOptionsLeftRestore(options_, &num_options, &names, &values));

  const char* help_value = nullptr;
  PetscBool help_set = PETSC_FALSE;
  OpenSnPETScCall(PetscOptionsFindPair(options_, nullptr, "-help", &help_value, &help_set));
  if (help_set == PETSC_TRUE)
    parsed_options.push_back(
      {"-help", help_value != nullptr ? std::optional<std::string>(help_value) : std::nullopt});
  parsed_options_ = std::move(parsed_options);
}

PETScOptionsDatabase::Scope::Scope(const PETScOptionsDatabase& database)
{
  saved_.reserve(database.parsed_options_.size());
  try
  {
    for (const auto& option : database.parsed_options_)
    {
      const char* value = nullptr;
      PetscBool set = PETSC_FALSE;
      OpenSnPETScCall(PetscOptionsFindPair(nullptr, nullptr, option.name.c_str(), &value, &set));
      // FindPair falls back to the name without a _<number>_ part, and marks the option it finds
      // as used. The option itself is present only if an option of exactly its name is now used.
      PetscBool exact = PETSC_FALSE;
      if (set == PETSC_TRUE)
        OpenSnPETScCall(PetscOptionsUsed(nullptr, option.name.c_str() + 1, &exact));
      const bool was_set = exact == PETSC_TRUE;
      saved_.push_back(
        {option.name,
         was_set,
         was_set and value != nullptr ? std::optional<std::string>(value) : std::nullopt});
      OpenSnPETScCall(PetscOptionsSetValue(
        nullptr, option.name.c_str(), option.value ? option.value->c_str() : nullptr));
    }
  }
  catch (...)
  {
    Restore();
    throw;
  }
}

PETScOptionsDatabase::Scope::~Scope()
{
  Restore();
}

void
PETScOptionsDatabase::Scope::Restore()
{
  for (auto it = saved_.rbegin(); it != saved_.rend(); ++it)
  {
    if (it->was_set)
      OpenSnPETScCall(
        PetscOptionsSetValue(nullptr, it->name.c_str(), it->value ? it->value->c_str() : nullptr));
    else
      OpenSnPETScCall(PetscOptionsClearValue(nullptr, it->name.c_str()));
  }
  saved_.clear();
}

PETScSolverStatus
KSPReasonToPETScSolverStatus(const KSPConvergedReason reason)
{
  if (reason > 0)
    return PETScSolverStatus::CONVERGED;
  if (reason == KSP_DIVERGED_ITS)
    return PETScSolverStatus::LIMIT;
  if (reason < 0)
    return PETScSolverStatus::FAILED;
  if (reason == KSP_CONVERGED_ITERATING)
    return PETScSolverStatus::ITERATING;
  return PETScSolverStatus::NONE;
}

PETScSolverStatus
SNESReasonToPETScSolverStatus(const SNESConvergedReason reason)
{
  if (reason > 0)
    return PETScSolverStatus::CONVERGED;
  if (reason == SNES_DIVERGED_MAX_IT or reason == SNES_DIVERGED_FUNCTION_COUNT)
    return PETScSolverStatus::LIMIT;
  if (reason < 0)
    return PETScSolverStatus::FAILED;
  if (reason == SNES_CONVERGED_ITERATING)
    return PETScSolverStatus::ITERATING;
  return PETScSolverStatus::NONE;
}

const char*
PETScSolverStatusName(const PETScSolverStatus status)
{
  switch (status)
  {
    case PETScSolverStatus::CONVERGED:
      return "converged";
    case PETScSolverStatus::LIMIT:
      return "iteration_limit";
    case PETScSolverStatus::FAILED:
      return "failed";
    case PETScSolverStatus::ITERATING:
      return "iterating";
    case PETScSolverStatus::NONE:
    default:
      return "not_run";
  }
}

Vec
CreateVector(PetscInt local_size, PetscInt global_size)
{
  Vec x = nullptr;
  OpenSnPETScCall(VecCreate(opensn::mpi_comm, &x));
  OpenSnPETScCall(VecSetType(x, VECMPI));
  OpenSnPETScCall(VecSetSizes(x, local_size, global_size));
  OpenSnPETScCall(VecSetOption(x, VEC_IGNORE_NEGATIVE_INDICES, PETSC_TRUE));

  return x;
}

void
CreateVector(Vec& x, PetscInt local_size, PetscInt global_size)
{
  OpenSnPETScCall(VecCreate(opensn::mpi_comm, &x));
  OpenSnPETScCall(VecSetType(x, VECMPI));
  OpenSnPETScCall(VecSetSizes(x, local_size, global_size));
  OpenSnPETScCall(VecSetOption(x, VEC_IGNORE_NEGATIVE_INDICES, PETSC_TRUE));
}

Vec
CreateVectorWithGhosts(PetscInt local_size,
                       PetscInt global_size,
                       PetscInt nghosts,
                       const std::vector<int64_t>& ghost_indices)
{
  std::vector<PetscInt> ghost_indices_petsc;
  ghost_indices_petsc.reserve(ghost_indices.size());
  for (const auto gid : ghost_indices)
    ghost_indices_petsc.push_back(ToPetscInt(gid, "ghost_index"));

  Vec x = nullptr;
  OpenSnPETScCall(
    VecCreateGhost(opensn::mpi_comm,
                   local_size,
                   global_size,
                   nghosts,
                   (ghost_indices_petsc.empty()) ? nullptr : ghost_indices_petsc.data(),
                   &x));

  OpenSnPETScCall(VecSetOption(x, VEC_IGNORE_NEGATIVE_INDICES, PETSC_TRUE));

  return x;
}

Mat
CreateSquareMatrix(PetscInt local_size, PetscInt global_size)
{
  return CreateSquareMatrix(opensn::mpi_comm, local_size, global_size);
}

Mat
CreateSquareMatrix(MPI_Comm comm, PetscInt local_size, PetscInt global_size)
{
  Mat A = nullptr;
  OpenSnPETScCall(MatCreate(comm, &A));
  OpenSnPETScCall(MatSetType(A, MATMPIAIJ));
  OpenSnPETScCall(MatSetSizes(A, local_size, local_size, global_size, global_size));

  OpenSnPETScCall(MatMPIAIJSetPreallocation(A, 1, nullptr, 0, nullptr));
  OpenSnPETScCall(MatSetOption(A, MAT_NEW_NONZERO_ALLOCATION_ERR, PETSC_FALSE));
  OpenSnPETScCall(MatSetOption(A, MAT_IGNORE_ZERO_ENTRIES, PETSC_TRUE));

  return A;
}

void
CreateSquareMatrix(Mat& A, PetscInt local_size, PetscInt global_size)
{
  OpenSnPETScCall(MatCreate(opensn::mpi_comm, &A));
  OpenSnPETScCall(MatSetType(A, MATMPIAIJ));
  OpenSnPETScCall(MatSetSizes(A, local_size, local_size, global_size, global_size));

  OpenSnPETScCall(MatMPIAIJSetPreallocation(A, 1, nullptr, 0, nullptr));
  OpenSnPETScCall(MatSetOption(A, MAT_NEW_NONZERO_ALLOCATION_ERR, PETSC_FALSE));
  OpenSnPETScCall(MatSetOption(A, MAT_IGNORE_ZERO_ENTRIES, PETSC_TRUE));
}

void
InitMatrixSparsity(Mat& A,
                   const std::vector<int64_t>& nodal_nnz_in_diag,
                   const std::vector<int64_t>& nodal_nnz_off_diag)
{
  std::vector<PetscInt> nodal_nnz_in_diag_petsc;
  std::vector<PetscInt> nodal_nnz_off_diag_petsc;
  nodal_nnz_in_diag_petsc.reserve(nodal_nnz_in_diag.size());
  nodal_nnz_off_diag_petsc.reserve(nodal_nnz_off_diag.size());
  for (const auto nnz : nodal_nnz_in_diag)
    nodal_nnz_in_diag_petsc.push_back(ToPetscInt(nnz, "nodal_nnz_in_diag"));
  for (const auto nnz : nodal_nnz_off_diag)
    nodal_nnz_off_diag_petsc.push_back(ToPetscInt(nnz, "nodal_nnz_off_diag"));

  // Only the call that matches the type of the matrix has an effect.
  OpenSnPETScCall(MatSeqAIJSetPreallocation(A, 0, nodal_nnz_in_diag_petsc.data()));
  OpenSnPETScCall(MatMPIAIJSetPreallocation(
    A, 0, nodal_nnz_in_diag_petsc.data(), 0, nodal_nnz_off_diag_petsc.data()));
  OpenSnPETScCall(MatSetOption(A, MAT_NEW_NONZERO_ALLOCATION_ERR, PETSC_FALSE));
  OpenSnPETScCall(MatSetOption(A, MAT_IGNORE_ZERO_ENTRIES, PETSC_TRUE));
  OpenSnPETScCall(MatSetUp(A));
}

void
InitMatrixSparsity(Mat& A, int64_t nodal_nnz_in_diag, int64_t nodal_nnz_off_diag)
{
  // Only the call that matches the type of the matrix has an effect.
  OpenSnPETScCall(
    MatSeqAIJSetPreallocation(A, ToPetscInt(nodal_nnz_in_diag, "nodal_nnz_in_diag"), nullptr));
  OpenSnPETScCall(MatMPIAIJSetPreallocation(A,
                                            ToPetscInt(nodal_nnz_in_diag, "nodal_nnz_in_diag"),
                                            nullptr,
                                            ToPetscInt(nodal_nnz_off_diag, "nodal_nnz_off_diag"),
                                            nullptr));
  OpenSnPETScCall(MatSetOption(A, MAT_NEW_NONZERO_ALLOCATION_ERR, PETSC_FALSE));
  OpenSnPETScCall(MatSetOption(A, MAT_IGNORE_ZERO_ENTRIES, PETSC_TRUE));
}

PETScSolverSetup
CreateCommonKrylovSolverSetup(Mat matrix,
                              const std::string& solver_name,
                              const std::string& solver_type,
                              const std::string& preconditioner_type,
                              double rel_tol,
                              double abs_tol,
                              int64_t maximum_iterations)
{
  PETScSolverSetup setup;

  OpenSnPETScCall(KSPCreate(opensn::mpi_comm, &setup.ksp));
  OpenSnPETScCall(KSPSetOperators(setup.ksp, matrix, matrix));
  OpenSnPETScCall(KSPSetType(setup.ksp, solver_type.c_str()));

  OpenSnPETScCall(KSPSetOptionsPrefix(setup.ksp, solver_name.c_str()));

  OpenSnPETScCall(KSPGetPC(setup.ksp, &setup.pc));
  OpenSnPETScCall(PCSetType(setup.pc, preconditioner_type.c_str()));

  OpenSnPETScCall(KSPSetTolerances(
    setup.ksp, rel_tol, abs_tol, 1.0e50, ToPetscInt(maximum_iterations, "maximum_iterations")));
  OpenSnPETScCall(KSPSetInitialGuessNonzero(setup.ksp, PETSC_TRUE));

  OpenSnPETScCall(KSPSetFromOptions(setup.ksp));

  OpenSnPETScCall(KSPMonitorSet(setup.ksp, &KSPMonitorRelativeToRHS, nullptr, nullptr));

  return setup;
}

PetscErrorCode
KSPMonitorRelativeToRHS(KSP ksp, PetscInt n, PetscReal rnorm, void* /* context */)
{
  Vec Rhs = nullptr;
  PetscErrorCode ierr = KSPGetRhs(ksp, &Rhs);
  if (ierr != PETSC_SUCCESS)
    return ierr;
  double rhs_norm = 0.0;
  ierr = VecNorm(Rhs, NORM_2, &rhs_norm);
  if (ierr != PETSC_SUCCESS)
    return ierr;

  // Get solver name
  const char* ksp_name = nullptr;
  ierr = KSPGetOptionsPrefix(ksp, &ksp_name);
  if (ierr != PETSC_SUCCESS)
    return ierr;

  // Default to this if ksp_name is NULL
  const char NONAME_SOLVER[] = "NoName-Solver\0";

  if (ksp_name == nullptr)
    ksp_name = NONAME_SOLVER;

  // Print message
  std::stringstream buff;
  buff << ksp_name << " iteration = " << n;
  if (rhs_norm == 0.0)
  {
    // A PETSc norm can also round to zero for a very small nonzero vector.
    AppendNumericField(buff, "residual", rnorm, Scientific(6));
    buff << ", scale = absolute (PETSc reported a zero RHS norm)";
  }
  else
    AppendNumericField(buff, "residual", rnorm / rhs_norm, Scientific(6));

  log.Log() << no_wrap << buff.str();

  return PETSC_SUCCESS;
}

void
CopyVecToSTLvector(Vec x, std::vector<double>& data, size_t N, bool resize_STL)
{
  if (resize_STL)
  {
    data.clear();
    data.assign(N, 0.0);
  }
  else
    OpenSnLogicalErrorIf(data.size() < N,
                         "The destination vector has " + std::to_string(data.size()) +
                           " values, fewer than the " + std::to_string(N) + " to copy.");

  const PetscScalar* x_ref = nullptr;
  OpenSnPETScCall(VecGetArrayRead(x, &x_ref));

  std::copy(x_ref, x_ref + N, data.begin());

  OpenSnPETScCall(VecRestoreArrayRead(x, &x_ref));
}

void
CopyVecToSTLvectorWithGhosts(Vec x, std::vector<double>& data, size_t N, bool resize_STL)
{
  if (resize_STL)
  {
    data.clear();
    data.assign(N, 0.0);
  }
  else
    OpenSnLogicalErrorIf(data.size() != N,
                         "The destination vector has " + std::to_string(data.size()) +
                           " values, but " + std::to_string(N) + " are copied.");

  auto info = GetGhostVectorLocalViewRead(x);
  const PetscScalar* x_ref = info.x_localized_raw;
  std::copy(x_ref, x_ref + N, data.begin());

  RestoreGhostVectorLocalViewRead(x, info);
}

void
CopySTLvectorToVec(const std::vector<double>& data, Vec x, size_t N)
{
  PetscInt local_size = 0;
  OpenSnPETScCall(VecGetLocalSize(x, &local_size));
  const auto local_count = static_cast<size_t>(local_size);
  OpenSnInvalidArgumentIf(N > data.size() or N > local_count,
                          "PETSc vector copy count exceeds the source or local destination size.");
  PetscScalar* x_ref = nullptr;
  OpenSnPETScCall(VecGetArray(x, &x_ref));

  std::copy_n(data.begin(), N, x_ref);

  OpenSnPETScCall(VecRestoreArray(x, &x_ref));
}

void
CopyParallelVectorToVec(const ParallelVector& y, Vec x)
{
  const double* y_data = y.GetData();
  PetscScalar* x_data = nullptr;
  OpenSnPETScCall(VecGetArray(x, &x_data));
  std::copy(y_data, y_data + y.GetLocalSize(), x_data);
  OpenSnPETScCall(VecRestoreArray(x, &x_data));
}

void
CopyGlobalVecToSTLvector(Vec x,
                         const std::vector<int64_t>& global_indices,
                         std::vector<double>& data)
{
  std::vector<PetscInt> global_indices_petsc;
  global_indices_petsc.reserve(global_indices.size());
  for (const auto idx : global_indices)
    global_indices_petsc.push_back(ToPetscInt(idx, "global_index"));

  // Populating local indices
  const auto N = static_cast<PetscInt>(global_indices_petsc.size());
  std::vector<PetscInt> local_indices(N, 0);
  for (PetscInt counter = 0; counter < N; ++counter)
    local_indices[counter] = counter;

  // Creating PETSc vector
  Vec local_vec = nullptr;
  OpenSnPETScCall(VecCreateSeq(PETSC_COMM_SELF, N + 1, &local_vec));
  OpenSnPETScCall(VecSet(local_vec, 0.0));

  // Create and transfer index sets
  IS global_set = nullptr;
  IS local_set = nullptr;
  OpenSnPETScCall(ISCreateGeneral(
    PETSC_COMM_SELF, N, global_indices_petsc.data(), PETSC_COPY_VALUES, &global_set));
  OpenSnPETScCall(
    ISCreateGeneral(PETSC_COMM_SELF, N, local_indices.data(), PETSC_COPY_VALUES, &local_set));
  VecScatter scat = nullptr;
  OpenSnPETScCall(VecScatterCreate(x, global_set, local_vec, local_set, &scat));
  OpenSnPETScCall(VecScatterBegin(scat, x, local_vec, INSERT_VALUES, SCATTER_FORWARD));
  OpenSnPETScCall(VecScatterEnd(scat, x, local_vec, INSERT_VALUES, SCATTER_FORWARD));

  // Copy to STL
  data.clear();
  data.resize(N, 0.0);
  const PetscScalar* x_ref = nullptr;
  OpenSnPETScCall(VecGetArrayRead(local_vec, &x_ref));

  std::copy(x_ref, x_ref + N, data.begin());

  OpenSnPETScCall(VecRestoreArrayRead(local_vec, &x_ref));

  // Cleanup
  OpenSnPETScCall(VecScatterDestroy(&scat));
  OpenSnPETScCall(ISDestroy(&global_set));
  OpenSnPETScCall(ISDestroy(&local_set));

  OpenSnPETScCall(VecDestroy(&local_vec));
}

void
CommunicateGhostEntries(Vec x)
{
  OpenSnPETScCall(VecGhostUpdateBegin(x, INSERT_VALUES, SCATTER_FORWARD));
  OpenSnPETScCall(VecGhostUpdateEnd(x, INSERT_VALUES, SCATTER_FORWARD));
}

GhostVecLocalRaw
GetGhostVectorLocalViewRead(Vec x)
{
  GhostVecLocalRaw local_data;

  OpenSnPETScCall(VecGhostGetLocalForm(x, &local_data.x_localized));

  local_data.x_localized_raw = nullptr;
  OpenSnPETScCall(VecGetArrayRead(local_data.x_localized, &local_data.x_localized_raw));

  return local_data;
}

void
RestoreGhostVectorLocalViewRead(Vec x, GhostVecLocalRaw& local_data)
{
  OpenSnPETScCall(VecRestoreArrayRead(local_data.x_localized, &local_data.x_localized_raw));
  OpenSnPETScCall(VecGhostRestoreLocalForm(x, &local_data.x_localized));
}

std::string
GetPETScConvergedReasonstring(KSPConvergedReason reason)
{
  std::stringstream ostr;
  switch (reason)
  {
    // PETSc 3.24 renamed these reasons. The strings keep the old names, so the output does not
    // depend on the PETSc version.
#if PETSC_VERSION_LT(3, 24, 0)
    case KSP_CONVERGED_RTOL_NORMAL:
#else
    case KSP_CONVERGED_RTOL_NORMAL_EQUATIONS:
#endif
      ostr << "KSP_CONVERGED_RTOL_NORMAL";
      break;
#if PETSC_VERSION_LT(3, 24, 0)
    case KSP_CONVERGED_ATOL_NORMAL:
#else
    case KSP_CONVERGED_ATOL_NORMAL_EQUATIONS:
#endif
      ostr << "KSP_CONVERGED_ATOL_NORMAL";
      break;
    case KSP_CONVERGED_RTOL:
      ostr << "KSP_CONVERGED_RTOL";
      break;
    case KSP_CONVERGED_ATOL:
      ostr << "KSP_CONVERGED_ATOL";
      break;
    case KSP_CONVERGED_ITS:
      ostr << "KSP_CONVERGED_ITS";
      break;
#if PETSC_VERSION_LT(3, 19, 0)
    case KSP_CONVERGED_CG_NEG_CURVE:
      ostr << "KSP_CONVERGED_CG_NEG_CURVE";
      break;
#else
    case KSP_CONVERGED_NEG_CURVE:
      ostr << "KSP_CONVERGED_NEG_CURVE";
      break;
#endif
#if PETSC_VERSION_LT(3, 19, 0)
    case KSP_CONVERGED_CG_CONSTRAINED:
      ostr << "KSP_CONVERGED_CG_CONSTRAINED";
      break;
#endif
    case KSP_CONVERGED_STEP_LENGTH:
      ostr << "KSP_CONVERGED_STEP_LENGTH";
      break;
    case KSP_CONVERGED_HAPPY_BREAKDOWN:
      ostr << "KSP_CONVERGED_HAPPY_BREAKDOWN";
      break;
    case KSP_DIVERGED_NULL:
      ostr << "KSP_DIVERGED_NULL";
      break;
    case KSP_DIVERGED_ITS:
      ostr << "KSP_DIVERGED_ITS";
      break;
    case KSP_DIVERGED_DTOL:
      ostr << "KSP_DIVERGED_DTOL";
      break;
    case KSP_DIVERGED_BREAKDOWN:
      ostr << "KSP_DIVERGED_BREAKDOWN";
      break;
    case KSP_DIVERGED_BREAKDOWN_BICG:
      ostr << "KSP_DIVERGED_BREAKDOWN_BICG";
      break;
    case KSP_DIVERGED_NONSYMMETRIC:
      ostr << "KSP_DIVERGED_NONSYMMETRIC";
      break;
    case KSP_DIVERGED_INDEFINITE_PC:
      ostr << "KSP_DIVERGED_INDEFINITE_PC";
      break;
    case KSP_DIVERGED_NANORINF:
      ostr << "KSP_DIVERGED_NANORINF";
      break;
    case KSP_DIVERGED_INDEFINITE_MAT:
      ostr << "KSP_DIVERGED_INDEFINITE_MAT";
      break;
    default:
      ostr << "Unknown convergence reason";
  }

  return ostr.str();
}

std::string
GetPETScConvergedReasonstring(SNESConvergedReason reason)
{
  std::stringstream ostr;
  switch (reason)
  {
    case SNES_CONVERGED_FNORM_ABS:
      ostr << "SNES_CONVERGED_FNORM_ABS";
      break;
    case SNES_CONVERGED_FNORM_RELATIVE:
      ostr << "SNES_CONVERGED_FNORM_RELATIVE";
      break;
    case SNES_CONVERGED_SNORM_RELATIVE:
      ostr << "SNES_CONVERGED_SNORM_RELATIVE";
      break;
    case SNES_CONVERGED_ITS:
      ostr << "SNES_CONVERGED_ITS";
      break;
    case SNES_CONVERGED_USER:
      ostr << "SNES_CONVERGED_USER";
      break;
    case SNES_DIVERGED_FUNCTION_DOMAIN:
      ostr << "SNES_DIVERGED_FUNCTION_DOMAIN";
      break;
    case SNES_DIVERGED_FUNCTION_COUNT:
      ostr << "SNES_DIVERGED_FUNCTION_COUNT";
      break;
    case SNES_DIVERGED_LINEAR_SOLVE:
      ostr << "SNES_DIVERGED_LINEAR_SOLVE";
      break;
#if PETSC_VERSION_LT(3, 25, 0)
    case SNES_DIVERGED_FNORM_NAN:
#else
    case SNES_DIVERGED_FUNCTION_NANORINF:
#endif
      // PETSc 3.25 renamed this reason. The string keeps the old name, so the output does not
      // depend on the PETSc version.
      ostr << "SNES_DIVERGED_FNORM_NAN";
      break;
    case SNES_DIVERGED_MAX_IT:
      ostr << "SNES_DIVERGED_MAX_IT";
      break;
    case SNES_DIVERGED_LINE_SEARCH:
      ostr << "SNES_DIVERGED_LINE_SEARCH";
      break;
    case SNES_DIVERGED_INNER:
      ostr << "SNES_DIVERGED_INNER";
      break;
    case SNES_DIVERGED_LOCAL_MIN:
      ostr << "SNES_DIVERGED_LOCAL_MIN";
      break;
    case SNES_DIVERGED_DTOL:
      ostr << "SNES_DIVERGED_DTOL";
      break;
    case SNES_DIVERGED_JACOBIAN_DOMAIN:
      ostr << "SNES_DIVERGED_JACOBIAN_DOMAIN";
      break;
    case SNES_DIVERGED_TR_DELTA:
      ostr << "SNES_DIVERGED_TR_DELTA";
      break;
    case SNES_DIVERGED_USER:
      ostr << "SNES_DIVERGED_USER";
      break;
    case SNES_CONVERGED_ITERATING:
      ostr << "SNES_CONVERGED_ITERATING";
      break;
    default:
      ostr << "Unknown convergence reason";
  }

  return ostr.str();
}

} // namespace opensn
