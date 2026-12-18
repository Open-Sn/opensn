// SPDX-FileCopyrightText: 2024 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#include "modules/diffusion/diffusion.h"
#include "framework/logging/log_format.h"
#include "framework/math/spatial_discretization/spatial_discretization.h"
#include "framework/mesh/mesh/mesh.h"
#include "framework/math/petsc_utils/petsc_utils.h"
#include "framework/logging/log.h"
#include "framework/runtime.h"
#include "framework/utils/error.h"
#include <sstream>
#include <string>

namespace opensn
{

namespace
{

void
LogDiffusionSetup(const std::string& name, PetscInt num_global_dofs, KSP ksp)
{
  KSPType ksp_type = nullptr;
  OpenSnPETScCall(KSPGetType(ksp, &ksp_type));
  PC pc = nullptr;
  OpenSnPETScCall(KSPGetPC(ksp, &pc));
  PCType pc_type = nullptr;
  OpenSnPETScCall(PCGetType(pc, &pc_type));

  std::ostringstream out;
  out << name << " setup";
  AppendNumericField(out, "global_dofs", static_cast<std::size_t>(num_global_dofs));
  out << ", ksp = " << (ksp_type != nullptr ? ksp_type : "none")
      << ", pc = " << (pc_type != nullptr ? pc_type : "none");
  log.Log() << no_wrap << out.str();
}

void
LogDiffusionSolveStart(const std::string& name, Vec rhs)
{
  double rhs_norm = 0.0;
  OpenSnPETScCall(VecNorm(rhs, NORM_2, &rhs_norm));

  std::ostringstream out;
  out << name << " solve";
  AppendNumericField(out, "rhs_norm", rhs_norm, Scientific(6));
  log.Log() << no_wrap << out.str();
}

void
LogDiffusionSolveFinal(const std::string& name, KSP ksp, Vec x)
{
  double solution_norm = 0.0;
  OpenSnPETScCall(VecNorm(x, NORM_2, &solution_norm));

  KSPConvergedReason reason = KSP_CONVERGED_ITERATING;
  OpenSnPETScCall(KSPGetConvergedReason(ksp, &reason));
  PetscInt iterations = 0;
  OpenSnPETScCall(KSPGetIterationNumber(ksp, &iterations));

  const auto status = KSPReasonToPETScSolverStatus(reason);

  std::ostringstream out;
  out << name << " final, status = " << PETScSolverStatusName(status);
  AppendNumericField(out, "iterations", static_cast<std::size_t>(iterations));
  AppendNumericField(out, "solution_norm", solution_norm, Scientific(6));
  if (log.GetVerbosity() >= 2)
    out << ", detail = " << GetPETScConvergedReasonstring(reason);
  log.Log() << no_wrap << out.str();
}

} // namespace

DiffusionSolver::DiffusionSolver(std::string name,
                                 const opensn::SpatialDiscretization& sdm,
                                 const UnknownManager& uk_man,
                                 std::map<uint64_t, BoundaryCondition> bcs,
                                 MatID2XSMap map_mat_id_2_xs,
                                 const std::vector<UnitCellMatrices>& unit_cell_matrices,
                                 const bool suppress_bcs,
                                 const bool requires_ghosts,
                                 const bool verbose)
  : name_(std::move(name)),
    grid_(sdm.GetGrid()),
    sdm_(sdm),
    uk_man_(uk_man),
    bcs_(std::move(bcs)),
    mat_id_2_xs_map_(std::move(map_mat_id_2_xs)),
    unit_cell_matrices_(unit_cell_matrices),
    num_local_dofs_(static_cast<PetscInt>(sdm_.GetNumLocalDOFs(uk_man_))),
    num_global_dofs_(static_cast<PetscInt>(sdm_.GetNumGlobalDOFs(uk_man_))),
    A_(nullptr),
    rhs_(nullptr),
    ksp_(nullptr),
    requires_ghosts_(requires_ghosts),
    suppress_bcs_(suppress_bcs)
{
  options.verbose = verbose;
}

DiffusionSolver::~DiffusionSolver()
{
  OpenSnPETScCall(MatDestroy(&A_));
  OpenSnPETScCall(VecDestroy(&rhs_));
  OpenSnPETScCall(VecDestroy(&x_));
  OpenSnPETScCall(KSPDestroy(&ksp_));
  if (petsc_comm_.is_valid())
  {
    auto finalized = mpi::Environment::is_finalized();
    if (not finalized)
      petsc_comm_.free();
  }
}

std::string
DiffusionSolver::GetName() const
{
  return name_;
}

const Vec&
DiffusionSolver::GetRHS() const
{
  return rhs_;
}

const UnknownManager&
DiffusionSolver::GetUnknownStructure() const
{
  return uk_man_;
}

const SpatialDiscretization&
DiffusionSolver::GetSpatialDiscretization() const
{
  return sdm_;
}

std::pair<std::uint64_t, std::uint64_t>
DiffusionSolver::GetNumPhiIterativeUnknowns()
{
  return {sdm_.GetNumLocalDOFs(uk_man_), sdm_.GetNumGlobalDOFs(uk_man_)};
}

void
DiffusionSolver::LogMatrixAssembly() const
{
  if (not options.verbose)
    return;

  MatInfo info;
  OpenSnPETScCall(MatGetInfo(A_, MAT_GLOBAL_SUM, &info));

  std::ostringstream out;
  out << name_ << " matrix assembly";
  AppendNumericField(out, "nonzeros", static_cast<std::size_t>(info.nz_used));
  AppendNumericField(out, "allocated_nonzeros", static_cast<std::size_t>(info.nz_allocated));
  AppendNumericField(out, "mallocs", static_cast<std::size_t>(info.mallocs));
  log.Log() << no_wrap << out.str();
}

void
DiffusionSolver::AddToRHS(const std::vector<double>& values)
{
  const auto num_local_dofs = sdm_.GetNumLocalDOFs(uk_man_);
  if (num_local_dofs != values.size())
    throw std::invalid_argument("The diffusion source vector has " + std::to_string(values.size()) +
                                " values, but the solver has " + std::to_string(num_local_dofs) +
                                " local unknowns.");

  PetscScalar* rhs_ptr = nullptr;
  OpenSnPETScCall(VecGetArray(rhs_, &rhs_ptr));
  for (std::uint64_t i = 0; i < num_local_dofs; ++i)
    rhs_ptr[i] += values[i];
  OpenSnPETScCall(VecRestoreArray(rhs_, &rhs_ptr));
}

void
DiffusionSolver::AddToMatrix(const std::vector<PetscInt>& rows,
                             const std::vector<PetscInt>& cols,
                             const std::vector<double>& vals)
{
  if (rows.size() != cols.size() or rows.size() != vals.size())
    throw std::invalid_argument("The number of row entries, column entries, and value "
                                "entries do not agree.");
  for (int i = 0; i < vals.size(); ++i)
    OpenSnPETScCall(MatSetValue(A_, rows[i], cols[i], vals[i], ADD_VALUES));
  OpenSnPETScCall(MatAssemblyBegin(A_, MAT_FLUSH_ASSEMBLY));
  OpenSnPETScCall(MatAssemblyEnd(A_, MAT_FLUSH_ASSEMBLY));
}

void
DiffusionSolver::Initialize()
{
  // Create Matrix
  std::vector<int64_t> nodal_nnz_in_diag;
  std::vector<int64_t> nodal_nnz_off_diag;
  sdm_.BuildSparsityPattern(nodal_nnz_in_diag, nodal_nnz_off_diag, uk_man_);

  const bool petsc_options_policy = options.solver_policy == "petsc_options";
  const bool direct_policy = options.solver_policy == "direct" or
                             (options.solver_policy == "auto" and opensn::mpi_comm.size() == 1 and
                              num_global_dofs_ <= options.direct_solve_threshold);
  OpenSnInvalidArgumentIf(options.solver_policy != "auto" and options.solver_policy != "direct" and
                            options.solver_policy != "iterative" and not petsc_options_policy,
                          "Unsupported diffusion solver policy \"" + options.solver_policy +
                            "\". Valid values are auto, direct, iterative, and petsc_options.");

  // Solvers of problems with the same name share a prefix, so each solver keeps its options apart
  // and puts them in the global database only while it uses them.
  const std::string options_prefix = name_ + "_";
  petsc_options_ = std::make_unique<PETScOptionsDatabase>(options_prefix);
  if (not direct_policy and not petsc_options_policy)
  {
    std::vector<std::string> pc_options = {"pc_hypre_boomeramg_agg_nl 1",
                                           "pc_hypre_boomeramg_P_max 4",
                                           "pc_hypre_boomeramg_grid_sweeps_coarse 1",
                                           "pc_hypre_boomeramg_max_levels 25",
                                           "pc_hypre_boomeramg_relax_type_all symmetric-SOR/Jacobi",
                                           "pc_hypre_boomeramg_coarsen_type HMIS",
                                           "pc_hypre_boomeramg_interp_type ext+i"};

    if (grid_->GetDimension() == 2)
      pc_options.emplace_back("pc_hypre_boomeramg_strong_threshold 0.6");
    else if (grid_->GetDimension() == 3)
      pc_options.emplace_back("pc_hypre_boomeramg_strong_threshold 0.8");

    for (const auto& option : pc_options)
      petsc_options_->Insert("-" + option);
  }

  petsc_options_->Insert(options.additional_options_string);

  // A change of solver type through PETSc options can select a direct factorization even under the
  // iterative policy. Check the effective options before creating the matrix.
  const PETScOptionsDatabase::Scope petsc_options_scope(*petsc_options_);
  PetscBool pc_override = PETSC_FALSE;
  PetscBool ksp_override = PETSC_FALSE;
  OpenSnPETScCall(PetscOptionsHasName(nullptr, options_prefix.c_str(), "-pc_type", &pc_override));
  OpenSnPETScCall(PetscOptionsHasName(nullptr, options_prefix.c_str(), "-ksp_type", &ksp_override));
  if ((direct_policy or petsc_options_policy or pc_override or ksp_override) and
      not petsc_comm_.is_valid())
    petsc_comm_ = opensn::mpi_comm.duplicate();
  const auto& comm = petsc_comm_.is_valid() ? petsc_comm_ : opensn::mpi_comm;
  A_ = CreateSquareMatrix(comm, num_local_dofs_, num_global_dofs_);
  InitMatrixSparsity(A_, nodal_nnz_in_diag, nodal_nnz_off_diag);

  // Create RHS
  if (not requires_ghosts_)
    rhs_ = CreateVector(num_local_dofs_, num_global_dofs_);
  else
  {
    auto ghost_ids = sdm_.GetGhostDOFIndices(uk_man_);
    std::vector<int64_t> ghids(ghost_ids.begin(), ghost_ids.end());
    rhs_ = CreateVectorWithGhosts(num_local_dofs_,
                                  num_global_dofs_,
                                  static_cast<PetscInt>(sdm_.GetNumGhostDOFs(uk_man_)),
                                  ghids);
  }

  OpenSnPETScCall(VecDuplicate(rhs_, &x_));

  // Create KSP
  OpenSnPETScCall(KSPCreate(comm, &ksp_));
  OpenSnPETScCall(KSPSetOptionsPrefix(ksp_, options_prefix.c_str()));

  OpenSnPETScCall(
    KSPSetTolerances(ksp_, 1.0e-50, options.residual_tolerance, 1.0e50, options.max_iters));

  // Set Pre-conditioner
  PC pc = nullptr;
  OpenSnPETScCall(KSPGetPC(ksp_, &pc));
  if (not petsc_options_policy and direct_policy)
  {
    OpenSnPETScCall(KSPSetType(ksp_, KSPPREONLY));
    OpenSnPETScCall(PCSetType(pc, PCLU));
  }
  else if (not petsc_options_policy)
  {
    OpenSnPETScCall(KSPSetType(ksp_, KSPCG));
    OpenSnPETScCall(PCSetType(pc, PCHYPRE));

    OpenSnPETScCall(PCHYPRESetType(pc, "boomeramg"));
  }
  OpenSnPETScCall(PCSetFromOptions(pc));
  OpenSnPETScCall(KSPSetFromOptions(ksp_));

  if (options.verbose)
    LogDiffusionSetup(name_, num_global_dofs_, ksp_);
}

void
DiffusionSolver::Solve(std::vector<double>& solution, bool use_initial_guess)
{
  const std::string fname = "Diffusion solve";
  const PETScOptionsDatabase::Scope petsc_options_scope(*petsc_options_);
  OpenSnPETScCall(VecSet(x_, 0.0));

  // A direct (preonly) solve does not use an initial guess, and PETSc rejects a nonzero guess
  // for it.
  KSPType ksp_type = nullptr;
  OpenSnPETScCall(KSPGetType(ksp_, &ksp_type));
  const bool direct_solve = ksp_type != nullptr and std::string(ksp_type) == KSPPREONLY;
  OpenSnPETScCall(KSPSetInitialGuessNonzero(
    ksp_, (use_initial_guess and not direct_solve) ? PETSC_TRUE : PETSC_FALSE));

  // The tolerance is relative to the right-hand side. An absolute tolerance would stop the
  // correction solves of synthetic acceleration, whose right-hand side vanishes as the transport
  // iteration converges, before they correct anything.
  OpenSnPETScCall(
    KSPSetTolerances(ksp_, options.residual_tolerance, 1.0e-50, 1.0e50, options.max_iters));

  if (options.perform_symmetry_check)
  {
    PetscBool symmetry = PETSC_FALSE;
    OpenSnPETScCall(MatIsSymmetric(A_, 1.0e-6, &symmetry));
    if (symmetry == PETSC_FALSE)
      throw std::logic_error(fname + ": The matrix symmetry check failed.");
  }

  if (options.verbose)
  {
    OpenSnPETScCall(KSPMonitorSet(ksp_, &KSPMonitorRelativeToRHS, nullptr, nullptr));
    LogDiffusionSolveStart(name_, rhs_);
  }

  if (use_initial_guess)
    CopySTLvectorToVec(solution, x_, sdm_.GetNumLocalDOFs(uk_man_));

  // Solve
  OpenSnPETScCall(KSPSolve(ksp_, rhs_, x_));

  // Print convergence info
  if (options.verbose)
    LogDiffusionSolveFinal(name_, ksp_, x_);

  // Transfer petsc solution to vector
  if (requires_ghosts_)
  {
    CommunicateGhostEntries(x_);
    sdm_.LocalizePETScVectorWithGhosts(x_, solution, uk_man_);
  }
  else
    sdm_.LocalizePETScVector(x_, solution, uk_man_);
}

void
DiffusionSolver::Solve(Vec petsc_solution, bool use_initial_guess)
{
  const std::string fname = "Diffusion solve";
  const PETScOptionsDatabase::Scope petsc_options_scope(*petsc_options_);
  OpenSnPETScCall(VecSet(x_, 0.0));

  // A direct (preonly) solve does not use an initial guess, and PETSc rejects a nonzero guess
  // for it.
  KSPType ksp_type = nullptr;
  OpenSnPETScCall(KSPGetType(ksp_, &ksp_type));
  const bool direct_solve = ksp_type != nullptr and std::string(ksp_type) == KSPPREONLY;
  OpenSnPETScCall(KSPSetInitialGuessNonzero(
    ksp_, (use_initial_guess and not direct_solve) ? PETSC_TRUE : PETSC_FALSE));

  // The tolerance is relative to the right-hand side. An absolute tolerance would stop the
  // correction solves of synthetic acceleration, whose right-hand side vanishes as the transport
  // iteration converges, before they correct anything.
  OpenSnPETScCall(
    KSPSetTolerances(ksp_, options.residual_tolerance, 1.0e-50, 1.0e50, options.max_iters));

  if (options.perform_symmetry_check)
  {
    PetscBool symmetry = PETSC_FALSE;
    OpenSnPETScCall(MatIsSymmetric(A_, 1.0e-6, &symmetry));
    if (symmetry == PETSC_FALSE)
      throw std::logic_error(fname + ": The matrix symmetry check failed.");
  }

  if (options.verbose)
  {
    OpenSnPETScCall(KSPMonitorSet(ksp_, &KSPMonitorRelativeToRHS, nullptr, nullptr));
    LogDiffusionSolveStart(name_, rhs_);
  }

  if (use_initial_guess)
  {
    OpenSnPETScCall(VecCopy(petsc_solution, x_));
  }

  // Solve
  OpenSnPETScCall(KSPSolve(ksp_, rhs_, x_));

  // Print convergence info
  if (options.verbose)
    LogDiffusionSolveFinal(name_, ksp_, x_);

  // Transfer petsc solution to vector
  OpenSnPETScCall(VecCopy(x_, petsc_solution));
}

} // namespace opensn
