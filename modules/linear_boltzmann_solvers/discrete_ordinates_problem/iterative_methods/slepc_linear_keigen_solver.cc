// SPDX-FileCopyrightText: 2025 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/iterative_methods/slepc_linear_keigen_solver.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/iterative_methods/ags_linear_solver.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/iterative_methods/wgs_context.h"
#include "modules/linear_boltzmann_solvers/lbs_problem/compute/lbs_compute.h"
#include "modules/linear_boltzmann_solvers/lbs_problem/vecops/lbs_vecops.h"
#include "framework/math/petsc_utils/petsc_utils.h"
#include "framework/math/math.h"
#include "framework/logging/log.h"
#include "framework/utils/error.h"
#include "framework/runtime.h"
#include <algorithm>
#include <cmath>
#include <exception>
#include <iomanip>
#include <limits>
#include <memory>
#include <sstream>
#include <string>
#include <type_traits>

namespace opensn
{

namespace
{

/// Destroys a PETSc vector. A destructor cannot report an error, so the error code is ignored.
struct VecDestroyer
{
  void operator()(Vec vec) const { VecDestroy(&vec); }
};

/// Owns a PETSc vector, so that it is destroyed when an exception leaves its scope.
using OwnedVec = std::unique_ptr<std::remove_pointer_t<Vec>, VecDestroyer>;

/// Restores the problem's flux, source, and lagged angular flux vectors when destroyed.
struct SavedTransportState
{
  struct AngleAggregationState
  {
    AngleAggregation* angle_agg = nullptr;
    std::vector<double> psi_old;
    std::vector<double> psi_new;
  };

  DiscreteOrdinatesProblem& do_problem;
  std::vector<double> phi_old;
  std::vector<double> phi_new;
  std::vector<double> q_moments;
  std::vector<AngleAggregationState> angle_agg_states;

  explicit SavedTransportState(DiscreteOrdinatesProblem& do_problem)
    : do_problem(do_problem),
      phi_old(Copy(do_problem.GetPhiOldLocal())),
      phi_new(Copy(do_problem.GetPhiNewLocal())),
      q_moments(Copy(do_problem.GetQMomentsLocal()))
  {
    angle_agg_states.reserve(do_problem.GetGroupsets().size());
    for (const auto& groupset : do_problem.GetGroupsets())
    {
      if (not groupset.angle_agg)
        continue;
      angle_agg_states.push_back({groupset.angle_agg.get(),
                                  groupset.angle_agg->GetOldDelayedAngularDOFsAsSTLVector(),
                                  groupset.angle_agg->GetNewDelayedAngularDOFsAsSTLVector()});
    }
  }

  SavedTransportState(const SavedTransportState&) = delete;
  SavedTransportState& operator=(const SavedTransportState&) = delete;

  ~SavedTransportState() noexcept
  {
    try
    {
      Restore();
    }
    catch (...)
    {
      std::terminate();
    }
  }

  void Restore()
  {
    do_problem.GetPhiOldLocal().Assign(phi_old);
    do_problem.GetPhiNewLocal().Assign(phi_new);
    do_problem.GetQMomentsLocal().Assign(q_moments);
    for (const auto& state : angle_agg_states)
    {
      state.angle_agg->SetOldDelayedAngularDOFsFromSTLVector(state.psi_old);
      state.angle_agg->SetNewDelayedAngularDOFsFromSTLVector(state.psi_new);
    }
  }

  static std::vector<double> Copy(const GroupsetBlockedVector& vector)
  {
    const auto data = vector.Data();
    return {data.begin(), data.end()};
  }
};

/// Applies y = A x, where A = (I - D L^-1 M S)^-1 D L^-1 F. Changes the problem's vectors.
void
ApplyLinearKEigenOperator(SLEPcLinearKEigenContext& ctx, Vec x, Vec y)
{
  auto& do_problem = *ctx.do_problem;
  auto& phi_old_local = do_problem.GetPhiOldLocal();
  auto& phi_new_local = do_problem.GetPhiNewLocal();
  auto& q_moments_local = do_problem.GetQMomentsLocal();
  const auto num_groups = do_problem.GetNumGroups();

  LBSVecOps::SetPrimarySTLvectorFromGroupScopedPETScVec(
    do_problem, 0, num_groups - 1, x, PhiSTLOption::PHI_OLD);

  // The fission source of x is the input of the operator. The AGS solve applies the scattering
  // inverse, with fission removed from the WGS source scopes by the caller.
  q_moments_local.Fill(0.0);
  const auto active_set_source_function = do_problem.GetActiveSetSourceFunction();
  for (const auto& groupset : do_problem.GetGroupsets())
    active_set_source_function(groupset,
                               q_moments_local.Blocks(),
                               phi_old_local.ConstBlocks(),
                               APPLY_AGS_FISSION_SOURCES | APPLY_WGS_FISSION_SOURCES);

  // The lagged angular fluxes of reflecting boundaries and sweep cycles start at zero. A value left
  // by an earlier solve would add a term independent of x to y when the inner solves stop before
  // they converge, and the EPS requires a linear operator.
  for (const auto& groupset : do_problem.GetGroupsets())
    if (groupset.angle_agg)
    {
      groupset.angle_agg->ZeroIncomingDelayedPsi();
      groupset.angle_agg->ZeroOutgoingDelayedPsi();
    }

  auto ags_solver = do_problem.GetAGSSolver();
  OpenSnLogicalErrorIf(not ags_solver, "SLEPcLinearKEigenSolver: AGS solver is not available.");
  ags_solver->Solve();

  ctx.last_ags_solve = ags_solver->GetLastSolveSummary();
  ctx.last_wgs_solves.clear();
  ctx.last_wgs_solves.reserve(do_problem.GetNumWGSSolvers());
  auto inner_status =
    HasIterationStatus(ctx.last_ags_solve) ? ctx.last_ags_solve.status : IterationStatus::NONE;
  for (size_t gsid = 0; gsid < do_problem.GetNumWGSSolvers(); ++gsid)
  {
    auto wgs_context =
      std::dynamic_pointer_cast<WGSContext>(do_problem.GetWGSSolver(gsid)->GetContext());
    OpenSnLogicalErrorIf(not wgs_context, "SLEPcLinearKEigenSolver: Cast to WGSContext failed.");
    // A groupset solve without a status applied no convergence test (a single Richardson
    // iteration), so it counts as stopped by its iteration limit.
    if (HasIterationStatus(wgs_context->last_solve))
    {
      ctx.last_wgs_solves.emplace_back(wgs_context->last_solve);
      inner_status = MostSevereIterationStatus(inner_status, wgs_context->last_solve.status);
    }
    else
      inner_status = MostSevereIterationStatus(inner_status, IterationStatus::LIMIT);
  }
  // A later converged application does not undo an earlier approximate one.
  ctx.inner_status = MostSevereIterationStatus(ctx.inner_status, inner_status);

  LBSVecOps::SetGroupScopedPETScVecFromPrimarySTLvector(
    do_problem, 0, num_groups - 1, y, phi_new_local.Data());
}

/// Shell multiplication y = A x. Leaves the problem's vectors unchanged.
PetscErrorCode
ShellMult(Mat M, Vec x, Vec y)
{
  void* raw_ctx = nullptr;
  OpenSnPETScCall(MatShellGetContext(M, static_cast<void*>(&raw_ctx)));

  auto* ctx = static_cast<SLEPcLinearKEigenContext*>(raw_ctx);
  SavedTransportState saved_transport_state(*ctx->do_problem);
  ApplyLinearKEigenOperator(*ctx, x, y);
  return PETSC_SUCCESS;
}

IterationStatus
SLEPcStatusToIterationStatus(const PetscInt nconv,
                             const PetscInt iterations,
                             const int maximum_iterations,
                             const IterationStatus inner_status)
{
  if (inner_status == IterationStatus::FAILED or inner_status == IterationStatus::LIMIT)
    return inner_status;
  if (nconv > 0)
    return IterationStatus::CONVERGED;
  return iterations >= maximum_iterations ? IterationStatus::LIMIT : IterationStatus::NONE;
}

PetscErrorCode
SLEPcLinearKEigenMonitor(EPS /*eps*/,
                         PetscInt its,
                         PetscInt nconv,
                         PetscScalar* /*eigr*/, // NOLINT(readability-non-const-parameter)
                         PetscScalar* /*eigi*/, // NOLINT(readability-non-const-parameter)
                         PetscReal* errest,     // NOLINT(readability-non-const-parameter)
                         PetscInt nest,
                         void* ctx)
{
  auto* kctx = static_cast<SLEPcLinearKEigenContext*>(ctx);
  if (not kctx)
    return PETSC_SUCCESS;

  const bool has_error_estimate = nest > 0 and errest != nullptr;
  if (has_error_estimate)
    kctx->last_eps_residual = errest[0];
  kctx->last_eps_solve.num_iterations = static_cast<unsigned int>(its);
  kctx->last_eps_solve.metric_name = "residual";
  kctx->last_eps_solve.metric_value = kctx->last_eps_residual;

  if (kctx->do_problem->GetOptions().verbose_outer_iterations)
  {
    IterationSummary eps_summary = kctx->last_eps_solve;
    if (not has_error_estimate)
      eps_summary.metric_name.clear();
    const auto iteration_status =
      SLEPcStatusToIterationStatus(nconv, its, std::numeric_limits<int>::max(), kctx->inner_status);
    log.Log() << no_wrap
              << FormatEigenIteration("SLEPc EPS",
                                      static_cast<unsigned int>(its),
                                      eps_summary,
                                      kctx->last_ags_solve,
                                      kctx->last_wgs_solves,
                                      iteration_status);
  }

  return PETSC_SUCCESS;
}

} // namespace

void
SLEPcLinearKEigenSolver::SetMonitor()
{
  OpenSnPETScCall(EPSMonitorSet(eps_, SLEPcLinearKEigenMonitor, context_ptr_.get(), nullptr));
}

void
SLEPcLinearKEigenSolver::SetSystemSize()
{
  auto ctx = std::dynamic_pointer_cast<SLEPcLinearKEigenContext>(context_ptr_);
  // SLEPc solves the fission-production eigenproblem in scalar-flux space. Delayed angular
  // fluxes are solved as part of each transport inverse application, but they are internal
  // operator state rather than EPS eigenvector entries.
  const auto sizes = ctx->do_problem->LBSProblem::GetNumPhiIterativeUnknowns();
  num_local_dofs_ = static_cast<int64_t>(sizes.first);
  num_global_dofs_ = static_cast<int64_t>(sizes.second);
}

void
SLEPcLinearKEigenSolver::SetSystem()
{
  OpenSnPETScCall(MatCreateShell(opensn::mpi_comm,
                                 static_cast<PetscInt>(num_local_dofs_),
                                 static_cast<PetscInt>(num_local_dofs_),
                                 static_cast<PetscInt>(num_global_dofs_),
                                 static_cast<PetscInt>(num_global_dofs_),
                                 context_ptr_.get(),
                                 &A_));
  // PETSc erases the shell-operation type to PetscErrorCodeFn*, so a cast is required here.
  // NOLINTNEXTLINE(cppcoreguidelines-pro-type-cstyle-cast,modernize-redundant-void-arg)
  OpenSnPETScCall(MatShellSetOperation(A_, MATOP_MULT, (void (*)(void))ShellMult));

  x_ = CreateVector(num_local_dofs_, num_global_dofs_);
}

void
SLEPcLinearKEigenSolver::SetInitialGuess()
{
  auto ctx = std::dynamic_pointer_cast<SLEPcLinearKEigenContext>(context_ptr_);
  LBSVecOps::SetGroupScopedPETScVecFromPrimarySTLvector(*ctx->do_problem,
                                                        0,
                                                        ctx->do_problem->GetNumGroups() - 1,
                                                        x_,
                                                        ctx->do_problem->GetPhiOldLocal().Data());
}

void
SLEPcLinearKEigenSolver::Solve()
{
  auto ctx = std::dynamic_pointer_cast<SLEPcLinearKEigenContext>(context_ptr_);
  auto& do_problem = *ctx->do_problem;
  auto& phi_old_local = do_problem.GetPhiOldLocal();
  const auto num_groups = do_problem.GetNumGroups();

  log.Log() << "Executing SLEPc eigenvalue solver with iterative method "
            << GetIterativeMethodName();

  ctx->last_eps_residual = 1.0;
  ctx->last_operator_residual = 1.0;
  ctx->last_eps_solve = {};
  ctx->last_ags_solve = {};
  ctx->last_wgs_solves.clear();
  ctx->inner_status = IterationStatus::NONE;

  // The eigenvector is returned with the fission production of the initial guess. A flux without
  // fission production, such as the zero flux that SetAdjoint leaves, starts from the flat guess.
  double initial_production = ComputeFissionProduction(do_problem, phi_old_local.ConstBlocks());
  if (not(initial_production > 0.0) or not std::isfinite(initial_production))
  {
    LBSVecOps::SetPhiVectorScalarValues(do_problem, PhiSTLOption::PHI_OLD, 1.0);
    initial_production = ComputeFissionProduction(do_problem, phi_old_local.ConstBlocks());
  }
  SetInitialGuess();

  OpenSnPETScCall(EPSSetFromOptions(eps_));
  OpenSnPETScCall(EPSSetOperators(eps_, A_, nullptr));
  OpenSnPETScCall(EPSSetProblemType(eps_, EPS_NHEP));
  OpenSnPETScCall(EPSSetWhichEigenpairs(eps_, EPS_LARGEST_MAGNITUDE));
  OpenSnPETScCall(EPSSetTolerances(
    eps_, tolerance_options_.residual_tolerance, tolerance_options_.maximum_iterations));
  OpenSnPETScCall(EPSSetType(eps_, eps_type_.c_str()));
  OpenSnPETScCall(EPSSetDimensions(eps_,
                                   1,
                                   tolerance_options_.subspace_dimension > 0
                                     ? tolerance_options_.subspace_dimension
                                     : PETSC_DETERMINE,
                                   PETSC_DETERMINE));
  OpenSnPETScCall(EPSSetInitialSpace(eps_, 1, &x_));
  OpenSnPETScCall(EPSSolve(eps_));

  PetscInt nconv = 0;
  OpenSnPETScCall(EPSGetConverged(eps_, &nconv));
  PetscInt iterations = 0;
  OpenSnPETScCall(EPSGetIterationNumber(eps_, &iterations));

  ctx->last_eps_solve.num_iterations = static_cast<unsigned int>(iterations);
  ctx->last_eps_solve.status = SLEPcStatusToIterationStatus(
    nconv, iterations, tolerance_options_.maximum_iterations, ctx->inner_status);
  ctx->last_eps_solve.detail =
    nconv > 0 ? "eigenpairs_converged=" + std::to_string(nconv) : "no_eigenpairs_converged";
  ctx->last_eps_solve.metric_name = "residual";
  ctx->last_eps_solve.metric_value = ctx->last_eps_residual;

  OpenSnLogicalErrorIf(nconv == 0, "SLEPc EPS: No eigenpairs converged.");

  // The eigenvector has an arbitrary sign and scale. It is scaled to the fission production of the
  // initial guess, as power iteration keeps it.
  PetscScalar kr = 0.0;
  PetscScalar ki = 0.0;
  Vec x = CreateVector(num_local_dofs_, num_global_dofs_);
  const OwnedVec x_owner(x);
  Vec y = CreateVector(num_local_dofs_, num_global_dofs_);
  const OwnedVec y_owner(y);
  Vec residual = CreateVector(num_local_dofs_, num_global_dofs_);
  const OwnedVec residual_owner(residual);
  OpenSnPETScCall(EPSGetEigenpair(eps_, 0, &kr, &ki, x, nullptr));
  LBSVecOps::SetPrimarySTLvectorFromGroupScopedPETScVec(
    do_problem, 0, num_groups - 1, x, PhiSTLOption::PHI_OLD);
  const double eigenvector_production =
    ComputeFissionProduction(do_problem, phi_old_local.ConstBlocks());
  OpenSnLogicalErrorIf(eigenvector_production == 0.0 or not std::isfinite(eigenvector_production),
                       "SLEPcLinearKEigenSolver: the eigenvector has no fission production.");
  const double scale = initial_production > 0.0 and std::isfinite(initial_production)
                         ? initial_production / eigenvector_production
                         : 1.0 / eigenvector_production;
  OpenSnPETScCall(VecScale(x, scale));
  OpenSnLogicalErrorIf(not(kr > 0.0) or not std::isfinite(kr),
                       "SLEPcLinearKEigenSolver: invalid EPS eigenvalue " + std::to_string(kr));

  // One more transport solve, y = A (x / kr), gives k as the fission-production ratio and the
  // operator residual ||A x - k x|| / ||x||. These include the accuracy of the inner transport
  // solve. Its fission source is scaled by 1 / kr, as a power iteration scales its source by the
  // k of the previous iteration, so the scalar flux, outflows, and angular fluxes it leaves in the
  // problem all have the scale of the eigenvector. The problem is left as after a converged power
  // iteration: phi_new = A phi_old / kr.
  OpenSnPETScCall(VecScale(x, 1.0 / kr));
  ApplyLinearKEigenOperator(*ctx, x, y);
  OpenSnPETScCall(VecScale(x, kr));
  LBSVecOps::SetPrimarySTLvectorFromGroupScopedPETScVec(
    do_problem, 0, num_groups - 1, x, PhiSTLOption::PHI_OLD);
  const double F_prev = ComputeFissionProduction(do_problem, phi_old_local.ConstBlocks());
  const double F = ComputeFissionProduction(do_problem, do_problem.GetPhiNewLocal().ConstBlocks());
  ctx->eigenvalue = kr * F / F_prev;
  OpenSnLogicalErrorIf(ctx->eigenvalue <= 0.0 or not std::isfinite(ctx->eigenvalue),
                       "SLEPcLinearKEigenSolver: invalid k-eigenvalue " +
                         std::to_string(ctx->eigenvalue));

  OpenSnPETScCall(VecCopy(y, residual));
  OpenSnPETScCall(VecScale(residual, kr));
  OpenSnPETScCall(VecAXPY(residual, -ctx->eigenvalue, x));
  PetscReal x_norm = 0.0;
  PetscReal residual_norm = 0.0;
  OpenSnPETScCall(VecNorm(x, NORM_2, &x_norm));
  OpenSnPETScCall(VecNorm(residual, NORM_2, &residual_norm));
  ctx->last_operator_residual = (x_norm > 0.0) ? residual_norm / x_norm : residual_norm;
  OpenSnLogicalErrorIf(not std::isfinite(ctx->last_operator_residual),
                       "SLEPcLinearKEigenSolver: final operator residual is not finite.");

  if (ctx->inner_status == IterationStatus::FAILED or ctx->inner_status == IterationStatus::LIMIT)
  {
    ctx->last_eps_solve.status = ctx->inner_status;
    log.Log0Warning() << "SLEPcLinearKEigenSolver: the inner transport solves did not converge, so "
                         "the EPS solved an approximation of the k-eigenvalue operator and k is "
                         "not the transport eigenvalue. Raise l_max_its or max_ags_iterations.";
  }

  log.Log() << "SLEPc EPS eigenvalue " << std::setprecision(10) << kr
            << ", fission-production k-eigenvalue " << ctx->eigenvalue << ", operator residual "
            << std::scientific << std::setprecision(6) << ctx->last_operator_residual;

  if (do_problem.GetOptions().verbose_outer_iterations)
  {
    ctx->last_eps_solve.metric_name = "operator_residual";
    ctx->last_eps_solve.metric_value = ctx->last_operator_residual;
    log.Log() << no_wrap << FormatIterationSummary("SLEPc EPS", ctx->last_eps_solve);
  }

  const auto ags_solver = do_problem.GetAGSSolver();
  const double residual_tolerance = std::max({10.0 * tolerance_options_.residual_tolerance,
                                              ags_solver ? 10.0 * ags_solver->GetTolerance() : 0.0,
                                              1.0e-10});
  if (ctx->last_operator_residual > residual_tolerance)
    log.Log0Warning() << "SLEPcLinearKEigenSolver: final operator residual " << std::scientific
                      << std::setprecision(6) << ctx->last_operator_residual
                      << " exceeds diagnostic tolerance " << residual_tolerance
                      << ". This residual includes the accuracy of the inner transport solve.";
}

} // namespace opensn
