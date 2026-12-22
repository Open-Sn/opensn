// SPDX-FileCopyrightText: 2025 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/solvers/slepc_keigen_solver.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/solvers/pi_keigen_solver.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/discrete_ordinates_problem.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/acceleration/discrete_ordinates_keigen_acceleration.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/iterative_methods/wgs_context.h"
#include "modules/linear_boltzmann_solvers/lbs_problem/compute/lbs_compute.h"
#include "modules/linear_boltzmann_solvers/lbs_problem/vecops/lbs_vecops.h"
#include "framework/parameters/input_parameters.h"
#include "framework/logging/log.h"
#include "framework/utils/hdf_utils.h"
#include "framework/utils/error.h"
#include "framework/runtime.h"

namespace opensn
{

namespace
{

/// The power iteration solver of the warm start, or null without an acceleration method.
std::shared_ptr<PowerIterationKEigenSolver>
MakeWarmStart(const InputParameters& params,
              const std::shared_ptr<DiscreteOrdinatesProblem>& do_problem)
{
  auto acceleration =
    params.GetSharedPtrParam<DiscreteOrdinatesKEigenAcceleration>("acceleration", false);
  if (not acceleration)
    return nullptr;

  const auto tolerance = params.GetParamValue<double>("warm_start_tol");
  ParameterBlock pi_params;
  pi_params.AddParameter("name", params.GetParamValue<std::string>("name") + "_warm_start");
  pi_params.AddParameter("problem", std::static_pointer_cast<Problem>(do_problem));
  pi_params.AddParameter("acceleration", acceleration);
  pi_params.AddParameter("k_tol", tolerance);
  pi_params.AddParameter("fission_source_tol", tolerance);
  pi_params.AddParameter("max_iters", params.GetParamValue<int>("warm_start_max_iters"));
  pi_params.AddParameter("sweeps_per_update", params.GetParamValue<int>("sweeps_per_update"));
  pi_params.AddParameter("reset_phi0", params.GetParamValue<bool>("reset_phi0"));
  // The warm start makes the default single across-groupset pass per power iteration, with this
  // solver's tolerance, convergence check, and groupset order.
  pi_params.AddParameter("ags_tolerance", params.GetParamValue<double>("ags_tolerance"));
  pi_params.AddParameter("ags_convergence_check",
                         params.GetParamValue<std::string>("ags_convergence_check"));
  pi_params.AddParameter("ags_groupset_order",
                         params.GetParamValue<std::string>("ags_groupset_order"));
  return PowerIterationKEigenSolver::Create(pi_params);
}

} // namespace

InputParameters
SLEPcKEigenSolver::GetInputParameters()
{
  InputParameters params = DiscreteOrdinatesSolver::GetInputParameters();

  params.ChangeExistingParamToOptional("name", "SLEPcKEigenSolver");

  params.AddOptionalParameter("max_iters", 50, "Maximum number of EPS iterations");
  params.ConstrainParameterRange("max_iters", AllowableRangeLowLimit::New(1));
  params.AddOptionalParameter(
    "eigen_tol",
    1.0e-8,
    "EPS tolerance on the residual norm of the eigenpair relative to the eigenvalue");
  params.ConstrainParameterRange("eigen_tol", AllowableRangeLowLimit::New(0.0, false));
  params.AddOptionalParameter(
    "ncv",
    0,
    "Largest dimension of the subspace of the Krylov-Schur, Arnoldi, and subspace EPS types, "
    "which test convergence only when the subspace is full. Each dimension costs one transport "
    "solve. Zero leaves the choice to SLEPc");
  params.ConstrainParameterRange("ncv", AllowableRangeLowLimit::New(0));
  params.AddOptionalParameter("reset_phi0", true, "If true, reinitializes scalar fluxes to 1.0");
  params.AddOptionalParameter("eps_type", "krylovschur", "EPS solver type");
  params.ConstrainParameterRange(
    "eps_type", AllowableRangeList::New({"power", "subspace", "arnoldi", "krylovschur"}));
  params.AddOptionalParameter<std::shared_ptr<DiscreteOrdinatesKEigenAcceleration>>(
    "acceleration",
    {},
    "Acceleration method of a power iteration that gives the EPS its initial vector. Without it, "
    "the EPS starts from the current flux");
  params.AddOptionalParameter(
    "warm_start_tol",
    1.0e-4,
    "k_tol and fission_source_tol of the accelerated power iteration. Applies only with "
    "acceleration");
  params.ConstrainParameterRange("warm_start_tol", AllowableRangeLowLimit::New(0.0, false));
  params.AddOptionalParameter("warm_start_max_iters",
                              100,
                              "Maximum number of accelerated power iterations. Applies only with "
                              "acceleration");
  params.ConstrainParameterRange("warm_start_max_iters", AllowableRangeLowLimit::New(1));
  params.AddOptionalParameter("sweeps_per_update",
                              0,
                              "sweeps_per_update of the accelerated power iteration. Positive "
                              "values require CMFD acceleration");
  params.ConstrainParameterRange("sweeps_per_update", AllowableRangeLowLimit::New(0));

  return params;
}

std::shared_ptr<SLEPcKEigenSolver>
SLEPcKEigenSolver::Create(const ParameterBlock& params)
{
  return CreateObject<SLEPcKEigenSolver>("lbs::SLEPcKEigenSolver", params);
}

SLEPcKEigenSolver::SLEPcKEigenSolver(const InputParameters& params)
  : DiscreteOrdinatesSolver(params),
    context_(std::make_shared<SLEPcLinearKEigenContext>(do_problem_)),
    solver_(context_),
    warm_start_(MakeWarmStart(params, do_problem_)),
    reset_phi0_(params.GetParamValue<bool>("reset_phi0"))
{
  auto& tolerances = solver_.GetToleranceOptions();
  tolerances.residual_tolerance = params.GetParamValue<double>("eigen_tol");
  tolerances.maximum_iterations = params.GetParamValue<int>("max_iters");
  tolerances.subspace_dimension = params.GetParamValue<int>("ncv");
  solver_.SetEPSType(params.GetParamValue<std::string>("eps_type"));

  const auto& user_params = params.GetParametersAtAssignment();
  warm_start_options_given_ = user_params.Has("warm_start_tol") or
                              user_params.Has("warm_start_max_iters") or
                              user_params.Has("sweeps_per_update");
}

void
SLEPcKEigenSolver::CheckRequirements(std::vector<std::string>& errors) const
{
  CheckKEigenRequirements(errors);
  if (warm_start_options_given_ and not warm_start_)
    errors.emplace_back(GetName() +
                        ": warm_start_tol, warm_start_max_iters, and sweeps_per_update apply only "
                        "with acceleration.");
}

void
SLEPcKEigenSolver::InitializeSolver()
{
  log.Log() << "Initializing solver " << GetName();

  // The warm start validates its acceleration, reads restart data, and resets the flux as this
  // solver would.
  if (warm_start_)
  {
    warm_start_->Initialize();
    return;
  }

  bool restart_read = false;
  if (not do_problem_->GetOptions().restart.read_path.empty())
    restart_read = do_problem_->ReadRestartData();
  if (reset_phi0_ and not restart_read)
    LBSVecOps::SetPhiVectorScalarValues(*do_problem_, PhiSTLOption::PHI_OLD, 1.0);
}

void
SLEPcKEigenSolver::ExecuteSolver()
{
  do_problem_->RestoreAdjointSolutionOrientation();

  log.Log() << "Starting solver execution " << GetName();
  converged_ = false;

  if (warm_start_)
  {
    warm_start_->Execute();
    // The power iteration maps an adjoint solution to its physical orientation when it returns.
    do_problem_->RestoreAdjointSolutionOrientation();
  }

  {
    // Each operator application is a transport solve with the fission source removed from the
    // WGS operators. It allows max_ags_iterations across-groupset iterations, 100 by default, as
    // the steady-state solver does.
    const auto scopes =
      WGSContext::OverrideSourceScopes(*do_problem_,
                                       [](SourceFlags& lhs_scope, SourceFlags& rhs_scope)
                                       {
                                         lhs_scope.Unset(APPLY_WGS_FISSION_SOURCES);
                                         rhs_scope.Unset(APPLY_AGS_FISSION_SOURCES);
                                       });
    auto transport_settings = do_problem_->PreserveTransportSolveSettings();
    const auto ags_settings = ApplyAGSSettings();

    solver_.Setup();
    solver_.Solve();
    converged_ = context_->last_eps_solve.status == IterationStatus::CONVERGED;

    // Restore here so that a failure propagates; the guard only logs one during unwinding.
    transport_settings.Restore();
  }

  // The EPS tests only the residual of the eigenpair, which a higher mode can also meet.
  auto final_status = context_->last_eps_solve.status;
  if (converged_ and not CheckFundamentalMode(do_problem_->GetPhiNewLocal().ConstBlocks()))
  {
    converged_ = false;
    final_status = IterationStatus::FAILED;
  }

  do_problem_->RecordBoundaryInflow();

  if (do_problem_->GetOptions().use_precursors)
  {
    ComputePrecursors(*do_problem_);
    do_problem_->ScalePrecursors(1.0 / context_->eigenvalue);
  }

  // The restart data holds the EPS flux, its precursors, and k, which replace the data of the warm
  // start. It is written before the adjoint is reoriented, as the steady-state solver writes it.
  if (do_problem_->GetOptions().restart.writes_enabled)
    do_problem_->WriteRestartData(
      [this](hid_t file_id)
      { return H5CreateAttribute<double>(file_id, "keff", GetEigenvalue()); });

  // The adjoint is solved by sweeping the forward directions; map it to the physical adjoint.
  if (do_problem_->GetOptions().adjoint)
    do_problem_->ReorientAdjointSolution();

  log.Log() << no_wrap
            << FormatKEigenFinalSummary(
                 "SLEPc", context_->eigenvalue, -1.0, GetNumSweeps(), "sweeps", final_status);

  if (IsBalanceEnabled())
  {
    ComputeBalance(*do_problem_, 1.0 / context_->eigenvalue);
    log.Log() << "Balance table uses k-eigenvalue normalization (production scaled by 1/k_eff)";
  }

  log.Log() << "Finished solver execution " << GetName();
}

double
SLEPcKEigenSolver::GetEigenvalue() const
{
  return context_->eigenvalue;
}

unsigned int
SLEPcKEigenSolver::GetNumWarmStartIterations() const
{
  return warm_start_ ? warm_start_->GetNumPowerIterations() : 0;
}

BalanceTable
SLEPcKEigenSolver::ComputeBalanceTable() const
{
  return opensn::ComputeBalanceTable(*do_problem_, 1.0 / GetEigenvalue());
}

} // namespace opensn
