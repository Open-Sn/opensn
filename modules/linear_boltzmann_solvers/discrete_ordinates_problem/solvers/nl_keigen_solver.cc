// SPDX-FileCopyrightText: 2024 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/solvers/nl_keigen_solver.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/iterative_methods/power_iteration_keigen.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/iterative_methods/wgs_context.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/compute/discrete_ordinates_compute.h"
#include "modules/linear_boltzmann_solvers/lbs_problem/vecops/lbs_vecops.h"
#include "modules/linear_boltzmann_solvers/lbs_problem/compute/lbs_compute.h"
#include "framework/parameters/input_parameters.h"
#include "framework/logging/log.h"
#include "framework/utils/error.h"
#include "framework/utils/caliper_scopes.h"
#include "framework/utils/hdf_utils.h"
#include "framework/runtime.h"
#include "caliper/cali.h"
#include <cmath>
#include <limits>

namespace opensn
{

InputParameters
NonLinearKEigenSolver::GetInputParameters()
{
  InputParameters params = DiscreteOrdinatesSolver::GetInputParameters();

  params.ChangeExistingParamToOptional("name", "NonLinearKEigenSolver");

  // Non-linear solver parameters
  params.AddOptionalParameter("nl_abs_tol", 1.0e-8, "Non-linear absolute tolerance");
  params.AddOptionalParameter("nl_rel_tol", 1.0e-8, "Non-linear relative tolerance");
  params.AddOptionalParameter("nl_sol_tol", 1.0e-50, "Non-linear solution tolerance");
  params.AddOptionalParameter("nl_max_its", 50, "Non-linear maximum iterations");

  // Linear solver parameters
  params.AddOptionalParameter("l_abs_tol", 1.0e-8, "Linear absolute tolerance");
  params.AddOptionalParameter("l_rel_tol", 1.0e-8, "Linear relative tolerance");
  params.AddOptionalParameter("l_div_tol", 1.0e6, "Linear divergence tolerance");
  params.AddOptionalParameter("l_max_its", 50, "Linear maximum iterations");
  params.AddOptionalParameter("l_gmres_restart_intvl", 30, "GMRES restart interval");
  params.AddOptionalParameter("l_gmres_breakdown_tol", 0.1, "GMRES breakdown tolerance");
  params.AddOptionalParameter("reset_phi0",
                              true,
                              "If true, every Execute() starts from a flat flux of 1.0, unless it "
                              "resumes a restart. If false, it continues from the flux in the "
                              "problem.");
  params.AddOptionalParameter("num_initial_power_iterations",
                              0,
                              "The number of initial power iterations to execute before entering "
                              "the non-linear algorithm");
  params.ConstrainParameterRange("num_initial_power_iterations", AllowableRangeLowLimit::New(0));
  constexpr auto max_finite = std::numeric_limits<double>::max();
  for (const auto* name : {"nl_abs_tol",
                           "nl_rel_tol",
                           "nl_sol_tol",
                           "l_abs_tol",
                           "l_rel_tol",
                           "l_div_tol",
                           "l_gmres_breakdown_tol"})
    params.ConstrainParameterRange(name, AllowableRangeLowHighLimit::New(-max_finite, max_finite));

  return params;
}

std::shared_ptr<NonLinearKEigenSolver>
NonLinearKEigenSolver::Create(const ParameterBlock& params)
{
  return CreateObject<NonLinearKEigenSolver>("NonLinearKEigenSolver", params);
}

NonLinearKEigenSolver::NonLinearKEigenSolver(const InputParameters& params)
  : DiscreteOrdinatesSolver(params),
    nl_context_(std::make_shared<NLKEigenAGSContext>(do_problem_)),
    nl_solver_(nl_context_),
    reset_phi0_(params.GetParamValue<bool>("reset_phi0")),
    num_initial_power_its_(params.GetParamValue<unsigned int>("num_initial_power_iterations"))
{
  auto& tolerances = nl_solver_.GetToleranceOptions();

  tolerances.nl_abs_tol = params.GetParamValue<double>("nl_abs_tol");
  tolerances.nl_rel_tol = params.GetParamValue<double>("nl_rel_tol");
  tolerances.nl_sol_tol = params.GetParamValue<double>("nl_sol_tol");
  tolerances.nl_max_its = params.GetParamValue<int>("nl_max_its");

  tolerances.l_rel_tol = params.GetParamValue<double>("l_rel_tol");
  tolerances.l_abs_tol = params.GetParamValue<double>("l_abs_tol");
  tolerances.l_div_tol = params.GetParamValue<double>("l_div_tol");
  tolerances.l_max_its = params.GetParamValue<int>("l_max_its");
  tolerances.l_gmres_restart_intvl = params.GetParamValue<int>("l_gmres_restart_intvl");
  tolerances.l_gmres_breakdown_tol = params.GetParamValue<double>("l_gmres_breakdown_tol");
}

void
NonLinearKEigenSolver::CheckRequirements(std::vector<std::string>& errors) const
{
  CheckKEigenRequirements(errors);
  // The nonlinear residual applies WGDSA/TGDSA preconditioning to a single groupset only.
  if (do_problem_->GetNumGroupsets() > 1)
    for (const auto& groupset : do_problem_->GetGroupsets())
      if (groupset.apply_wgdsa or groupset.apply_tgdsa)
        errors.emplace_back("Groupset " + std::to_string(groupset.id) +
                            ": WGDSA/TGDSA preconditioning of the nonlinear k-eigenvalue solver "
                            "supports only single-groupset problems.");
}

void
NonLinearKEigenSolver::InitializeSolver()
{
  converged_.reset();
  CaliperPhaseScope cali_solve_phase("Solve", CaliperSolvePhaseDepth());
  CaliperRegionScope cali_nlke("NLKE", CaliperNLKEScopeDepth());
  CALI_CXX_MARK_SCOPE("Initialize");

  log.Log() << "Initializing solver " << GetName();

  // A restart supplies the initial guess of the next Execute: the flux and, if the file has one,
  // the eigenvalue. Power iteration writes the same data, so either solver can resume the other.
  restart_pending_ = false;
  double restart_k_eff = 1.0;
  if (not do_problem_->GetOptions().restart.read_path.empty())
    restart_pending_ = do_problem_->ReadRestartData(
      [this, &restart_k_eff](hid_t file_id)
      {
        if (H5Aexists(file_id, "keff") <= 0)
          return true;
        if (not H5ReadAttribute<double>(file_id, "keff", restart_k_eff))
          return false;
        OpenSnInvalidArgumentIf(not std::isfinite(restart_k_eff) or restart_k_eff <= 0.0,
                                GetName() + ": the restart eigenvalue keff = " +
                                  std::to_string(restart_k_eff) + " is not finite and positive.");
        return true;
      });
  if (restart_pending_)
    do_problem_->SetKEigenvalue(restart_k_eff);
  restart_solution_resets_ = do_problem_->GetNumSolutionResets();
}

void
NonLinearKEigenSolver::ExecuteSolver()
{
  converged_.reset();
  do_problem_->RestoreAdjointSolutionOrientation();

  CaliperPhaseScope cali_solve_phase("Solve", CaliperSolvePhaseDepth());
  CaliperRegionScope cali_nlke("NLKE", CaliperNLKEScopeDepth());

  log.Log() << "Starting solver execution " << GetName();

  // A reset of the problem's flux after the read, such as SetAdjoint(), discards the restart.
  const bool from_restart =
    restart_pending_ and do_problem_->GetNumSolutionResets() == restart_solution_resets_;
  restart_pending_ = false;
  const auto FissionProduction = [this]
  { return ComputeFissionProduction(*do_problem_, do_problem_->GetPhiOldLocal().ConstBlocks()); };
  // A flux without fission production, such as that after SetAdjoint(), cannot start the solve.
  const double starting_production = FissionProduction();
  if ((reset_phi0_ and not from_restart) or not(starting_production > 0.0) or
      not std::isfinite(starting_production))
    SetFlatFlux();

  const auto sweep_buffers = PrepareSweepBuffers();
  double initial_k_eff = do_problem_->GetKEigenvalue();
  if (num_initial_power_its_ > 0)
  {
    CALI_CXX_MARK_SCOPE("InitialPowerIteration");

    const auto ags_settings = ApplyAGSSettings();
    PowerIterationKEigen(*do_problem_,
                         nl_solver_.GetToleranceOptions().nl_abs_tol,
                         num_initial_power_its_,
                         do_problem_->GetKEigenvalue(),
                         initial_k_eff);
  }

  const double production = FissionProduction();
  OpenSnLogicalErrorIf(production <= 0.0 or not std::isfinite(production),
                       GetName() +
                         ": Initial guess has non-positive or non-finite fission production.");
  const double normalization = initial_k_eff / production;
  LBSVecOps::ScalePhiVector(*do_problem_, PhiSTLOption::PHI_OLD, normalization);
  LBSVecOps::ScalePhiVector(*do_problem_, PhiSTLOption::PHI_NEW, normalization);

  {
    CALI_CXX_MARK_SCOPE("Setup");
    nl_solver_.Setup();
  }
  nl_solver_.Solve();
  converged_ = nl_solver_.IsConverged();
  if (not IsConverged())
    log.Log0Warning() << GetName() << ": Nonlinear solve failed to converge";
  // Newton's method converges to the eigenpair nearest its start, which can be a higher mode.
  else
    converged_ = CheckFundamentalMode(do_problem_->GetPhiNewLocal().ConstBlocks());
  log.Log() << GetName() << " status = " << (IsConverged() ? "converged" : "not_converged");

  const auto& options = do_problem_->GetOptions();
  const double k_eff = nl_context_->kresid_func_context.k_eff;
  do_problem_->SetKEigenvalue(k_eff);
  if (options.use_precursors)
  {
    ComputePrecursors(*do_problem_);
    do_problem_->ScalePrecursors(1.0 / k_eff);
  }

  // As in power iteration, write the restart after the precursors and before the adjoint
  // reorientation, so that it holds the iterate. The nonlinear solve writes no timed dumps.
  if (options.restart.writes_enabled)
    do_problem_->WriteRestartData([k_eff](hid_t file_id)
                                  { return H5CreateAttribute<double>(file_id, "keff", k_eff); });

  do_problem_->RecordBoundaryInflow();

  if (IsConverged())
    ObserveKEigenvalue(/*nonlinear=*/true);

  // The adjoint is solved by sweeping the forward directions; map it to the physical adjoint.
  if (options.adjoint)
    do_problem_->ReorientAdjointSolution();

  if (IsBalanceEnabled())
  {
    ComputeBalance(*do_problem_, 1.0 / nl_context_->kresid_func_context.k_eff);
    log.Log() << "Balance table uses k-eigenvalue normalization (production scaled by 1/k_eff)";
  }

  log.Log() << "Finished solver execution " << GetName();
}

double
NonLinearKEigenSolver::GetEigenvalue() const
{
  return nl_context_->kresid_func_context.k_eff;
}

BalanceTable
NonLinearKEigenSolver::ComputeBalanceTable() const
{
  return opensn::ComputeBalanceTable(*do_problem_, 1.0 / GetEigenvalue());
}

} // namespace opensn
