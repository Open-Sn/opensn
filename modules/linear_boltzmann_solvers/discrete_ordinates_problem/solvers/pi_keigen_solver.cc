// SPDX-FileCopyrightText: 2024 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/solvers/pi_keigen_solver.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/discrete_ordinates_problem.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/compute/discrete_ordinates_compute.h"
#include "modules/linear_boltzmann_solvers/lbs_problem/vecops/lbs_vecops.h"
#include "modules/linear_boltzmann_solvers/lbs_problem/iterative_methods/iteration_logging.h"
#include "modules/linear_boltzmann_solvers/lbs_problem/compute/lbs_compute.h"
#include "framework/logging/log.h"
#include "framework/utils/caliper_scopes.h"
#include "framework/utils/hdf_utils.h"
#include "framework/utils/error.h"
#include "framework/parameters/input_parameters.h"
#include "framework/runtime.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/acceleration/discrete_ordinates_keigen_acceleration.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/iterative_methods/ags_linear_solver.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/iterative_methods/convergence.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/iterative_methods/anderson_mixer.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep/angle_aggregation/angle_aggregation.h"
#include "caliper/cali.h"
#include <algorithm>
#include <cmath>
#include <iomanip>
#include <limits>
#include <memory>
#include <sstream>

namespace opensn
{
namespace
{

/// Default of the fission_source_tol parameter.
constexpr double FISSION_SOURCE_TOL_DEFAULT = 1.0e-6;
/// Default of the anderson_depth parameter with an acceleration method that supports mixing.
constexpr unsigned int ANDERSON_DEPTH_DEFAULT = 5;

/**
 * The anderson_depth parameter if it is given. Otherwise ANDERSON_DEPTH_DEFAULT with an
 * acceleration method that supports Anderson mixing and a fission-source test, which mixing needs,
 * and zero without.
 */
unsigned int
AndersonDepth(const InputParameters& params,
              const std::shared_ptr<DiscreteOrdinatesKEigenAcceleration>& acceleration)
{
  if (params.GetParametersAtAssignment().Has("anderson_depth"))
    return params.GetParamValue<unsigned int>("anderson_depth");
  const bool supported = acceleration and acceleration->SupportsAndersonMixing() and
                         params.GetParamValue<double>("fission_source_tol") > 0.0;
  return supported ? ANDERSON_DEPTH_DEFAULT : 0;
}

/**
 * Relative L2 change between two flux iterates, each normalized by its fission production so that
 * the arbitrary eigenvector scale of power iteration does not enter.
 */
double
NormalizedFluxChange(const std::vector<double>& phi_old,
                     const double production_old,
                     const std::vector<double>& phi_new,
                     const double production_new)
{
  double local_sums[2] = {0.0, 0.0};
  for (std::size_t i = 0; i < phi_new.size(); ++i)
  {
    const double shape_new = phi_new[i] / production_new;
    const double difference = shape_new - phi_old[i] / production_old;
    local_sums[0] += difference * difference;
    local_sums[1] += shape_new * shape_new;
  }
  double global_sums[2] = {0.0, 0.0};
  mpi_comm.all_reduce(local_sums, 2, global_sums, mpi::op::sum<double>());
  return std::sqrt(global_sums[0] / std::max(global_sums[1], 1.0e-300));
}

} // namespace

InputParameters
PowerIterationKEigenSolver::GetInputParameters()
{
  InputParameters params = DiscreteOrdinatesSolver::GetInputParameters();

  params.ChangeExistingParamToOptional("name", "PowerIterationKEigenSolver");
  params.AddOptionalParameter<std::shared_ptr<DiscreteOrdinatesKEigenAcceleration>>(
    "acceleration", {}, "The acceleration method");
  params.AddOptionalParameter("max_iters", 1000, "Maximum power iterations allowed");
  params.AddOptionalParameter(
    "k_tol",
    1.0e-10,
    "Tolerance on the estimated relative error of the k-eigenvalue: the relative change of k "
    "between power iterations must be below k_tol (1 - rho) in two consecutive iterations, where "
    "rho is the convergence rate of the power iteration, estimated from the change of the "
    "production-normalized flux between iterations. Values below 1.0e-12 are treated as "
    "1.0e-12.");
  params.AddOptionalParameter(
    "fission_source_tol",
    FISSION_SOURCE_TOL_DEFAULT,
    "Tolerance on the estimated error of the fission-source shape: the root-mean-square relative "
    "change of the cell fission sources, each divided by the total fission production, must be "
    "below fission_source_tol (1 - rho), with rho as for k_tol. This test is applied in addition "
    "to the k_tol test. Zero disables it.");
  params.ConstrainParameterRange("fission_source_tol", AllowableRangeLowLimit::New(0.0));
  params.AddOptionalParameter(
    "anderson_depth",
    0,
    "Number of previous power iterations that Anderson mixing combines. Zero disables Anderson "
    "mixing. Mixing combines the scalar flux, the lagged angular fluxes, and k, and starts after "
    "anderson_start plain power iterations. It needs fission_source_tol > 0 and coarse SCDSA "
    "acceleration. The mixer stores 2 anderson_depth + 2 copies of that state. If it is not "
    "given, it is 5 with coarse SCDSA and fission_source_tol > 0, and otherwise 0.");
  params.ConstrainParameterRange("anderson_depth", AllowableRangeLowLimit::New(0));
  params.AddOptionalParameter(
    "anderson_start",
    3,
    "Number of plain power iterations of each Execute() before Anderson mixing starts. Applies "
    "only with anderson_depth > 0.");
  params.AddOptionalParameter(
    "sweeps_per_update",
    0,
    "Maximum number of within-group iterations of each groupset in each AGS pass of a power "
    "iteration with CMFD or coarse SCDSA acceleration. An iteration is one sweep with classic "
    "Richardson iteration, and the PETSc methods make additional sweeps. Zero, the default, "
    "selects 4 with Anderson mixing and otherwise 1, or the deprecated update_wgs_max_its of CMFD "
    "when that is given. Applies only with CMFD and coarse SCDSA acceleration.");
  params.ConstrainParameterRange("sweeps_per_update", AllowableRangeLowLimit::New(0));
  params.AddOptionalParameter("reset_phi0", true, "If true, reinitializes scalar fluxes to 1.0");
  return params;
}

std::shared_ptr<PowerIterationKEigenSolver>
PowerIterationKEigenSolver::Create(const ParameterBlock& params)
{
  return CreateObject<PowerIterationKEigenSolver>("lbs::PowerIterationKEigenSolver", params);
}

PowerIterationKEigenSolver::PowerIterationKEigenSolver(const InputParameters& params)
  : DiscreteOrdinatesSolver(params),
    acceleration_(
      params.GetSharedPtrParam<DiscreteOrdinatesKEigenAcceleration>("acceleration", false)),
    max_iters_(params.GetParamValue<unsigned int>("max_iters")),
    k_eff_(1.0),
    k_tolerance_(params.GetParamValue<double>("k_tol")),
    fission_source_tolerance_(params.GetParamValue<double>("fission_source_tol")),
    sweeps_per_update_(params.GetParamValue<unsigned int>("sweeps_per_update")),
    anderson_depth_(AndersonDepth(params, acceleration_)),
    anderson_start_(params.GetParamValue<unsigned int>("anderson_start")),
    F_prev_(1.0),
    reset_phi0_(params.GetParamValue<bool>("reset_phi0")),
    q_moments_local_(do_problem_->GetQMomentsLocal()),
    phi_old_local_(do_problem_->GetPhiOldLocal()),
    phi_new_local_(do_problem_->GetPhiNewLocal()),
    groupsets_(do_problem_->GetGroupsets())
{
}

void
PowerIterationKEigenSolver::CheckRequirements(std::vector<std::string>& errors) const
{
  CheckKEigenRequirements(errors);
  // Anderson mixing changes the iterate between power iterations, so the change of k alone does
  // not certify convergence of the mixed iteration.
  if (anderson_depth_ > 0 and fission_source_tolerance_ <= 0.0)
    errors.emplace_back(GetName() + ": anderson_depth > 0 requires fission_source_tol > 0.");
  // Mixing is tested only as an outer iteration around coarse SCDSA, whose default of 4 sweeps per
  // update gives the smooth map it needs.
  if (anderson_depth_ > 0 and (not acceleration_ or not acceleration_->SupportsAndersonMixing()))
    errors.emplace_back(GetName() +
                        ": anderson_depth applies only with coarse SCDSA acceleration.");
  if (sweeps_per_update_ > 0 and (not acceleration_ or not acceleration_->UsesSweepsPerUpdate()))
    errors.emplace_back(GetName() +
                        ": sweeps_per_update applies only with CMFD or coarse SCDSA acceleration.");
  if (not acceleration_)
    return;
  if (&acceleration_->GetProblem() != do_problem_.get())
    errors.emplace_back("acceleration " + acceleration_->GetName() +
                        " was created for a different problem than the one this solver solves.");
  else
    acceleration_->CheckRequirements(errors);
}

ScopedRestore
PowerIterationKEigenSolver::PrepareProblem()
{
  const auto& options = do_problem_->GetOptions();
  active_set_source_function_ = do_problem_->GetActiveSetSourceFunction();

  const bool print_ags_iters =
    options.verbose_inner_iterations and do_problem_->GetNumGroupsets() > 1;
  auto ags_solver = do_problem_->GetAGSSolver();
  OpenSnLogicalErrorIf(not ags_solver, GetName() + ": AGS solver not available.");
  ags_solver->SetVerbosity(print_ags_iters);

  return WGSContext::OverrideSourceScopes(*do_problem_,
                                          [](SourceFlags& lhs_scope, SourceFlags& rhs_scope)
                                          {
                                            lhs_scope.Unset(APPLY_WGS_FISSION_SOURCES);
                                            rhs_scope.Unset(APPLY_AGS_FISSION_SOURCES);
                                          });
}

void
PowerIterationKEigenSolver::InitializeSolver()
{
  CaliperPhaseScope cali_solve_phase("Solve", CaliperSolvePhaseDepth());
  CaliperRegionScope cali_pi("PI", CaliperPIScopeDepth());
  CALI_CXX_MARK_SCOPE("Initialize");

  log.Log() << "Initializing solver " << GetName();

  const auto scopes = PrepareProblem();
  const auto& options = do_problem_->GetOptions();
  bool restart_successful = false;
  if (not options.restart.read_path.empty())
    restart_successful = ReadRestartData();

  if (reset_phi0_ and not restart_successful)
    LBSVecOps::SetPhiVectorScalarValues(*do_problem_, PhiSTLOption::PHI_OLD, 1.0);

  F_prev_ = ComputeFissionProduction(*do_problem_, phi_old_local_);
}

void
PowerIterationKEigenSolver::ExecuteSolver()
{
  do_problem_->RestoreAdjointSolutionOrientation();

  CaliperPhaseScope cali_solve_phase("Solve", CaliperSolvePhaseDepth());
  CaliperRegionScope cali_pi("PI", CaliperPIScopeDepth());

  log.Log() << "Starting solver execution " << GetName();

  const auto scopes = PrepareProblem();

  // This solver and its acceleration method change the within-group and across-groupset solve
  // settings of the problem; restore them when this solve returns or throws.
  auto transport_settings = do_problem_->PreserveTransportSolveSettings();
  {
    // Unless the problem sets max_ags_iterations, each power iteration makes one pass over the
    // groupsets: the fission source is lagged anyway, so the power iteration converges the
    // coupling between groupsets together with the fission source.
    auto ags_solver = do_problem_->GetAGSSolver();
    OpenSnLogicalErrorIf(not ags_solver, GetName() + ": AGS solver not available.");
    if (do_problem_->GetNumGroupsets() > 1)
      ags_solver->SetMaxIterations(do_problem_->GetOptions().max_ags_iterations.value_or(1));
  }
  // The within-group settings of an unaccelerated power iteration, for the verification updates.
  std::vector<std::pair<unsigned int, double>> plain_wgs_settings;
  plain_wgs_settings.reserve(groupsets_.size());
  for (const auto& groupset : groupsets_)
    plain_wgs_settings.emplace_back(groupset.max_iterations, groupset.residual_tolerance);
  unsigned int num_failed_verifications = 0;
  double previous_verification_excess = std::numeric_limits<double>::infinity();
  bool verification_stagnated = false;
  // After a failed verification, the convergence tests use tolerances divided by this factor, so
  // that the next verification follows further convergence of the accelerated iteration.
  double tolerance_scale = 1.0;

  // A problem setter after Initialize() can change the flux or the fission operator. SetAdjoint
  // zeroes the flux, and SetXSMap changes the fission production of the same flux. The first
  // eigenvalue update is therefore measured from the production of the current flux. A flux
  // without fission production starts again from the flat guess of Initialize().
  F_prev_ = ComputeFissionProduction(*do_problem_, phi_old_local_);
  if (not(F_prev_ > 0.0) or not std::isfinite(F_prev_))
  {
    LBSVecOps::SetPhiVectorScalarValues(*do_problem_, PhiSTLOption::PHI_OLD, 1.0);
    F_prev_ = ComputeFissionProduction(*do_problem_, phi_old_local_);
  }

  // The acceleration is built from the problem's current runtime objects for each Execute(), so a
  // problem setter between calls (e.g. SetXSMap) cannot leave it with stale operators.
  if (acceleration_)
  {
    CALI_CXX_MARK_SCOPE("Acceleration");
    acceleration_->Initialize(*this);
    acceleration_->PreExecute();
  }

  const auto& options = do_problem_->GetOptions();
  // The first change is measured from the current eigenvalue: 1.0 for a new solver, otherwise the
  // result of the previous solve or the restart value.
  double k_eff_prev = k_eff_;
  double k_eff_change = 1.0;
  bool previous_k_change_converged = false;
  ConvergenceRateEstimator rate_estimator;
  std::vector<double> phi_previous;
  const bool test_fission_source = fission_source_tolerance_ > 0.0;
  std::vector<double> fission_source_previous;
  if (test_fission_source)
    fission_source_previous = ComputeNormalizedCellFissionSources(*do_problem_, phi_old_local_);
  fission_source_change_ = 0.0;
  // Anderson mixing treats each power iteration as one evaluation of a fixed-point map G. Its
  // history starts anew in each Execute().
  std::unique_ptr<AndersonMixer> anderson;
  if (anderson_depth_ > 0)
    anderson = std::make_unique<AndersonMixer>(anderson_depth_);
  bool anderson_initialized = false;

  // Start power iterations
  unsigned int nit = 0;
  num_power_iterations_ = 0;
  converged_ = false;
  bool converged = false;
  CALI_CXX_MARK_LOOP_BEGIN(pi_iteration, "PIIteration");
  while (nit < max_iters_)
  {
    CALI_CXX_MARK_LOOP_ITERATION(pi_iteration, nit);

    OpenSnLogicalErrorIf(k_eff_ <= 0.0 or not std::isfinite(k_eff_),
                         GetName() + ": invalid k_eff encountered: " + std::to_string(k_eff_));

    const bool anderson_active = anderson and nit >= anderson_start_;
    std::vector<double> anderson_input;
    if (anderson_active)
    {
      if (not anderson_initialized)
      {
        InitializeAndersonState();
        anderson_initialized = true;
      }
      anderson_input = GatherAndersonState(false);
    }

    // The iterate at the start of this power iteration, for the convergence-rate estimate
    phi_previous = phi_old_local_;
    const double production_previous = ComputeFissionProduction(*do_problem_, phi_previous);

    // Set the fission source
    {
      CALI_CXX_MARK_SCOPE("Source");
      SetLBSFissionSource(phi_old_local_, false);
    }
    do_problem_->ScaleQMoments(1.0 / k_eff_);

    if (acceleration_)
    {
      CALI_CXX_MARK_SCOPE("Acceleration");
      acceleration_->PrePowerIteration();
    }

    // This solves the inners for transport
    auto ags_solver = do_problem_->GetAGSSolver();
    OpenSnLogicalErrorIf(not ags_solver, GetName() + ": AGS solver not available.");
    ags_solver->Solve();

    // Get k-eigenvalue from the acceleration method
    if (acceleration_)
    {
      CALI_CXX_MARK_SCOPE("Acceleration");
      k_eff_ = acceleration_->PostPowerIteration();
    }
    // Recompute k-eigenvalue
    else
    {
      const auto F_new = ComputeFissionProduction(*do_problem_, phi_new_local_);
      OpenSnLogicalErrorIf(
        F_prev_ == 0.0, GetName() + ": previous fission production is zero. Cannot update k_eff.");
      k_eff_ = F_new / F_prev_ * k_eff_;
      F_prev_ = F_new;
    }

    OpenSnLogicalErrorIf(k_eff_ <= 0.0 or not std::isfinite(k_eff_),
                         GetName() + ": invalid k_eff computed: " + std::to_string(k_eff_));

    // Check convergence, bookkeeping
    k_eff_change = std::fabs(k_eff_ - k_eff_prev) / k_eff_;
    k_eff_prev = k_eff_;
    nit += 1;
    num_power_iterations_ = nit;

    // The k error of a power iteration converging at rate rho is about its change / (1 - rho), so
    // the change is compared with k_tol (1 - rho). The rate is estimated from the change of the
    // production-normalized flux, which is smoother than the k sequence. The change must pass in
    // two consecutive iterations: a single small change also occurs where a non-monotone k sequence
    // turns around (accelerated iterations can overshoot), which is not convergence.
    rate_estimator.Update(
      NormalizedFluxChange(phi_previous,
                           production_previous,
                           phi_new_local_,
                           ComputeFissionProduction(*do_problem_, phi_new_local_)));
    const bool k_change_converged =
      rate_estimator.Passes(k_eff_change, std::max(k_tolerance_, 1.0e-12) / tolerance_scale);
    // The k-eigenvalue can settle before the flux shape: in a large, loosely coupled core a
    // shape error can leave k nearly unchanged. The fission-source test checks the shape directly.
    bool fission_source_converged = true;
    if (test_fission_source)
    {
      auto fission_source = ComputeNormalizedCellFissionSources(*do_problem_, phi_new_local_);
      fission_source_change_ =
        ComputeFissionSourceRMSChange(fission_source_previous, fission_source);
      fission_source_previous = std::move(fission_source);
      fission_source_converged =
        rate_estimator.Passes(fission_source_change_, fission_source_tolerance_ / tolerance_scale);
    }
    converged = k_change_converged and previous_k_change_converged and fission_source_converged and
                (not acceleration_ or acceleration_->AllowsPowerIterationConvergence());
    previous_k_change_converged = k_change_converged;

    // Replace the image of this power iteration by the Anderson combination of the recent ones.
    // The changes of the next iteration are then measured from the combined iterate, so that every
    // convergence test measures the residual of the fixed-point map. An update whose correction
    // the acceleration skipped is an evaluation of a different map, so it does not enter the
    // history, and the history starts anew after it.
    if (anderson_active and not converged and acceleration_->LastCorrectionSkipped())
    {
      anderson->Reset();
      if (options.verbose_outer_iterations)
        log.Log() << "Anderson mixing history reset after a skipped correction";
    }
    else if (anderson_active and not converged)
    {
      const auto next = anderson->Mix(anderson_input, GatherAndersonState(true));
      if (anderson->LastDepth() > 0)
      {
        if (CommitAndersonState(next))
        {
          k_eff_prev = k_eff_;
          F_prev_ = ComputeFissionProduction(*do_problem_, phi_old_local_);
          if (test_fission_source)
            fission_source_previous =
              ComputeNormalizedCellFissionSources(*do_problem_, phi_old_local_);
        }
        else
          anderson->Reset();
      }
      if (options.verbose_outer_iterations)
        log.Log() << "Anderson mixing depth = " << anderson->LastDepth()
                  << ", residual = " << anderson->LastResidualNorm()
                  << ", gamma = " << anderson->LastGammaNorm();
    }

    // An accelerated iteration can meet the criteria at a state that is not a transport eigenpair
    // to the tolerances: its k can come from the acceleration and stop changing first, or it can
    // stop at a fixed point of the acceleration only. One power iteration without acceleration
    // checks this. If it changes the iterate too much, the iteration continues from its result,
    // with its convergence tolerances divided by the excess of the change over its limit, and at
    // least by 10. If the next check, after that further convergence, has not halved the excess,
    // the accelerated iteration converges to a state that is not a transport eigenpair, and it
    // stops.
    double verification_excess = 0.0;
    if (converged and acceleration_)
      verification_excess = VerifyWithPlainPowerIteration(plain_wgs_settings);
    if (verification_excess > 1.0)
    {
      converged = false;
      previous_k_change_converged = false;
      ++num_failed_verifications;
      verification_stagnated = verification_excess > 0.5 * previous_verification_excess;
      previous_verification_excess = verification_excess;
      tolerance_scale *= std::max(verification_excess, 10.0);
      k_eff_prev = k_eff_;
      if (test_fission_source)
        fission_source_previous = ComputeNormalizedCellFissionSources(*do_problem_, phi_old_local_);
      if (anderson)
        anderson->Reset();
    }

    // Print iteration summary
    if (options.verbose_outer_iterations)
    {
      std::vector<IterationSummary> wgs_summaries;
      wgs_summaries.reserve(do_problem_->GetNumWGSSolvers());
      for (size_t gsid = 0; gsid < do_problem_->GetNumWGSSolvers(); ++gsid)
      {
        auto context =
          std::dynamic_pointer_cast<WGSContext>(do_problem_->GetWGSSolver(gsid)->GetContext());
        OpenSnLogicalErrorIf(not context, GetName() + ": Cast to WGSContext failed.");
        if (HasIterationStatus(context->last_solve))
          wgs_summaries.emplace_back(context->last_solve);
      }

      const auto ags_summary = ags_solver->GetLastSolveSummary();
      const auto outer_status = IterationStatusFromSolve(converged, nit >= max_iters_);
      // The reactivity is that of the printed k_eff_, which Anderson mixing may have replaced. The
      // change still compares the image of this iteration with the previous iterate.
      const double reactivity = (k_eff_ - 1.0) / k_eff_;
      std::ostringstream iter_info;
      iter_info << FormatKEigenOuterIteration(
        "PI",
        nit,
        k_eff_,
        k_eff_change,
        reactivity * 1.0e5,
        ags_summary,
        wgs_summaries,
        outer_status,
        test_fission_source ? std::optional<double>(fission_source_change_) : std::nullopt);
      log.Log() << no_wrap << iter_info.str();
      if (acceleration_)
      {
        const auto acceleration_info = acceleration_->GetPowerIterationConvergenceInfo();
        if (not acceleration_info.empty())
          log.Log() << no_wrap << acceleration_info;
      }
    }

    if (options.restart.writes_enabled and do_problem_->TriggerRestartDump())
      WriteRestartData();

    if (converged or verification_stagnated)
      break;
  } // for k iterations
  CALI_CXX_MARK_LOOP_END(pi_iteration);
  convergence_rate_ = rate_estimator.GetRate();

  // Restore here so that a failure propagates; the guard only logs one during unwinding.
  transport_settings.Restore();

  if (not converged and num_failed_verifications > 0)
    log.Log0Warning() << GetName() << ": the accelerated iteration met the convergence criteria "
                      << num_failed_verifications
                      << " time(s), but one power iteration without acceleration changed k_eff or "
                         "the fission source by more than "
                      << kVerificationFactor << " times their tolerances each time"
                      << (verification_stagnated ? ", without converging further" : "")
                      << ". The solution is not a transport eigenpair to the tolerances.";
  // A power iteration can converge to a higher mode, whose fission source changes sign.
  IterationStatus final_status = IterationStatusFromSolve(converged, true);
  if (converged and not CheckFundamentalMode(phi_new_local_))
  {
    converged = false;
    final_status = IterationStatus::FAILED;
  }
  converged_ = converged;

  // If restarts are enabled, always write a restart dump upon convergence or
  // when we reach the iteration limit
  if (options.restart.writes_enabled)
    WriteRestartData();

  do_problem_->RecordBoundaryInflow();

  // The adjoint is solved by sweeping the forward directions; map it to the physical adjoint
  // after the final restart dump so that restart data holds the iterate.
  if (options.adjoint)
    do_problem_->ReorientAdjointSolution();

  // Print summary
  const auto total_num_sweeps = GetNumSweeps();

  log.Log() << no_wrap
            << FormatKEigenFinalSummary(
                 "PI", k_eff_, k_eff_change, total_num_sweeps, "sweeps", final_status);
  // The error of an iteration converging at rate rho is about its last change / (1 - rho). Without
  // acceleration and with inner solves that converge in every power iteration, the rate is the
  // dominance ratio.
  {
    std::ostringstream rate_info;
    rate_info << "PI convergence rate = " << std::setprecision(6) << convergence_rate_;
    if (convergence_rate_ < 1.0)
    {
      rate_info << std::scientific << std::setprecision(2)
                << ", estimated k_eff error = " << k_eff_change / (1.0 - convergence_rate_);
      if (test_fission_source)
        rate_info << ", estimated fission source error = "
                  << fission_source_change_ / (1.0 - convergence_rate_);
    }
    log.Log() << no_wrap << rate_info.str();
  }

  if (options.use_precursors)
  {
    ComputePrecursors(*do_problem_);
    do_problem_->ScalePrecursors(1.0 / k_eff_);
  }

  if (IsBalanceEnabled())
  {
    ComputeBalance(*do_problem_, 1.0 / k_eff_);
    log.Log() << "Balance table uses k-eigenvalue normalization (production scaled by 1/k_eff)";
  }

  log.Log() << "Finished solver execution " << GetName();
}

double
PowerIterationKEigenSolver::VerifyWithPlainPowerIteration(
  const std::vector<std::pair<unsigned int, double>>& plain_wgs_settings)
{
  // The update uses the within-group settings of an unaccelerated iteration, then the
  // acceleration's are restored. The across-groupset settings are the same for both.
  auto accelerated_settings = do_problem_->PreserveTransportSolveSettings();
  for (std::size_t gsid = 0; gsid < plain_wgs_settings.size(); ++gsid)
    do_problem_->SetWGSSolveSettings(
      gsid, plain_wgs_settings[gsid].first, plain_wgs_settings[gsid].second);
  auto ags_solver = do_problem_->GetAGSSolver();
  OpenSnLogicalErrorIf(not ags_solver, GetName() + ": AGS solver not available.");

  // The accelerated iterate is in phi_new. If the check passes it is the result, so the state that
  // the update overwrites is saved: the scalar flux, the lagged angular fluxes, and the saved
  // angular fluxes.
  phi_old_local_ = phi_new_local_;
  const auto accelerated_phi = phi_new_local_;
  const auto accelerated_psi = do_problem_->GetPsiNewLocal();
  std::vector<std::pair<std::vector<double>, std::vector<double>>> accelerated_delayed_psi;
  accelerated_delayed_psi.reserve(groupsets_.size());
  for (const auto& groupset : groupsets_)
    if (groupset.angle_agg)
      accelerated_delayed_psi.emplace_back(
        groupset.angle_agg->GetOldDelayedAngularDOFsAsSTLVector(),
        groupset.angle_agg->GetNewDelayedAngularDOFsAsSTLVector());
    else
      accelerated_delayed_psi.emplace_back();
  const double production_old = ComputeFissionProduction(*do_problem_, phi_old_local_);
  const bool test_fission_source = fission_source_tolerance_ > 0.0;
  std::vector<double> fission_source_old;
  if (test_fission_source)
    fission_source_old = ComputeNormalizedCellFissionSources(*do_problem_, phi_old_local_);

  SetLBSFissionSource(phi_old_local_, false);
  do_problem_->ScaleQMoments(1.0 / k_eff_);
  ags_solver->Solve();
  accelerated_settings.Restore();

  const double production_new = ComputeFissionProduction(*do_problem_, phi_new_local_);
  const double k_new = k_eff_ * production_new / production_old;
  OpenSnLogicalErrorIf(not(k_new > 0.0) or not std::isfinite(k_new),
                       GetName() +
                         ": invalid k_eff in the verification update: " + std::to_string(k_new));
  const double k_change = std::fabs(k_new - k_eff_) / k_new;
  double fission_source_change = 0.0;
  if (test_fission_source)
    fission_source_change = ComputeFissionSourceRMSChange(
      fission_source_old, ComputeNormalizedCellFissionSources(*do_problem_, phi_new_local_));

  const double roundoff = ConvergenceRateEstimator::kRoundoffRelativeChange;
  const double k_limit = std::max(kVerificationFactor * std::max(k_tolerance_, 1.0e-12), roundoff);
  double excess = k_change / k_limit;
  if (test_fission_source)
    excess = std::max(excess,
                      fission_source_change /
                        std::max(kVerificationFactor * fission_source_tolerance_, roundoff));
  if (do_problem_->GetOptions().verbose_outer_iterations)
    log.Log() << no_wrap
              << "PI verification without acceleration, k_eff_change = " << std::scientific
              << std::setprecision(5) << k_change
              << ", fission_source_change = " << fission_source_change
              << (excess <= 1.0 ? ", passed" : ", failed");

  if (excess <= 1.0)
  {
    // The accelerated iterate is the result.
    phi_old_local_ = accelerated_phi;
    phi_new_local_ = accelerated_phi;
    do_problem_->GetPsiNewLocal() = accelerated_psi;
    for (std::size_t gsid = 0; gsid < groupsets_.size(); ++gsid)
      if (groupsets_[gsid].angle_agg)
      {
        groupsets_[gsid].angle_agg->SetOldDelayedAngularDOFsFromSTLVector(
          accelerated_delayed_psi[gsid].first);
        groupsets_[gsid].angle_agg->SetNewDelayedAngularDOFsFromSTLVector(
          accelerated_delayed_psi[gsid].second);
      }
  }
  else
  {
    // The updated iterate is the next one of the power iteration.
    phi_old_local_ = phi_new_local_;
    k_eff_ = k_new;
    F_prev_ = production_new;
  }
  return excess;
}

BalanceTable
PowerIterationKEigenSolver::ComputeBalanceTable() const
{
  return opensn::ComputeBalanceTable(*do_problem_, 1.0 / k_eff_);
}

void
PowerIterationKEigenSolver::SetLBSFissionSource(const std::vector<double>& input,
                                                const bool additive)
{
  if (not additive)
    do_problem_->ZeroQMoments();

  for (const auto& groupset : groupsets_)
  {
    active_set_source_function_(
      groupset, q_moments_local_, input, APPLY_AGS_FISSION_SOURCES | APPLY_WGS_FISSION_SOURCES);
  }
}

void
PowerIterationKEigenSolver::SetLBSScatterSource(const std::vector<double>& input,
                                                const bool additive,
                                                const bool suppress_wg_scat)
{
  if (not additive)
    do_problem_->ZeroQMoments();

  SourceFlags source_flags = APPLY_AGS_SCATTER_SOURCES | APPLY_WGS_SCATTER_SOURCES;
  if (suppress_wg_scat)
    source_flags |= SUPPRESS_WG_SCATTER;

  for (const auto& groupset : groupsets_)
  {
    active_set_source_function_(groupset, q_moments_local_, input, source_flags);
  }
}

bool
PowerIterationKEigenSolver::ReadRestartData()
{
  return do_problem_->ReadRestartData(
    [this](hid_t file_id)
    {
      bool success = true;
      if (H5Aexists(file_id, "keff") > 0)
        success &= H5ReadAttribute<double>(file_id, "keff", k_eff_);
      if (H5Aexists(file_id, "Fprev") > 0)
        success &= H5ReadAttribute<double>(file_id, "Fprev", F_prev_);
      return success;
    });
}

bool
PowerIterationKEigenSolver::WriteRestartData()
{
  return do_problem_->WriteRestartData(
    [this](hid_t file_id)
    {
      return H5CreateAttribute<double>(file_id, "keff", k_eff_) and
             H5CreateAttribute<double>(file_id, "Fprev", F_prev_);
    });
}

void
PowerIterationKEigenSolver::InitializeAndersonState()
{
  anderson_phi_indices_.clear();
  if (not anderson_all_moments_)
  {
    const auto& transport_views = do_problem_->GetCellTransportViews();
    const auto num_groups = do_problem_->GetNumGroups();
    for (const auto& cell : do_problem_->GetGrid()->GetLocalCells())
    {
      const auto& transport_view = transport_views[cell->local_id];
      for (int i = 0; i < transport_view.GetNumNodes(); ++i)
        for (unsigned int g = 0; g < num_groups; ++g)
          anderson_phi_indices_.push_back(transport_view.MapDOF(i, 0, g));
    }
  }
  // Scale the flux entries to unit root-mean-square, and weight k so that a relative change of k
  // counts as much as the same relative change of every flux entry.
  anderson_phi_scale_ = 1.0;
  anderson_k_reference_ = k_eff_;
  anderson_k_weight_ = 1.0;
  auto state = GatherAndersonState(false);
  if (mpi_comm.rank() == 0)
    state.pop_back();
  double local[2] = {0.0, static_cast<double>(state.size())};
  for (const double value : state)
    local[0] += value * value;
  double global[2] = {0.0, 0.0};
  mpi_comm.all_reduce(local, 2, global, mpi::op::sum<double>());
  OpenSnLogicalErrorIf(not(global[0] > 0.0) or not std::isfinite(global[0]),
                       GetName() + ": Anderson mixing requires a nonzero, finite flux.");
  anderson_phi_scale_ = 1.0 / std::sqrt(global[0] / global[1]);
  anderson_k_weight_ = std::sqrt(global[1]);
}

std::vector<double>
PowerIterationKEigenSolver::GatherAndersonState(const bool image)
{
  const auto& phi = image ? phi_new_local_ : phi_old_local_;
  const double production = ComputeFissionProduction(*do_problem_, phi);
  OpenSnLogicalErrorIf(not std::isfinite(production) or production <= 0.0,
                       GetName() +
                         ": Anderson mixing requires a positive, finite fission production.");
  const double scale = anderson_phi_scale_ / production;
  std::vector<double> state;
  if (anderson_all_moments_)
  {
    state.reserve(phi.size() + 1);
    for (const double value : phi)
      state.push_back(value * scale);
  }
  else
  {
    state.reserve(anderson_phi_indices_.size() + 1);
    for (const auto index : anderson_phi_indices_)
      state.push_back(phi[index] * scale);
  }
  if (anderson_lagged_psi_)
    for (const auto& groupset : groupsets_)
      if (groupset.angle_agg)
      {
        const auto psi = image ? groupset.angle_agg->GetNewDelayedAngularDOFsAsSTLVector()
                               : groupset.angle_agg->GetOldDelayedAngularDOFsAsSTLVector();
        for (const double value : psi)
          state.push_back(value * scale);
      }
  if (mpi_comm.rank() == 0)
    state.push_back(k_eff_ / anderson_k_reference_ * anderson_k_weight_);
  return state;
}

bool
PowerIterationKEigenSolver::CommitAndersonState(const std::vector<double>& state)
{
  double local_k = 0.0;
  if (mpi_comm.rank() == 0)
    local_k = state.back() / anderson_k_weight_ * anderson_k_reference_;
  double k = 0.0;
  mpi_comm.all_reduce(local_k, k, mpi::op::sum<double>());

  const double unscale =
    ComputeFissionProduction(*do_problem_, phi_new_local_) / anderson_phi_scale_;
  auto phi = phi_new_local_;
  std::vector<std::vector<double>> psis;
  std::size_t position = 0;
  if (anderson_all_moments_)
    for (double& value : phi)
      value = state[position++] * unscale;
  else
    for (const auto index : anderson_phi_indices_)
      phi[index] = state[position++] * unscale;
  if (anderson_lagged_psi_)
    for (const auto& groupset : groupsets_)
      if (groupset.angle_agg)
      {
        auto psi = groupset.angle_agg->GetNewDelayedAngularDOFsAsSTLVector();
        for (double& value : psi)
          value = state[position++] * unscale;
        psis.push_back(std::move(psi));
      }

  int local_bad =
    std::all_of(phi.begin(), phi.end(), [](double v) { return std::isfinite(v); }) ? 0 : 1;
  for (const auto& psi : psis)
    if (not std::all_of(psi.begin(), psi.end(), [](double v) { return std::isfinite(v); }))
      local_bad = 1;
  int bad = 0;
  mpi_comm.all_reduce(local_bad, bad, mpi::op::max<int>());
  const double production = ComputeFissionProduction(*do_problem_, phi);
  if (bad or not std::isfinite(production) or production <= 0.0 or not std::isfinite(k) or k <= 0.0)
    return false;

  phi_old_local_ = phi;
  phi_new_local_ = std::move(phi);
  k_eff_ = k;
  std::size_t p = 0;
  if (anderson_lagged_psi_)
    for (const auto& groupset : groupsets_)
      if (groupset.angle_agg)
      {
        groupset.angle_agg->SetOldDelayedAngularDOFsFromSTLVector(psis[p]);
        groupset.angle_agg->SetNewDelayedAngularDOFsFromSTLVector(psis[p]);
        ++p;
      }
  return true;
}

} // namespace opensn
