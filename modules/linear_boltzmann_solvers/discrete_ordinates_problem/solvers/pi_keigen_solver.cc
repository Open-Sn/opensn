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
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep/angle_aggregation/angle_aggregation.h"
#include "caliper/cali.h"
#include <algorithm>
#include <cmath>
#include <limits>
#include <iomanip>
#include <memory>
#include <sstream>
#include <utility>

namespace opensn
{
namespace
{

/// Default of the fission_source_tol parameter.
constexpr double FISSION_SOURCE_TOL_DEFAULT = 1.0e-6;
/// Default of the flux_tol parameter.
constexpr double FLUX_TOL_DEFAULT = 1.0e-6;

// AGS detects non-finite moments collectively, before a production or a CMFD operator
// can be computed. Only this numerical failure follows the invalid-eigenvalue rollback.
bool
TryTransportUpdate(AGSLinearSolver& solver)
{
  try
  {
    solver.Solve();
    return true;
  }
  catch (const AGSLinearSolver::NonFiniteFlux& error)
  {
    log.Log0Error() << error.what();
    return false;
  }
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
  params.AddOptionalParameter(
    "flux_tol",
    FLUX_TOL_DEFAULT,
    "Tolerance on the estimated error of the flux: the relative L2 change of all flux moments, "
    "each iterate divided by its total fission production, must be below flux_tol (1 - rho), with "
    "rho as for k_tol. It catches changes in groups and cells that do not fission, which k and the "
    "fission sources do not see. It is a global norm, dominated by the largest fluxes. Zero "
    "disables it.");
  constexpr auto max_finite = std::numeric_limits<double>::max();
  params.ConstrainParameterRange("k_tol", AllowableRangeLowHighLimit::New(-max_finite, max_finite));
  params.ConstrainParameterRange("fission_source_tol",
                                 AllowableRangeLowHighLimit::New(0.0, max_finite));
  params.ConstrainParameterRange("flux_tol", AllowableRangeLowHighLimit::New(0.0, max_finite));
  params.AddOptionalParameter(
    "sweeps_per_update",
    0,
    "Maximum number of within-group iterations of each groupset in each AGS pass of a power "
    "iteration with CMFD acceleration. An iteration is one sweep with classic Richardson "
    "iteration, and the PETSc methods make additional sweeps. Zero, the default, selects 1. "
    "Applies only with CMFD acceleration.");
  params.ConstrainParameterRange("sweeps_per_update", AllowableRangeLowLimit::New(0));
  params.AddOptionalParameter("reset_phi0",
                              true,
                              "If true, every Execute() starts from a flat flux of 1.0, unless it "
                              "resumes a restart. If false, it continues from the flux in the "
                              "problem.");
  params.ChangeExistingParamToOptional("max_ags_iterations",
                                       1,
                                       "Maximum number of across-groupset iterations per power "
                                       "iteration. Used only when the problem has more than one "
                                       "groupset.");
  return params;
}

std::shared_ptr<PowerIterationKEigenSolver>
PowerIterationKEigenSolver::Create(const ParameterBlock& params)
{
  return CreateObject<PowerIterationKEigenSolver>("PowerIterationKEigenSolver", params);
}

PowerIterationKEigenSolver::PowerIterationKEigenSolver(const InputParameters& params)
  : DiscreteOrdinatesSolver(params),
    acceleration_(
      params.GetSharedPtrParam<DiscreteOrdinatesKEigenAcceleration>("acceleration", false)),
    max_iters_(params.GetParamValue<unsigned int>("max_iters")),
    k_eff_(1.0),
    k_tolerance_(params.GetParamValue<double>("k_tol")),
    fission_source_tolerance_(params.GetParamValue<double>("fission_source_tol")),
    flux_tolerance_(params.GetParamValue<double>("flux_tol")),
    sweeps_per_update_(params.GetParamValue<unsigned int>("sweeps_per_update")),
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
  if (sweeps_per_update_ > 0 and (not acceleration_ or not acceleration_->UsesSweepsPerUpdate()))
    errors.emplace_back(GetName() + ": sweeps_per_update applies only with CMFD acceleration.");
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
  converged_.reset();
  CaliperPhaseScope cali_solve_phase("Solve", CaliperSolvePhaseDepth());
  CaliperRegionScope cali_pi("PI", CaliperPIScopeDepth());
  CALI_CXX_MARK_SCOPE("Initialize");

  log.Log() << "Initializing solver " << GetName();

  const auto scopes = PrepareProblem();
  const auto& options = do_problem_->GetOptions();
  // A restart supplies the flux and eigenvalue at the start of the next Execute().
  restart_pending_ = not options.restart.read_path.empty() and ReadRestartData();
  restart_solution_resets_ = do_problem_->GetNumSolutionResets();
}

void
PowerIterationKEigenSolver::ExecuteSolver()
{
  converged_.reset();
  do_problem_->RestoreAdjointSolutionOrientation();

  CaliperPhaseScope cali_solve_phase("Solve", CaliperSolvePhaseDepth());
  CaliperRegionScope cali_pi("PI", CaliperPIScopeDepth());

  log.Log() << "Starting solver execution " << GetName();

  const auto scopes = PrepareProblem();

  // This solver and its acceleration method change the within-group and across-groupset solve
  // settings of the problem. The guards restore them when this solve returns or throws.
  auto transport_settings = do_problem_->PreserveTransportSolveSettings();
  // By default each power iteration makes one pass over the groupsets. The fission source is lagged
  // anyway, so the power iteration converges the coupling between groupsets together with the
  // fission source.
  const auto sweep_buffers = PrepareSweepBuffers();
  const auto ags_settings = ApplyAGSSettings();
  unsigned int num_failed_verifications = 0;
  // Set when a verification fails although the tightened tolerances are already at round-off.
  bool verification_exhausted = false;
  // After a failed verification, the convergence tests use tolerances divided by this factor, so
  // that the next verification follows further convergence of the accelerated iteration.
  double tolerance_scale = 1.0;

  // Every solve starts from a flat flux by default. The flux of an earlier solve can lack the
  // fundamental mode of this one after a change of the problem, for example in energy groups that
  // no other group feeds. The iteration would then converge to the eigenvalue of another mode. A
  // reset of the problem's flux after the restart was read, such as SetAdjoint(), discards the
  // restart.
  const bool from_restart =
    restart_pending_ and do_problem_->GetNumSolutionResets() == restart_solution_resets_;
  restart_pending_ = false;
  bool flat_start = reset_phi0_ and not from_restart;
  if (flat_start)
    SetFlatFlux();
  // The first eigenvalue update is measured from the production of the starting flux with the
  // current cross sections. A flux without fission production cannot start the iteration.
  F_prev_ = ComputeFissionProduction(*do_problem_, phi_old_local_.ConstBlocks());
  if (not(F_prev_ > 0.0) or not std::isfinite(F_prev_))
  {
    flat_start = true;
    SetFlatFlux();
    F_prev_ = ComputeFissionProduction(*do_problem_, phi_old_local_.ConstBlocks());
  }
  // The eigenvalue that belongs to the starting flux: one for a flat flux, otherwise that of the
  // solve or restart that the flux comes from.
  k_eff_ = do_problem_->GetKEigenvalue();
  // A start whose fission source has one sign has a nonzero component along the fundamental mode
  // when its adjoint is positive. Plain power iteration is linear, so that component grows relative
  // to every other mode and the iteration cannot converge to a higher mode. The fundamental-mode
  // check at the end is therefore skipped for such a solve. The adjoint is positive when the
  // discretization preserves positivity. Discontinuous elements in optically thick cells do not,
  // and for them this is not a proof. The check is skipped for them too, because it would report
  // their fundamental mode, whose fission source has a part of the other sign, as a higher mode.
  const bool one_signed_start =
    ComputeMinoritySignFissionFraction(*do_problem_, phi_old_local_.ConstBlocks()) == 0.0;

  // The acceleration is built from the problem's current runtime objects for each Execute(), so a
  // problem setter between calls (e.g. SetXSMap) cannot leave it with stale operators.
  if (acceleration_)
  {
    CALI_CXX_MARK_SCOPE("Acceleration");
    acceleration_->Initialize(*this);
    acceleration_->PreExecute();
  }

  const auto& options = do_problem_->GetOptions();

  // A checkpoint used as a transient initial condition must have the same precursor
  // concentrations as the live solution. Recompute from this iterate before scaling by 1/k,
  // since a previous checkpoint or solve may already have populated the array.
  const auto update_precursors = [this, &options]()
  {
    if (options.use_precursors)
    {
      ComputePrecursors(*do_problem_);
      do_problem_->ScalePrecursors(1.0 / k_eff_);
    }
  };

  // The first change is measured from the eigenvalue that belongs to the starting flux.
  double k_eff_prev = k_eff_;
  double k_eff_change = 1.0;
  // A failed check that is not final makes the last changes those of a power iteration without
  // acceleration. The estimated errors divide by the rate of the accelerated iteration, so they
  // are not reported for these changes.
  bool changes_from_check = false;
  bool previous_k_change_converged = false;
  ConvergenceRateEstimator rate_estimator;
  double previous_rate = std::numeric_limits<double>::quiet_NaN();
  double earlier_rate = previous_rate;
  std::vector<double> phi_previous;
  DelayedAngularFluxes delayed_psi_previous;
  std::vector<double> outflows_previous;
  const bool test_fission_source = fission_source_tolerance_ > 0.0;
  std::vector<double> fission_source_previous;
  if (test_fission_source)
    fission_source_previous =
      ComputeNormalizedCellFissionSources(*do_problem_, phi_old_local_.ConstBlocks());
  fission_source_change_ = 0.0;

  // Start power iterations
  unsigned int nit = 0;
  num_power_iterations_ = 0;
  bool converged = false;
  bool broke_down = false;
  // Set when an invalid update discarded the stored angular flux, which then has no boundary inflow
  // of a completed solve to record.
  bool angular_flux_discarded = false;
  CALI_CXX_MARK_LOOP_BEGIN(pi_iteration, "PIIteration");
  while (nit < max_iters_)
  {
    CALI_CXX_MARK_LOOP_ITERATION(pi_iteration, nit);

    OpenSnLogicalErrorIf(k_eff_ <= 0.0 or not std::isfinite(k_eff_),
                         GetName() + ": invalid k_eff encountered: " + std::to_string(k_eff_));

    // The iterate at the start of this power iteration, for the convergence-rate estimate. It and
    // the lagged angular fluxes that the sweeps read are also the state that an invalid update
    // restores.
    const auto phi_old = std::as_const(phi_old_local_).Data();
    phi_previous.assign(phi_old.begin(), phi_old.end());
    delayed_psi_previous = GetDelayedAngularFluxes();
    outflows_previous = do_problem_->GetOutflowBank().ReadOutflowData();
    const double production_previous = ComputeFissionProduction(*do_problem_, phi_previous);

    auto ags_solver = do_problem_->GetAGSSolver();
    OpenSnLogicalErrorIf(not ags_solver, GetName() + ": AGS solver not available.");
    const bool transport_valid = [&]
    {
      const auto fission_source =
        do_problem_->BeginPIFissionSource(std::as_const(phi_old_local_).Data(), 1.0 / k_eff_);
      if (acceleration_)
      {
        CALI_CXX_MARK_SCOPE("Acceleration");
        acceleration_->PrePowerIteration();
        do_problem_->CheckPIFissionSource();
      }
      return TryTransportUpdate(*ags_solver);
    }();
    if (not transport_valid)
      k_eff_ = std::numeric_limits<double>::quiet_NaN();
    else if (acceleration_)
    {
      CALI_CXX_MARK_SCOPE("Acceleration");
      k_eff_ = acceleration_->PostPowerIteration();
    }
    // Recompute k-eigenvalue
    else
    {
      const auto F_new = ComputeFissionProduction(*do_problem_, phi_new_local_.ConstBlocks());
      OpenSnLogicalErrorIf(
        F_prev_ == 0.0, GetName() + ": previous fission production is zero. Cannot update k_eff.");
      k_eff_ = F_new / F_prev_ * k_eff_;
      F_prev_ = F_new;
    }

    // An update whose k is not positive and finite, for example one whose fission production is not
    // positive, cannot continue the power iteration. The iteration stops without converging and
    // keeps the iterate, the lagged angular fluxes, the outflow tallies and k of the previous power
    // iteration. The stored angular flux was overwritten by the rejected update, and keeping a copy
    // of the previous one would double its memory, so it is set to zero, which means that none is
    // stored. It gets no boundary inflow record, so the surface angular flux writer refuses it, and
    // a transient started from this state rebuilds it from the scalar flux. k is a global value, so
    // every rank stops here.
    if (not(k_eff_ > 0.0) or not std::isfinite(k_eff_))
    {
      log.Log0Error() << no_wrap << GetName() << ": power iteration " << nit + 1
                      << " gave the invalid k-eigenvalue " << k_eff_
                      << ". The power iteration stops without converging and keeps the iterate of "
                         "the previous power iteration, with k = "
                      << k_eff_prev << ".";
      phi_old_local_.Assign(phi_previous);
      phi_new_local_.Assign(phi_previous);
      SetDelayedAngularFluxes(delayed_psi_previous);
      do_problem_->GetOutflowBank().OverwriteOutflowData(outflows_previous);
      k_eff_ = k_eff_prev;
      F_prev_ = production_previous;
      do_problem_->ZeroPsi();
      broke_down = true;
      angular_flux_discarded = true;
      break;
    }

    // Check convergence, bookkeeping
    k_eff_change = std::fabs(k_eff_ - k_eff_prev) / k_eff_;
    changes_from_check = false;
    k_eff_prev = k_eff_;
    nit += 1;
    num_power_iterations_ = nit;

    // The k error of a power iteration converging at rate rho is about its change / (1 - rho), so
    // the change is compared with k_tol (1 - rho). The rate is estimated from the change of the
    // production-normalized flux, which is smoother than the k sequence. The change must pass in
    // two consecutive iterations: a single small change also occurs where a non-monotone k sequence
    // turns around (accelerated iterations can overshoot), which is not convergence.
    earlier_rate = previous_rate;
    previous_rate = rate_estimator.HasRate() ? rate_estimator.GetRate()
                                             : std::numeric_limits<double>::quiet_NaN();
    rate_estimator.Update(
      NormalizedFluxChange(phi_previous,
                           production_previous,
                           std::as_const(phi_new_local_).Data(),
                           ComputeFissionProduction(*do_problem_, phi_new_local_.ConstBlocks())));
    const bool k_change_converged =
      rate_estimator.Passes(k_eff_change, std::max(k_tolerance_, 1.0e-12) / tolerance_scale);
    // The k-eigenvalue can settle before the flux shape: in a large, loosely coupled core a
    // shape error can leave k nearly unchanged. The fission-source test checks the shape directly.
    bool fission_source_converged = true;
    if (test_fission_source)
    {
      auto fission_source =
        ComputeNormalizedCellFissionSources(*do_problem_, phi_new_local_.ConstBlocks());
      fission_source_change_ =
        ComputeFissionSourceRMSChange(fission_source_previous, fission_source);
      fission_source_previous = std::move(fission_source);
      fission_source_converged =
        rate_estimator.Passes(fission_source_change_, fission_source_tolerance_ / tolerance_scale);
    }
    // Neither k nor the cell fission sources see the flux of groups and cells that do not fission.
    // That flux can still change after both have settled, for example when one power iteration does
    // not converge the scattering between groups. The flux test checks the full
    // production-normalized iterate, whose change the rate estimator already holds.
    const bool test_flux = flux_tolerance_ > 0.0;
    const bool flux_converged =
      not test_flux or rate_estimator.Converged(flux_tolerance_ / tolerance_scale);
    converged = flux_converged and k_change_converged and previous_k_change_converged and
                fission_source_converged and
                (not acceleration_ or acceleration_->AllowsPowerIterationConvergence());
    previous_k_change_converged = k_change_converged;

    // An accelerated iteration can meet the criteria at a state that is not a fixed point of the
    // power iteration to the tolerances: its k can come from the acceleration and stop changing
    // first, or it can stop at a fixed point of the acceleration only. One power iteration without
    // acceleration tests this: it must change k, the fission source and the normalized
    // flux moments by at most kVerificationFactor times their tolerances
    // (see VerifyWithPlainPowerIteration). This tests a fixed point, without bounding the error.
    // A large change of k can come from a shape error while k is exact, and an error component
    // whose eigenvalue lambda in the error propagation operator is near one, such as a shape error
    // at a dominance ratio near one, changes by only about (1 - lambda) times its size, so a large
    // error can pass. After a failed check the iteration continues from its result, which is a
    // valid power iterate, with its convergence tolerances divided by the excess of the change over
    // its limit. That factor is the policy of the test: the accelerated convergence test passed at
    // tolerances that the plain update exceeded by that factor. If a check fails while the
    // tightened tolerances are already at round-off, no further convergence of the accelerated
    // iteration can be measured: its fixed point is not a fixed point of the power iteration to the
    // tolerances, and it stops. The check is a power iteration and counts as one, so an iteration
    // that converges at max_iters stops unverified, without converging.
    double verification_excess = 0.0;
    bool final_verification = false;
    if (converged and acceleration_ and nit >= max_iters_)
      converged = false;
    else if (converged and acceleration_)
    {
      // Tolerances at round-off cannot be tightened further, so a failure of this check ends the
      // solve.
      const double roundoff = ConvergenceRateEstimator::kRoundoffRelativeChange;
      final_verification =
        std::max(k_tolerance_, 1.0e-12) / tolerance_scale <= roundoff and
        (not test_fission_source or fission_source_tolerance_ / tolerance_scale <= roundoff) and
        (not test_flux or flux_tolerance_ / tolerance_scale <= roundoff);
      verification_excess = VerifyWithPlainPowerIteration(final_verification);
      // The plain update gave an invalid k: the iteration stops, as for an invalid accelerated
      // update, and keeps the accelerated iterate, which the check restored. Like that update, it
      // is not counted as a completed power iteration.
      if (std::isnan(verification_excess))
      {
        converged = false;
        broke_down = true;
        break;
      }
      nit += 1;
      num_power_iterations_ = nit;
    }
    const bool verification_failed = verification_excess > 1.0;
    if (verification_failed)
    {
      converged = false;
      previous_k_change_converged = false;
      ++num_failed_verifications;
      verification_exhausted = final_verification;
      tolerance_scale *= verification_excess;
      // A check that is not final continues from its result, so the reported changes become those
      // of the check, from the accelerated iterate in k_eff_prev and fission_source_previous. The
      // rate estimate and the acceleration's convergence gate measure the changes of one iteration
      // map, and the update of the check is not one of the accelerated map, so both start again.
      if (not final_verification)
      {
        k_eff_change = std::fabs(k_eff_ - k_eff_prev) / k_eff_;
        changes_from_check = true;
        rate_estimator = ConvergenceRateEstimator();
        acceleration_->ResetConvergenceHistory();
      }
      k_eff_prev = k_eff_;
      if (test_fission_source)
      {
        auto fission_source =
          ComputeNormalizedCellFissionSources(*do_problem_, phi_old_local_.ConstBlocks());
        if (not final_verification)
          fission_source_change_ =
            ComputeFissionSourceRMSChange(fission_source_previous, fission_source);
        fission_source_previous = std::move(fission_source);
      }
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
      std::ostringstream iter_info;
      iter_info << FormatKEigenOuterIteration(
        "PI",
        nit,
        k_eff_,
        k_eff_change,
        (k_eff_ - 1.0) / k_eff_ * 1.0e5,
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
    {
      update_precursors();
      WriteRestartData();
    }

    if (converged or verification_exhausted)
      break;
  } // for k iterations
  CALI_CXX_MARK_LOOP_END(pi_iteration);
  // A rate needs two changes of the same iteration map. Without them, for example after an
  // update that broke down first or a failed check in the last iteration, none is reported. The
  // rate is published only when this Execute() returns, so one that throws leaves the rate of the
  // last Execute() that returned.
  const double convergence_rate =
    rate_estimator.HasRate() ? rate_estimator.GetRate() : std::numeric_limits<double>::quiet_NaN();

  // Restore here so that a failure propagates; the guard only logs one during unwinding.
  transport_settings.Restore();
  update_precursors();

  if (not converged and num_failed_verifications > 0)
    log.Log0Warning() << GetName() << ": the accelerated iteration met the convergence criteria "
                      << num_failed_verifications
                      << " time(s), but one power iteration without acceleration changed k_eff or "
                         "the source or flux shape by more than "
                      << kVerificationFactor << " times their tolerances each time"
                      << (verification_exhausted ? ", also at tolerances tightened to round-off"
                                                 : "")
                      << ". The solution is not a fixed point of the power iteration to the "
                         "tolerances.";
  // An invalid update and a verification that stagnated are failures, not the iteration limit. An
  // accelerated power iteration, or one that starts from a fission source of both signs, can also
  // converge to a higher mode, whose fission source changes sign. Plain power iteration from a
  // one-signed start cannot, so it is not checked: the check would only reject fundamental modes
  // whose discretization, such as discontinuous elements in optically thick cells, gives part of
  // the fission source the opposite sign.
  IterationStatus final_status = (broke_down or verification_exhausted)
                                   ? IterationStatus::FAILED
                                   : IterationStatusFromSolve(converged, true);
  const bool fundamental_mode_proven = acceleration_ == nullptr and one_signed_start;
  if (converged and not fundamental_mode_proven and
      not CheckFundamentalMode(phi_new_local_.ConstBlocks()))
  {
    converged = false;
    final_status = IterationStatus::FAILED;
  }
  // The flux of an earlier solve or a restart can have almost no component along the fundamental
  // mode. The iteration then meets its tolerances on another mode before that component has grown.
  // An acceleration can also remove that component. If groups form sets that do not supply each
  // other, the coarse solution has flux only in the set with the largest coarse eigenvalue, which
  // need not be the set with the largest transport eigenvalue in the first iterations. The check
  // warns if the solution does not rule this out. It neglects leakage and cannot show that k is
  // wrong, so it never changes the status of the solve. The check of the fundamental mode above
  // alone decides whether a solution with a negative fission source is reported as converged.
  const bool flat_power_iteration = acceleration_ == nullptr and flat_start;
  const bool warned = converged and not flat_power_iteration and
                      CheckLargestEigenvalue(phi_new_local_.ConstBlocks(), k_eff_);
  converged_ = converged;
  do_problem_->SetKEigenvalue(k_eff_);

  // If restarts are enabled, always write a restart dump upon convergence or
  // when we reach the iteration limit
  if (options.restart.writes_enabled)
    WriteRestartData();

  if (not angular_flux_discarded)
    do_problem_->RecordBoundaryInflow();

  // The projected neutron balance is a second test. It also covers an unaccelerated power
  // iteration from a flat flux, which the check above leaves out. Such an iteration can meet its
  // tolerances before a slowly growing mode appears if it does not converge the scattering between
  // groupsets. One warning that k may not be the largest eigenvalue is enough, so the test runs
  // only if the check above did not warn.
  if (converged and not warned)
  {
    // A dim region filling in during geometric decay can look supercritical if isolated.
    // Compare the last three estimates of the remaining-error multiplier 1/(1-rho).
    // A short history gives no evidence of steady decay. The global rates are
    // retained only for this Execute and have no influence on iteration.
    const double tolerance = 1.e-3 * (1.0 - convergence_rate);
    const bool steady_decay = convergence_rate < 1.0 and
                              std::abs(previous_rate - convergence_rate) <= tolerance and
                              std::abs(earlier_rate - convergence_rate) <= tolerance;
    ObserveKEigenvalue(/*nonlinear=*/false,
                       acceleration_ ? nullptr : &phi_previous,
                       steady_decay,
                       flat_power_iteration);
  }

  // The adjoint is solved by sweeping the forward directions; map it to the physical adjoint
  // after the final restart dump so that restart data holds the iterate.
  if (options.adjoint)
    do_problem_->ReorientAdjointSolution();

  // Print summary
  const auto total_num_sweeps = GetNumSweeps();

  log.Log() << no_wrap
            << FormatKEigenFinalSummary("PI",
                                        k_eff_,
                                        // No change is measured before a completed update, and
                                        // a negative value omits it.
                                        num_power_iterations_ > 0 ? k_eff_change : -1.0,
                                        total_num_sweeps,
                                        "sweeps",
                                        final_status);
  // The error of an iteration converging at rate rho is about its last change / (1 - rho). Without
  // acceleration and with inner solves that converge in every power iteration, the rate is the
  // dominance ratio.
  {
    std::ostringstream rate_info;
    rate_info << "PI convergence rate = ";
    if (std::isnan(convergence_rate))
      rate_info << "unavailable";
    else
      rate_info << std::setprecision(6) << convergence_rate;
    if (convergence_rate < 1.0 and not changes_from_check)
    {
      rate_info << std::scientific << std::setprecision(2)
                << ", estimated k_eff error = " << k_eff_change / (1.0 - convergence_rate);
      if (test_fission_source)
        rate_info << ", estimated fission source error = "
                  << fission_source_change_ / (1.0 - convergence_rate);
    }
    log.Log() << no_wrap << rate_info.str();
  }

  if (IsBalanceEnabled())
  {
    ComputeBalance(*do_problem_, 1.0 / k_eff_);
    log.Log() << "Balance table uses k-eigenvalue normalization (production scaled by 1/k_eff)";
  }

  convergence_rate_ = convergence_rate;
  log.Log() << "Finished solver execution " << GetName();
}

PowerIterationKEigenSolver::DelayedAngularFluxes
PowerIterationKEigenSolver::GetDelayedAngularFluxes() const
{
  DelayedAngularFluxes fluxes(groupsets_.size());
  for (std::size_t gsid = 0; gsid < groupsets_.size(); ++gsid)
    if (groupsets_[gsid].angle_agg)
      fluxes[gsid] = {groupsets_[gsid].angle_agg->GetOldDelayedAngularDOFsAsSTLVector(),
                      groupsets_[gsid].angle_agg->GetNewDelayedAngularDOFsAsSTLVector()};
  return fluxes;
}

void
PowerIterationKEigenSolver::SetDelayedAngularFluxes(const DelayedAngularFluxes& fluxes)
{
  for (std::size_t gsid = 0; gsid < groupsets_.size(); ++gsid)
    if (groupsets_[gsid].angle_agg)
    {
      groupsets_[gsid].angle_agg->SetOldDelayedAngularDOFsFromSTLVector(fluxes[gsid].first);
      groupsets_[gsid].angle_agg->SetNewDelayedAngularDOFsFromSTLVector(fluxes[gsid].second);
    }
}

double
PowerIterationKEigenSolver::VerifyWithPlainPowerIteration(const bool final_check)
{
  // The update sweeps as much as an accelerated one: sweeps_per_update within-group iterations of
  // each groupset at the acceleration's tolerance. The acceleration may run the last of them itself
  // and leave one fewer to the transport pass, or use the deprecated CMFD setting, so the larger of
  // the two is used. The settings are restored afterwards.
  auto accelerated_settings = do_problem_->PreserveTransportSolveSettings();
  for (std::size_t gsid = 0; gsid < groupsets_.size(); ++gsid)
    do_problem_->SetWGSSolveSettings(
      gsid,
      std::max(groupsets_[gsid].max_iterations, GetSweepsPerUpdate()),
      groupsets_[gsid].residual_tolerance);
  auto ags_solver = do_problem_->GetAGSSolver();
  OpenSnLogicalErrorIf(not ags_solver, GetName() + ": AGS solver not available.");

  // The accelerated iterate is in phi_new. If the check passes it is the result, so the state that
  // the update overwrites is saved: the scalar flux, the lagged angular fluxes, the saved angular
  // fluxes, and the outflow tallies that leakage and balance read.
  phi_old_local_.Assign(std::as_const(phi_new_local_).Data());
  const auto phi_new_data = std::as_const(phi_new_local_).Data();
  std::vector<double> accelerated_phi, accelerated_outflows;
  auto& psi = do_problem_->GetPsiNewLocal();
  std::vector<std::vector<double>> accelerated_psi;
  std::vector<bool> accelerated_psi_allocated;
  DelayedAngularFluxes accelerated_delayed_psi;
  accelerated_phi.assign(phi_new_data.begin(), phi_new_data.end());
  accelerated_psi.resize(psi.GetNumGroupsets());
  accelerated_psi_allocated.resize(psi.GetNumGroupsets());
  for (std::size_t gsid = 0; gsid < psi.GetNumGroupsets(); ++gsid)
  {
    accelerated_psi_allocated[gsid] = psi.IsAllocated(gsid);
    accelerated_psi[gsid] = psi.GetNodalVector(gsid);
  }
  accelerated_delayed_psi = GetDelayedAngularFluxes();
  accelerated_outflows = do_problem_->GetOutflowBank().ReadOutflowData();
  const auto restore_accelerated_state = [&]
  {
    phi_old_local_.Assign(accelerated_phi);
    phi_new_local_.Assign(accelerated_phi);
    for (std::size_t gsid = 0; gsid < accelerated_psi.size(); ++gsid)
      if (accelerated_psi_allocated[gsid])
        psi.SetNodalVector(gsid, accelerated_psi[gsid]);
      else
        psi.Release(gsid);
    SetDelayedAngularFluxes(accelerated_delayed_psi);
    do_problem_->GetOutflowBank().OverwriteOutflowData(accelerated_outflows);
  };
  const double production_old =
    ComputeFissionProduction(*do_problem_, phi_old_local_.ConstBlocks());
  const bool test_fission_source = fission_source_tolerance_ > 0.0;
  std::vector<double> fission_source_old;
  if (test_fission_source)
    fission_source_old =
      ComputeNormalizedCellFissionSources(*do_problem_, phi_old_local_.ConstBlocks());

  // A sweep that throws leaves the problem with the accelerated iterate, which a caller that
  // catches the exception reads.
  bool transport_valid;
  try
  {
    SetLBSFissionSource(std::as_const(phi_old_local_).Data(), false);
    do_problem_->ScaleQMoments(1.0 / k_eff_);
    transport_valid = TryTransportUpdate(*ags_solver);
  }
  catch (...)
  {
    try
    {
      restore_accelerated_state();
    }
    catch (...) // NOLINT(bugprone-empty-catch)
    {
      // Preserve the transport exception if restoring another part of the state fails.
    }
    throw;
  }
  if (not transport_valid)
  {
    restore_accelerated_state();
    return std::numeric_limits<double>::quiet_NaN();
  }
  accelerated_settings.Restore();

  const double production_new =
    ComputeFissionProduction(*do_problem_, phi_new_local_.ConstBlocks());
  const double k_new = k_eff_ * (production_new / production_old);
  const bool k_new_valid = k_new > 0.0 and std::isfinite(k_new);
  if (not k_new_valid)
    log.Log0Error() << no_wrap << GetName()
                    << ": the power iteration without acceleration that checks the converged "
                       "iterate gave the invalid k-eigenvalue "
                    << k_new
                    << ". The power iteration stops without converging and keeps the accelerated "
                       "iterate.";
  const double k_change = std::fabs(k_new - k_eff_) / k_new;
  // The normalization requires a positive production, so an invalid update, whose excess is NaN
  // anyway, skips it.
  double fission_source_change = 0.0;
  if (test_fission_source and k_new_valid)
    fission_source_change = ComputeFissionSourceRMSChange(
      fission_source_old,
      ComputeNormalizedCellFissionSources(*do_problem_, phi_new_local_.ConstBlocks()));

  const double roundoff = ConvergenceRateEstimator::kRoundoffRelativeChange;
  const double k_limit = std::max(kVerificationFactor * std::max(k_tolerance_, 1.0e-12), roundoff);
  double excess = k_change / k_limit;
  if (test_fission_source)
    excess = std::max(excess,
                      fission_source_change /
                        std::max(kVerificationFactor * fission_source_tolerance_, roundoff));
  const bool test_flux = flux_tolerance_ > 0.0;
  double flux_change = 0.0;
  if (test_flux and k_new_valid)
  {
    flux_change = NormalizedFluxChange(
      accelerated_phi, production_old, std::as_const(phi_new_local_).Data(), production_new);
    excess =
      std::isfinite(flux_change)
        ? std::max(excess, flux_change / std::max(kVerificationFactor * flux_tolerance_, roundoff))
        : std::numeric_limits<double>::infinity();
  }
  if (not k_new_valid)
    excess = std::numeric_limits<double>::quiet_NaN();
  else if (do_problem_->GetOptions().verbose_outer_iterations)
  {
    std::ostringstream message;
    message << "PI verification without acceleration, k_eff_change = " << std::scientific
            << std::setprecision(5) << k_change
            << ", fission_source_change = " << fission_source_change;
    if (test_flux)
      message << ", flux_change = " << flux_change;
    log.Log() << no_wrap << message.str() << (excess <= 1.0 ? ", passed" : ", failed");
  }

  if (not k_new_valid or excess <= 1.0 or final_check)
  {
    // The accelerated iterate is the result, or, after an invalid update, the last valid iterate,
    // or, after a final check that failed, the fixed point the accelerated iteration reached.
    restore_accelerated_state();
  }
  else
  {
    // The updated iterate is the next one of the power iteration.
    phi_old_local_.Assign(std::as_const(phi_new_local_).Data());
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
PowerIterationKEigenSolver::SetLBSFissionSource(std::span<const double> input, const bool additive)
{
  if (not additive)
    do_problem_->ZeroQMoments();

  const GroupsetBlockedSpan<const double> phi(input, do_problem_->GetFluxMomentLayout());
  for (const auto& groupset : groupsets_)
  {
    active_set_source_function_(groupset,
                                q_moments_local_.Blocks(),
                                phi,
                                APPLY_AGS_FISSION_SOURCES | APPLY_WGS_FISSION_SOURCES);
  }
}

void
PowerIterationKEigenSolver::SetLBSScatterSource(std::span<const double> input,
                                                const bool additive,
                                                const bool suppress_wg_scat)
{
  if (not additive)
    do_problem_->ZeroQMoments();

  SourceFlags source_flags = APPLY_AGS_SCATTER_SOURCES | APPLY_WGS_SCATTER_SOURCES;
  if (suppress_wg_scat)
    source_flags |= SUPPRESS_WG_SCATTER;

  const GroupsetBlockedSpan<const double> phi(input, do_problem_->GetFluxMomentLayout());
  for (const auto& groupset : groupsets_)
  {
    active_set_source_function_(groupset, q_moments_local_.Blocks(), phi, source_flags);
  }
}

bool
PowerIterationKEigenSolver::ReadRestartData()
{
  k_eff_ = 1.0;
  const bool success = do_problem_->ReadRestartData(
    [this](hid_t file_id)
    {
      bool success = true;
      if (H5Aexists(file_id, "keff") > 0)
      {
        success &= H5ReadAttribute<double>(file_id, "keff", k_eff_);
        OpenSnInvalidArgumentIf(success and (not std::isfinite(k_eff_) or k_eff_ <= 0.0),
                                GetName() + ": the restart eigenvalue keff = " +
                                  std::to_string(k_eff_) + " is not finite and positive.");
      }
      if (H5Aexists(file_id, "Fprev") > 0)
        success &= H5ReadAttribute<double>(file_id, "Fprev", F_prev_);
      return success;
    });
  if (success)
    do_problem_->SetKEigenvalue(k_eff_);
  return success;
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

} // namespace opensn
