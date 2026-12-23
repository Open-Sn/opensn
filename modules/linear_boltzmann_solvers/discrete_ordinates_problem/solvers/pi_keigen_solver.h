// SPDX-FileCopyrightText: 2024 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#pragma once

#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/solvers/discrete_ordinates_solver.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/compute/discrete_ordinates_compute.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/iterative_methods/wgs_context.h"
#include <limits>
#include <span>
#include <utility>
#include <vector>

namespace opensn
{

class DiscreteOrdinatesProblem;
class DiscreteOrdinatesKEigenAcceleration;

class PowerIterationKEigenSolver : public DiscreteOrdinatesSolver
{
public:
  explicit PowerIterationKEigenSolver(const InputParameters& params);
  /// Return the current k-eigenvalue.
  double GetEigenvalue() const { return k_eff_; }
  /// Return the k-eigenvalue convergence tolerance.
  double GetKTolerance() const { return k_tolerance_; }
  /// Return the number of completed power iterations.
  unsigned int GetNumPowerIterations() const { return num_power_iterations_; }
  /// Return true if the last Execute() met its convergence criteria before max_iters.
  bool IsConverged() const { return converged_; }
  /// Return the fission-source tolerance. Zero means the fission-source test is disabled.
  double GetFissionSourceTolerance() const { return fission_source_tolerance_; }
  /// Return the flux tolerance of the CMFD flux test. Zero means the test is disabled.
  double GetFluxTolerance() const { return flux_tolerance_; }
  /**
   * Return the root-mean-square relative change of the normalized cell fission sources in the
   * last power iteration. Zero when the fission-source test is disabled.
   */
  double GetFissionSourceChange() const { return fission_source_change_; }
  /**
   * Return the convergence rate estimated in the last power iteration of Execute(), from the change
   * of the production-normalized flux. Without acceleration and with inner solves that converge in
   * every power iteration, it estimates the dominance ratio. The value is that of the last
   * Execute() that returned: an Execute() that throws, in validation or in the solve, does not
   * change it. NaN before the first Execute() returns, and when that Execute() measured no rate: a
   * rate needs two changes of the same iteration map, which an update that broke down first or a
   * failed check in the last iteration leaves out.
   */
  double GetConvergenceRate() const { return convergence_rate_; }
  /**
   * Return sweeps_per_update when it is set, otherwise 1. CMFD uses this value as the limit on the
   * within-group iterations of each groupset in each AGS pass.
   */
  unsigned int GetSweepsPerUpdate() const
  {
    return sweeps_per_update_ > 0 ? sweeps_per_update_ : 1;
  }
  /// Return true if sweeps_per_update was left at zero. SCDSA then keeps each groupset's settings.
  bool IsSweepsPerUpdateAutomatic() const { return sweeps_per_update_ == 0; }

  BalanceTable ComputeBalanceTable() const;

  /// Combines function calls to set fission source from a whole flux-moment vector.
  void SetLBSFissionSource(std::span<const double> input, bool additive);

  /// Combines function calls to set scattering source source from a whole flux-moment vector.
  void
  SetLBSScatterSource(std::span<const double> input, bool additive, bool suppress_wg_scat = false);

protected:
  void CheckRequirements(std::vector<std::string>& errors) const override;
  void InitializeSolver() override;
  void ExecuteSolver() override;

  const std::shared_ptr<DiscreteOrdinatesKEigenAcceleration> acceleration_;

  unsigned int max_iters_;
  double k_eff_;
  double k_tolerance_;
  double fission_source_tolerance_;
  /// Tolerance of the CMFD flux test. Zero disables it.
  double flux_tolerance_;
  double fission_source_change_ = 0.0;
  /// Transport sweeps between acceleration corrections. Zero selects the automatic choice.
  const unsigned int sweeps_per_update_;
  double F_prev_;
  bool reset_phi0_;
  unsigned int num_power_iterations_ = 0;
  bool converged_ = false;
  /// Rate of the last Execute() that returned. NaN before the first, or if it measured none.
  double convergence_rate_ = std::numeric_limits<double>::quiet_NaN();

  GroupsetBlockedVector& q_moments_local_;
  GroupsetBlockedVector& phi_old_local_;
  GroupsetBlockedVector& phi_new_local_;

  const std::vector<LBSGroupset>& groupsets_;
  SetSourceFunction active_set_source_function_;

private:
  /// Refreshes the problem objects the solver uses and removes fission from the WGS operators
  /// until the returned guard is destroyed.
  [[nodiscard]] ScopedRestore PrepareProblem();

  /// Whether the flux test applies: with an acceleration that runs sweeps_per_update (CMFD) and a
  /// positive flux_tol.
  bool TestsFlux() const;

  /**
   * After an accelerated iteration meets the convergence criteria, applies one power iteration
   * without acceleration, with as many sweeps as an accelerated update. Returns the largest of its
   * changes of k, the fission source and (with the CMFD flux test) the flux moments, each divided
   * by kVerificationFactor times its tolerance, so that a value above one means the accelerated
   * iterate is not yet a fixed point of the power iteration to the tolerances. If the check passes,
   * or if it is the `final_check`, after which the iteration stops whatever its result, restores
   * the accelerated iterate, its lagged and saved angular fluxes, and k, which are the result.
   * Otherwise keeps the updated iterate, from which the iteration continues. If the update gives a
   * k that is not positive and finite, restores the accelerated iterate and returns NaN. If the
   * update throws, restores the accelerated iterate and rethrows. While the update runs, the saved
   * state takes the memory of every flux moment, the lagged and saved angular fluxes, and the
   * outflow tallies. The limits use the configured tolerances, not those tightened after a failed
   * check. The value is a fixed-point test, not an error bound in either direction. Collective.
   */
  double VerifyWithPlainPowerIteration(bool final_check);

  /**
   * Limit on the change of the verification update, in units of the tolerances. A larger change of
   * k or of the fission source shows that the accelerated iterate is not a fixed point of the power
   * iteration to the tolerances. It does not bound the error of the iterate: a change of k can come
   * from a fission-source shape error while k is exact.
   */
  static constexpr double kVerificationFactor = 2.0;

  /// Old and new lagged angular fluxes of each groupset, indexed by groupset. A groupset without
  /// angle aggregation has empty vectors.
  using DelayedAngularFluxes = std::vector<std::pair<std::vector<double>, std::vector<double>>>;

  /// Returns a copy of the old and new lagged angular fluxes of every groupset.
  DelayedAngularFluxes GetDelayedAngularFluxes() const;

  /// Sets the old and new lagged angular fluxes of every groupset from a copy.
  void SetDelayedAngularFluxes(const DelayedAngularFluxes& fluxes);

  bool WriteRestartData();

  bool ReadRestartData();

public:
  static InputParameters GetInputParameters();

  static std::shared_ptr<PowerIterationKEigenSolver> Create(const ParameterBlock& params);
};

} // namespace opensn
