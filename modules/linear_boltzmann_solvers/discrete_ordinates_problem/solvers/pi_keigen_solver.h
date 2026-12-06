// SPDX-FileCopyrightText: 2024 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#pragma once

#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/solvers/discrete_ordinates_solver.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/compute/discrete_ordinates_compute.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/iterative_methods/wgs_context.h"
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
  /**
   * Return the root-mean-square relative change of the normalized cell fission sources in the
   * last power iteration. Zero when the fission-source test is disabled.
   */
  double GetFissionSourceChange() const { return fission_source_change_; }
  /**
   * Return the convergence rate estimated in the last power iteration of Execute(), from the change
   * of the production-normalized flux. Without acceleration and with inner solves that converge in
   * every power iteration, it estimates the dominance ratio.
   */
  double GetConvergenceRate() const { return convergence_rate_; }
  /**
   * Return sweeps_per_update when it is set, otherwise 4 with Anderson mixing and 1 without.
   * CMFD uses this value as the limit on the within-group iterations of each groupset in each AGS
   * pass, unless sweeps_per_update is not set and the deprecated CMFD option update_wgs_max_its is
   * given.
   */
  unsigned int GetSweepsPerUpdate() const
  {
    return sweeps_per_update_ > 0 ? sweeps_per_update_ : (anderson_depth_ > 0 ? 4 : 1);
  }
  /// Return true if sweeps_per_update was left to the automatic choice.
  bool IsSweepsPerUpdateAutomatic() const { return sweeps_per_update_ == 0; }

  BalanceTable ComputeBalanceTable() const;

  /// Combines function calls to set fission source.
  void SetLBSFissionSource(const std::vector<double>& input, bool additive);

  /// Combines function calls to set scattering source source.
  void SetLBSScatterSource(const std::vector<double>& input,
                           bool additive,
                           bool suppress_wg_scat = false);

protected:
  void CheckRequirements(std::vector<std::string>& errors) const override;
  void InitializeSolver() override;
  void ExecuteSolver() override;

  const std::shared_ptr<DiscreteOrdinatesKEigenAcceleration> acceleration_;

  unsigned int max_iters_;
  double k_eff_;
  double k_tolerance_;
  double fission_source_tolerance_;
  double fission_source_change_ = 0.0;
  /// Transport sweeps between acceleration corrections. Zero selects the automatic choice.
  const unsigned int sweeps_per_update_;
  const unsigned int anderson_depth_;
  /// Number of plain power iterations of each Execute() before Anderson mixing starts.
  const unsigned int anderson_start_;
  /// The Anderson state is the scalar flux, the lagged angular fluxes of every groupset, and k.
  /// The lagged angular fluxes must be part of it: without them mixing gains only for the first
  /// few iterations.
  const bool anderson_all_moments_ = false;
  const bool anderson_lagged_psi_ = true;
  /// Moment-0 entries of the flux vector.
  std::vector<std::size_t> anderson_phi_indices_;
  double anderson_phi_scale_ = 1.0;
  double anderson_k_reference_ = 1.0;
  double anderson_k_weight_ = 1.0;
  double F_prev_;
  bool reset_phi0_;
  unsigned int num_power_iterations_ = 0;
  bool converged_ = false;
  double convergence_rate_ = 0.0;

  std::vector<double>& q_moments_local_;
  std::vector<double>& phi_old_local_;
  std::vector<double>& phi_new_local_;

  const std::vector<LBSGroupset>& groupsets_;
  SetSourceFunction active_set_source_function_;

private:
  /// Refreshes the problem objects the solver uses and removes fission from the WGS operators
  /// until the returned guard is destroyed.
  [[nodiscard]] ScopedRestore PrepareProblem();

  /**
   * After an accelerated iteration meets the convergence criteria, applies one power iteration
   * without acceleration, with the within-group settings `plain_wgs_settings` (maximum iterations
   * and tolerance of each groupset). Returns the larger of its changes of k and of the fission
   * source, each divided by kVerificationFactor times its tolerance, so that a value above one
   * means the accelerated iterate is not yet a transport eigenpair to the tolerances. If the check
   * passes, restores the accelerated iterate, its lagged and saved angular fluxes, and k, which
   * are the result. Otherwise keeps the updated iterate, from which the iteration continues. The
   * saved state takes the memory of the scalar flux and of the lagged and saved angular fluxes
   * while the update runs. Collective.
   */
  double VerifyWithPlainPowerIteration(
    const std::vector<std::pair<unsigned int, double>>& plain_wgs_settings);

  /// Factor on the tolerances of the change of the verification update.
  static constexpr double kVerificationFactor = 100.0;

  bool WriteRestartData();

  /// Sets the entries and scaling of the Anderson state from the current iterate. Collective.
  void InitializeAndersonState();

  /**
   * Production-normalized Anderson state of the input iterate (phi_old, the lagged angular fluxes
   * read by the next sweep, and k) or of its image after a power iteration (phi_new). Collective.
   */
  std::vector<double> GatherAndersonState(bool image);

  /**
   * Writes a mixed Anderson state into phi_old, phi_new, the lagged angular fluxes and k, keeping
   * the fission-production amplitude of the image. Returns false and changes nothing if the state
   * is not finite or has a nonpositive production or k. Collective.
   */
  bool CommitAndersonState(const std::vector<double>& state);

  bool ReadRestartData();

public:
  static InputParameters GetInputParameters();

  static std::shared_ptr<PowerIterationKEigenSolver> Create(const ParameterBlock& params);
};

} // namespace opensn
