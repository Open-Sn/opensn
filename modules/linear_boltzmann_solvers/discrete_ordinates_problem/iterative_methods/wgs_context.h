// SPDX-FileCopyrightText: 2024 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#pragma once

#include "framework/math/linear_solver/linear_solver_context.h"
#include "modules/linear_boltzmann_solvers/lbs_problem/iterative_methods/iteration_logging.h"
#include "modules/linear_boltzmann_solvers/lbs_problem/source_functions/source_flags.h"
#include "modules/linear_boltzmann_solvers/lbs_problem/groupset_blocked_vector.h"
#include <span>
#include <vector>
#include <functional>
#include <memory>
#include <optional>
#include <utility>
#include <petscksp.h>

namespace opensn
{

class LBSGroupset;
class DiscreteOrdinatesProblem;

/**
 * Runs a restore function once: on Restore(), or else when destroyed. Returned by the operations
 * that change problem-owned solver settings temporarily, e.g. WGSContext::OverrideSourceScopes()
 * and DiscreteOrdinatesProblem::PreserveTransportSolveSettings().
 *
 * The destructor must not throw, since it also runs during stack unwinding, so it logs a failed
 * restore instead. Call Restore() on the normal path when a failure must propagate.
 */
class ScopedRestore
{
public:
  explicit ScopedRestore(std::function<void()> restore) : restore_(std::move(restore)) {}
  ScopedRestore(ScopedRestore&& other) noexcept : restore_(std::exchange(other.restore_, nullptr))
  {
  }
  ScopedRestore& operator=(ScopedRestore&&) = delete;
  ScopedRestore(const ScopedRestore&) = delete;
  ScopedRestore& operator=(const ScopedRestore&) = delete;
  ~ScopedRestore();

  /// Runs the restore function now, if it has not run; errors propagate.
  void Restore()
  {
    if (auto restore = std::exchange(restore_, nullptr))
      restore();
  }

private:
  std::function<void()> restore_;
};

struct WGSContext : public LinearSystemContext
{
  WGSContext(DiscreteOrdinatesProblem& do_problem,
             LBSGroupset& groupset,
             const SetSourceFunction& set_source_function,
             SourceFlags lhs_scope,
             SourceFlags rhs_scope,
             bool log_info);

  virtual void PreSetupCallback() {};

  virtual void SetPreconditioner(KSP& solver) {};

  virtual void PostSetupCallback() {};

  virtual void PreSolveCallback() {};

  int MatrixAction(Mat& matrix, Vec& action_vector, Vec& action) override;

  /**
   * Compute the transport part of the operator action, DL^-1 M S v, entirely on the GPU when the
   * Krylov vectors live in device memory and the GPU builds the built-in source. The flux part of
   * `v` feeds the source kernel directly, the sweep keeps its flux on the device, and supported
   * delayed banks exchange their entries directly with the vector tail.
   *
   * \param action_vector Krylov vector `v`.
   * \param action Destination for the transport part of the action.
   * \return True if computed. False, changing nothing, when that path does not apply.
   */
  bool DeviceTransportAction(Vec action_vector, Vec action);

  /**
   * Sweep into the moment block of out. Stage unsupported delayed angular entries.
   *
   * \param scope Source terms of the sweep, whose source moments are already assembled.
   * \param out Device vector for the flux block and the new delayed angular unknowns.
   */
  void SweepToDeviceVec(SourceFlags scope, Vec out);

  /**
   * Whether a sweep may keep its destination flux on the device. With deterministic sweeps the
   * host rebuilds the flux from the angular flux after each sweep, so the device flux, which is
   * summed in arrival order, is not the result.
   */
  bool KeepsSweepFluxOnDevice() const;

  virtual std::pair<int64_t, int64_t> GetSystemSize() = 0;

  /**
   * This operation applies the inverse of the transform operator in the form Ay = x where the the
   * vector x's underlying implementing is always LBS's q_moments_local vextor.
   */
  virtual void ApplyInverseTransportOperator(SourceFlags scope) = 0;

  /**
   * Assemble the source and apply the transport sweep. Collective.
   *
   * \param scope Source terms to assemble.
   * \param require_host_moments Whether to make the resulting source moments current on the host.
   * \param rhs_time_term Whether to include the right-hand-side time term, or empty to keep the
   *        current setting.
   * \param zero_base Whether to start with a zero source base.
   * \param fission_scale Optional multiplier for fission production.
   */
  virtual void AssembleAndSweep(SourceFlags scope,
                                bool require_host_moments = false,
                                std::optional<bool> rhs_time_term = std::nullopt,
                                bool zero_base = false,
                                std::optional<double> fission_scale = std::nullopt) = 0;

  virtual void PostSolveCallback() {};

  /**
   * Whether PostSolveCallback recomputes the groupset's scalar flux, so that a solver need not
   * copy its solution into phi_new.
   */
  virtual bool RebuildsFluxAfterSolve() const { return false; }

  /**
   * Redirects the groupset's block of the source moments to a scratch block of this context until
   * the returned guard is destroyed, so that sources built under the guard leave the problem's
   * source moments unchanged. The scratch block is the start of the scratch buffer of
   * GetSourceScratch. It starts as a copy of the owned block, or as zero with `zero`. The buffer
   * grows if it is shorter than the block, but never shrinks. Install the guard outside threaded
   * regions.
   */
  [[nodiscard]] GroupsetBlockedVector::ScopedBlockOverride RedirectSourceMoments(bool zero);

  /**
   * Installs in `guard` the redirect that RedirectSourceMoments(zero) returns, for a caller that
   * installs it in a scope that ends before the guard's.
   */
  void RedirectSourceMoments(bool zero,
                             std::optional<GroupsetBlockedVector::ScopedBlockOverride>& guard);

  /**
   * The first `size` entries of the scratch buffer of RedirectSourceMoments, which a caller may use
   * as work space while no guard is active. The buffer grows to `size` entries if it is shorter,
   * which moves it, and keeps its address otherwise. A caller that keeps the address must therefore
   * request its full size first, before any redirect, and must not rely on the contents surviving
   * a redirect. The address stays valid only until a later request, by this function or by
   * RedirectSourceMoments, grows the buffer, or ReleaseSourceScratch frees it.
   */
  std::span<double> GetSourceScratch(std::size_t size);

  /**
   * Frees the scratch buffer and the problem's mass-weighted source. Call only between sweeps, when
   * no guard is active and no caller holds the address of the scratch buffer.
   */
  void ReleaseSourceScratch();

  /**
   * BUILD_SOURCE_MOMENTS_ON_DEVICE when the built-in source uses the GPU and its moments are
   * redirected to scratch, so that the stale host block a GPU build leaves is discarded. Otherwise
   * no flags. Add the result only to the flags of the source function, not to those of the sweep.
   */
  SourceFlags DeviceSourceFlags() const;

  /// Sources treated implicitly (in the operator) by the within-group solve.
  SourceFlags GetLHSSourceScope() const { return lhs_src_scope_; }
  /// Sources treated explicitly (on the right-hand side) by the within-group solve.
  SourceFlags GetRHSSourceScope() const { return rhs_src_scope_; }

  using SourceScopeModifier = std::function<void(SourceFlags& lhs_scope, SourceFlags& rhs_scope)>;

  /// Applies `modify` to the source scopes of every WGS context of `do_problem` until the
  /// returned guard is destroyed. This is the only way to change the scopes after construction.
  [[nodiscard]] static ScopedRestore OverrideSourceScopes(DiscreteOrdinatesProblem& do_problem,
                                                          const SourceScopeModifier& modify);

  DiscreteOrdinatesProblem& do_problem;
  LBSGroupset& groupset;
  const SetSourceFunction& set_source_function;
  bool log_info = true;
  size_t counter_applications_of_inv_op = 0;
  IterationSummary last_solve;
  /**
   * Residual of the iterate that the last solve started from, in the measure of the solve's own
   * convergence test, or -1 when the solve has not measured it.
   */
  double initial_residual = -1.0;

  /**
   * Whether the solver's Krylov vectors live in device memory. The delayed angular unknowns, which
   * are host data of the angle aggregation, then pass through delayed_staging, which the solver
   * sizes to their local count. An operator applied on the host stages the whole input vector and
   * action through krylov_in and krylov_out, which MatrixAction allocates on first use. The DSA
   * preconditioner stages its vector through krylov_in in the same way.
   */
  bool device_krylov = false;
  /// Whether the delayed flux stays on the device: no rank has host-managed reflecting flux.
  bool device_delayed_flux = false;
  std::vector<double> delayed_staging;

  /// Device blocks that let a rebuild after the solve skip building every source on the host.
  struct DeviceRebuildInputs
  {
    /// The sources of the right-hand-side scope that the solve used, in the groupset's block.
    const double* rhs_sources = nullptr;
    /// The converged flux of the groupset's block.
    const double* flux = nullptr;
  };
  /**
   * Set by the solver only while it calls PostSolveCallback. The right-hand-side sources depend
   * only on the other blocks of phi_old and on the fixed sources, which the solve does not change,
   * so the rebuild sources are those sources plus the operator sources of the converged flux.
   */
  std::optional<DeviceRebuildInputs> device_rebuild_inputs;
  std::vector<double> krylov_in;
  std::vector<double> krylov_out;

private:
  /// The scratch block of a source redirect: a copy of the owned block `block`, or zero.
  std::span<double> SourceRedirectTarget(std::size_t block, bool zero);

  SourceFlags lhs_src_scope_;
  SourceFlags rhs_src_scope_;
  std::vector<double> source_scratch_;
};

} // namespace opensn
