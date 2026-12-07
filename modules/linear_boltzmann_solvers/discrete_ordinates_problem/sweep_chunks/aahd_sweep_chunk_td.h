// SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#pragma once

#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep_chunks/aahd_sweep_chunk.h"
#include <memory>

namespace opensn
{

/**
 * Device AAH sweep chunk for a step of the theta scheme.
 *
 * With tau = inverse_velocity / (theta * dt), each sweep solves for psi at t^{n+theta} with
 * sigma_t + tau, and adds tau * psi^n to the source when the right-hand-side time term is on.
 * The scalar flux moments, outflows, and downwind fluxes use psi at t^{n+theta}. This matches the
 * host chunk AAHSweepChunkTD.
 *
 * The problem's angular flux holds psi^n, which every sweep of a step reads. Only the last sweep
 * of the step (SweepChunk::AdvanceAngularFlux) writes it, overwriting psi^n in place with psi^{n+1}
 * = (psi^{n+theta} + (theta - 1) * psi^n) / theta, and only that sweep copies it to the host.
 * With deterministic sweeps, every sweep writes psi^{n+1} to a separate device buffer instead, and
 * the last sweep of the step copies it to the angular flux.
 */
class AAHDSweepChunkTD : public AAHDSweepChunk
{
public:
  /// Time-dependent device chunk for a groupset of a problem, with a scratch angular flux if the
  /// problem uses deterministic sweeps.
  AAHDSweepChunkTD(DiscreteOrdinatesProblem& problem, LBSGroupset& groupset);

  /**
   * Prepares the sweep as AAHDSweepChunk does, then uploads psi^n to the device if the host copy
   * was written through PsiLocalStorage::Get since the two copies last matched.
   */
  void BeginSweep() override;
  void Sweep(AngleSet& angle_set) override;
  void SubmitBatchRun(std::size_t lane, const std::vector<AAHD_AngleSet*>& batch) override;

  /**
   * Returns true: the chunk sweeps a step of the theta scheme and reads psi^n from the stored
   * angular flux, which therefore must not be cleared before a sweep.
   */
  bool IsTimeDependent() const override { return true; }

  /**
   * Returns the storage that the current sweep writes psi^{n+1} to.
   *
   * \return The scratch angular flux with deterministic sweeps, for every sweep. Otherwise the
   * stored angular flux on the sweep that ends the step (AdvanceAngularFlux(true)), which it
   * overwrites in place, and nullptr on the other sweeps of the step, which write none.
   */
  PsiLocalStorage* GetAngularFluxStore() override;

  /**
   * Overwrites the groupset's flux moments and outflows with sums over
   * theta psi^{n+1} + (1 - theta) psi^n, in the order of the angle aggregation. On the sweep that
   * ends the step, then copies psi^{n+1} to the stored angular flux, host and device.
   *
   * Requires deterministic sweeps, and the scheduler to have copied the sweep's psi^{n+1} to the
   * host copy of the scratch angular flux. Throws std::logic_error without deterministic sweeps.
   *
   * \param angle_agg Angle aggregation of the groupset; its order fixes the summation order.
   */
  void SetDestinationsFromAngularFlux(const AngleAggregation& angle_agg) override;

private:
  /**
   * With deterministic sweeps, the angular flux psi^{n+1} of each sweep, from which the flux
   * moments are rebuilt. Otherwise null.
   */
  std::unique_ptr<PsiLocalStorage> deterministic_psi_;
};

} // namespace opensn
