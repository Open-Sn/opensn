// SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep_chunks/aahd_sweep_chunk_td.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/discrete_ordinates_problem.h"
#include "framework/utils/error.h"

namespace opensn
{

AAHDSweepChunkTD::AAHDSweepChunkTD(DiscreteOrdinatesProblem& problem, LBSGroupset& groupset)
  : AAHDSweepChunk(problem, groupset)
{
  if (problem.GetOptions().deterministic_sweeps)
    deterministic_psi_ = problem.CreateAngularFluxStorage(groupset.id);
}

void
AAHDSweepChunkTD::BeginSweep()
{
  AAHDSweepChunk::BeginSweep();
  // The sweeps read psi^n on the device. Upload it if the host copy was edited since they last
  // matched, for example by the steady-state reconstruction.
  destination_psi_.CopyToDeviceIfHostChanged(groupset_.id);
}

void
AAHDSweepChunkTD::Sweep(AngleSet& angle_set)
{
  SweepAngleSet<true>(angle_set);
}

void
AAHDSweepChunkTD::SubmitBatchRun(std::size_t lane, const std::vector<AAHD_AngleSet*>& batch)
{
  SubmitFusedBatchRun<true>(lane, batch);
}

PsiLocalStorage*
AAHDSweepChunkTD::GetAngularFluxStore()
{
  if (deterministic_psi_)
    return deterministic_psi_.get();
  return advance_angular_flux_ ? &destination_psi_ : nullptr;
}

void
AAHDSweepChunkTD::SetDestinationsFromAngularFlux(const AngleAggregation& angle_agg)
{
  // The scheduler has copied psi^{n+1} of the sweep to the host. The host copy of psi^n is
  // authoritative.
  OpenSnInternalErrorIf(not deterministic_psi_,
                        problem_.GetName() + ": Groupset " + std::to_string(groupset_.id) +
                          " cannot rebuild its time-dependent sweep results from the angular flux "
                          "without deterministic_sweeps.");
  ComputeTimeDependentDestinationsFromAngularFlux(
    angle_agg, *deterministic_psi_, destination_psi_, problem_.GetTheta());
  // CopyFrom also writes the device copy.
  if (advance_angular_flux_)
    destination_psi_.CopyFrom(*deterministic_psi_, groupset_.id);
}

} // namespace opensn
