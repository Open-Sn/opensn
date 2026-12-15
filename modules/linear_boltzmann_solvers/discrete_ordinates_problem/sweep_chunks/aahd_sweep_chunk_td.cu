// SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep_chunks/aahd_sweep_chunk_td.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/discrete_ordinates_problem.h"

namespace opensn
{

AAHDSweepChunkTD::AAHDSweepChunkTD(DiscreteOrdinatesProblem& problem, LBSGroupset& groupset)
  : AAHDSweepChunk(problem, groupset, true)
{
  transient_angular_flux_.Initialize(problem, groupset.id);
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
  return transient_angular_flux_.GetStore(*this);
}

void
AAHDSweepChunkTD::SetDestinationsFromAngularFlux(const AngleAggregation& angle_agg)
{
  transient_angular_flux_.RebuildDestinations(*this, angle_agg, problem_.GetTheta());
}

} // namespace opensn
