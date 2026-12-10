// SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#pragma once

#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep_chunks/cbc_sweep_kernels.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep_chunks/sweep_chunk.h"

namespace opensn
{

/// Host CBC sweep chunk for transient problems.
class CBCSweepChunkTD : public SweepChunk
{
public:
  CBCSweepChunkTD(DiscreteOrdinatesProblem& problem, LBSGroupset& groupset);

  void SetAngleSet(AngleSet& angle_set) override;

  void Sweep(AngleSet& angle_set) override;

  bool IsTimeDependent() const override { return true; }

  void SetDestinationsFromAngularFlux(const AngleAggregation& angle_agg) override;

protected:
  template <bool time_dependent, class SweepChunkT>
  friend void CBC_Sweep_Generic(SweepChunkT& sweep_chunk, AngleSet& angle_set);

  template <unsigned int NumNodes, bool time_dependent, class SweepChunkT>
  friend void CBC_Sweep_FixedN(SweepChunkT& sweep_chunk, AngleSet& angle_set);

  using SweepFunc = void (CBCSweepChunkTD::*)(AngleSet&);

  static SweepFunc SelectSweepKernel(unsigned int num_nodes);

  void Sweep_Unified(AngleSet& angle_set);

  void Sweep_Generic(AngleSet& angle_set);

  template <unsigned int NumNodes>
  void Sweep_FixedN(AngleSet& angle_set);

  DiscreteOrdinatesProblem& problem_;
  const SimdVector<double>& psi_old_;

  /// Cell data shared by the problem's host sweep chunks.
  const AAHCellSweepData& cell_data_;
  /// Outflow bank of the problem. The problem keeps this object when it rebuilds the storage.
  const OutflowBank& outflow_bank_;
  CBC_FLUDS* fluds_ = nullptr;
  CBC_AsynchronousCommunicator* async_comm_ = nullptr;

  unsigned int group_block_size_ = 0;
  CBCSweepWorkspace workspace_;

private:
  SweepFunc sweep_impl_td_ = nullptr;
};

} // namespace opensn
