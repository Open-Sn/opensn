// SPDX-FileCopyrightText: 2025 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#pragma once

#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep_chunks/sweep_chunk.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/psi_storage/cpu_psi_local_storage.h"
#include "modules/linear_boltzmann_solvers/lbs_problem/groupset/lbs_groupset.h"
#include "framework/math/spatial_discretization/spatial_discretization.h"
#include <cstdint>
#include <array>
#include <cmath>
#include <map>
#include <memory>
#include <vector>

namespace opensn
{

class DiscreteOrdinatesProblem;
class AAHCellSweepData;

class AAHSweepChunkTD : public SweepChunk
{
public:
  AAHSweepChunkTD(DiscreteOrdinatesProblem& problem, LBSGroupset& groupset);

  ~AAHSweepChunkTD() override;

  void Sweep(AngleSet& angle_set) override;
  bool IsTimeDependent() const override { return true; }
  PsiLocalStorage* GetAngularFluxStore() override;
  void SetDestinationsFromAngularFlux(const AngleAggregation& angle_agg) override;

protected:
  void Sweep_Generic(AngleSet& angle_set);
  template <int NumNodes>
  void Sweep_FixedN(AngleSet& angle_set);

  DiscreteOrdinatesProblem& problem_;
  /**
   * Angular flux psi^n of the time step, which is destination_psi_. The last sweep of the step
   * overwrites it with psi^{n+1}.
   */
  const CpuPsiLocalStorage& psi_old_;
  /**
   * With deterministic sweeps, the angular flux psi^{n+1} of each sweep, from which the flux
   * moments are rebuilt. The last sweep of a step copies it to destination_psi_. Otherwise null.
   */
  std::unique_ptr<PsiLocalStorage> deterministic_psi_;
  unsigned int group_block_size_ = 0;
  bool use_fixed_n_ = false;
  unsigned int fixed_num_nodes_ = 0;
  /// Cell data of the fixed-N kernel, owned by the problem, or nullptr for the generic kernel.
  const AAHCellSweepData* cell_data_ = nullptr;
};

} // namespace opensn
