// SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#pragma once

#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep/angle_aggregation/angle_aggregation.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep/fluds/cbcd_fluds.h"
#include <vector>

namespace opensn
{

class CBCD_AngleSet;

/// Manage the local and remote lagged tails of one groupset.
class CBCD_DelayedFlux final : public AngleAggregation::DeviceDelayedFlux
{
public:
  CBCD_DelayedFlux(const std::vector<CBCD_FLUDS*>& fluds,
                   const std::vector<CBCD_AngleSet*>& angle_sets);

  std::size_t Count() const override { return count_; }
  bool HasAngleSetValues(std::size_t angle_set) const override;
  void Clear(bool old) override;
  void Read(bool old, double* destination) const override;
  void Write(bool old, const double* source) override;
  void CopyVersion(bool to_old) override;
  void Correct(const FLUDS::DelayedFluxCorrection& correction) override;
  void Tally(const AngularQuadrature& quadrature,
             bool subtract_old,
             const FLUDS::DelayedCurrentTally& tally) const override;

private:
  template <class Fn>
  void VisitBanks(bool old, const Fn& fn) const;

  template <class Fn>
  void VisitFaces(const Fn& fn) const;

  std::vector<CBCD_FLUDS*> fluds_;
  std::vector<CBCD_AngleSet*> angle_sets_;
  std::size_t count_ = 0;
};

} // namespace opensn
