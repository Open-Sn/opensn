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
  /**
   * Device delayed flux view for the groupset's CBCD angle sets.
   * \param fluds Face flux storage in angle set order. The caller keeps it alive for this view.
   * \param angle_sets Angle sets in aggregation order. The caller keeps them alive for this view.
   */
  CBCD_DelayedFlux(const std::vector<CBCD_FLUDS*>& fluds,
                   const std::vector<CBCD_AngleSet*>& angle_sets);

  std::size_t Count() const override { return count_; }
  /**
   * Check whether an angle set owns lagged flux values.
   * \param angle_set Index in the angle set aggregation.
   * \return True if the angle set has lagged flux values.
   */
  bool HasAngleSetValues(std::size_t angle_set) const override;
  /**
   * Set one version of lagged flux to zero.
   * \param version Version to clear.
   */
  void Clear(FluxVersion version) override;
  /**
   * Copy lagged flux from the device to the host.
   * \param version Version to read.
   * \param destination Host output buffer with room for all local lagged values.
   */
  void Read(FluxVersion version, std::span<double> destination) const override;
  /**
   * Copy lagged flux from the host to the device.
   * \param version Version to write.
   * \param source Host input buffer containing all local lagged values.
   */
  void Write(FluxVersion version, std::span<const double> source) override;
  void ReadNewToDevice(double* destination) const override;
  void WriteOldFromDevice(const double* source) override;
  /**
   * Copy lagged flux between its device versions.
   * \param destination Version to overwrite.
   */
  void CopyVersion(FluxVersion destination) override;
  /**
   * Apply a correction to the lagged flux.
   * \param correction Correction in the delayed flux layout.
   */
  void Correct(const FLUDS::DelayedFluxCorrection& correction) override;
  /**
   * Tally currents on lagged faces using the device flux.
   * \param quadrature Quadrature that defines the angle weights.
   * \param subtract_old Whether to use the difference between the new and old flux.
   * \param tally Callback that receives the lagged face current.
   */
  void Tally(const AngularQuadrature& quadrature,
             bool subtract_old,
             const FLUDS::DelayedCurrentTally& tally) const override;

private:
  /**
   * Visit the storage ranges for one version of the lagged flux.
   * \tparam Fn Type of the bank visitor.
   * \param old Whether to visit the old version.
   * \param fn Callback invoked for each range.
   */
  template <class Fn>
  void VisitBanks(FluxVersion version, const Fn& fn) const;

  /**
   * Visit the lagged faces in the groupset's flux layout.
   * \tparam Fn Type of the face visitor.
   * \param fn Callback invoked for each lagged face.
   */
  template <class Fn>
  void VisitFaces(const Fn& fn) const;

  /// Face flux storage for the angle sets.
  std::vector<CBCD_FLUDS*> fluds_;
  /// Angle sets that own the lagged flux layout.
  std::vector<CBCD_AngleSet*> angle_sets_;
  mutable std::vector<double> tally_new_;
  mutable std::vector<double> tally_old_;

  /// Number of values in the local lagged flux vector.
  std::size_t count_ = 0;
};

} // namespace opensn
