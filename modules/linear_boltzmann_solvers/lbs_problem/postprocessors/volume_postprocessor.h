// SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#pragma once

#include "framework/parameters/input_parameters.h"
#include "framework/mesh/logical_volume/logical_volume.h"
#include "modules/linear_boltzmann_solvers/lbs_problem/lbs_problem.h"
#include <memory>

namespace opensn
{

class VolumePostprocessor
{
public:
  enum class ValueType
  {
    INTEGRAL,
    MAX,
    MIN,
    AVERAGE
  };

  /// Input parameters based construction.
  explicit VolumePostprocessor(const InputParameters& params);

  void Execute();

  const NDArray<double, 2>& GetValue() const;

private:
  void CreateSpatialRestriction();
  void CreateEnergyRestriction();
  void CreateMultipliers();
  /// The cross-section multipliers of a cell, one per group. The view is valid while the cross
  /// sections and the multipliers of this postprocessor are unchanged.
  XSSpan<double> GetCoefficients(const Cell& cell);

  std::shared_ptr<LBSProblem> lbs_problem_;
  /// Block IDs this postprocessor is restricted to
  std::vector<int> block_ids_;
  /// Logical volume associated with this PPS (can be null)
  std::vector<std::shared_ptr<LogicalVolume>> logical_volumes_;
  /// Local cell IDs
  std::vector<std::vector<std::uint32_t>> cell_local_ids_;
  /// Groups
  std::vector<unsigned int> groups_;
  /// Type of value to compute
  ValueType value_type_;
  /// Computed postprocessed values
  NDArray<double, 2> values_;
  /// Selected group
  std::optional<unsigned int> selected_group_;
  /// Selected groupset
  std::optional<unsigned int> selected_groupset_;
  /// Constant multiplier
  std::optional<double> const_multiplier_;
  /// Group-wise multipliers
  std::optional<std::vector<double>> group_multipliers_;
  ///
  std::optional<std::string> xs_multiplier_;
  /// Multiplier applied group-wise
  std::vector<double> multipliers_;
  /// Coefficients for materials that do not have the xs_multiplier cross section
  std::vector<double> zero_coefficients_;

  /**
   * Adds the local integral of each selected group over the given cells to integral[0..G-1] and,
   * when volume is not null, the local (coordinate-weighted) volume of the cells to *volume.
   */
  void AccumulateLocalIntegral(const std::vector<uint32_t>& cell_local_ids,
                               double* integral,
                               double* volume);
  /// Sets extremum[0..G-1] to the local max (or min) nodal value of each selected group.
  void
  ComputeLocalExtremum(const std::vector<uint32_t>& cell_local_ids, bool is_max, double* extremum);

public:
  /// Returns the input parameters for this object.
  static InputParameters GetInputParameters();
  static std::shared_ptr<VolumePostprocessor> Create(const ParameterBlock& params);
};

} // namespace opensn
