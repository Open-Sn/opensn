// SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#pragma once

#include "framework/parameters/input_parameters.h"
#include "framework/mesh/logical_volume/logical_volume.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/discrete_ordinates_problem.h"
#include <memory>

namespace opensn
{

/**
 * Boundary currents of a discrete-ordinates solution, integrated, averaged, or reduced to an
 * extremum over boundary faces, per energy group.
 *
 * The faces are the boundary faces of the named boundaries, optionally restricted by logical
 * volumes, each of which selects whole faces by centroid and gives one result row. The groups are
 * all groups, one group, or the groups of one groupset, and each gives one result column. In RZ and
 * 1D spherical geometry the values are physical and include the full angular extent.
 *
 * The values come from the last solve of the problem: the outflow tallies of its sweeps, and the
 * incoming angular flux that it recorded, or the one on the boundaries if it recorded none. After a
 * time step with theta < 1 they are at t^{n+theta}, the time of the sweeps.
 *
 * Without a record, which a solve makes only when it stores the angular flux, the incoming angular
 * flux on the boundaries differs from what the solve used if the boundaries were changed after the
 * solve or the solve used source moments. Replacing the stored angular flux (ZeroPsi(), reading
 * angular flux or restart data) discards the record but keeps the outflow tallies of the last
 * sweep. Neither case is detected.
 */
class SurfacePostprocessor
{
public:
  /// Reduction over the selected faces.
  enum class ValueType
  {
    INTEGRAL, ///< Sum of the face-integrated currents.
    MAX,      ///< Largest face-integrated current.
    MIN,      ///< Smallest face-integrated current.
    AVERAGE   ///< The integral divided by the area of the selected faces.
  };

  /// Component of the current through the faces, with the outward normal as positive direction.
  enum class CurrentType
  {
    NET,      ///< Outgoing plus incoming current.
    INCOMING, ///< Current of the directions entering the domain. Non-positive.
    OUTGOING  ///< Current of the directions leaving the domain. Non-negative.
  };

  /**
   * Construct from validated input parameters. Collective: every rank must construct the
   * postprocessor with the same parameters.
   *
   * \throw std::invalid_argument on every rank if `boundaries` is empty or names a boundary that
   *        the problem does not accept, if `group` and `groupset` are both given or out of range,
   *        or if a spatial restriction selects no face on any rank.
   */
  explicit SurfacePostprocessor(const InputParameters& params);

  /**
   * Compute the values from the current solution of the problem, replacing the values of any
   * earlier call. Collective: every rank must call it.
   *
   * \throw std::invalid_argument on every rank for an incoming or net current on a boundary that
   *        was reflecting in a time step with theta < 1 that produced the solution, because its
   *        recorded incoming angular flux is not at the time of the sweeps.
   * \throw std::invalid_argument on every rank if the stored angular flux mixes two time levels
   *        on any rank (DiscreteOrdinatesProblem::IsAngularFluxMixed()), as a time step that failed
   *        after its sweeps began to overwrite it leaves it.
   *
   * A call that throws leaves the values of the previous call.
   */
  void Execute();

  /**
   * Returns a copy of the values of the last Execute(), indexed as [row][column]: one row for each
   * logical volume, or a single row without logical volumes, and one column for each selected
   * group in order. The values are the same on every rank. They are zero before Execute().
   */
  std::vector<std::vector<double>> GetValue() const;

private:
  struct SideFace
  {
    uint64_t cell_local_index;
    int local_face;
  };

  void CreateSpatialRestriction();
  void CreateEnergyRestriction();
  std::vector<SurfacePostprocessor::SideFace>
  GetLogicalVolumeSides(const std::vector<SideFace>& all_side_faces,
                        std::shared_ptr<LogicalVolume> log_vol);
  /// Adds the local currents of `side_faces` to `values`, one per selected group, by value type.
  void AccumulateLocalCurrents(const std::vector<SideFace>& side_faces, double* values);
  /// Local physical area of `side_faces`.
  double ComputeLocalArea(const std::vector<SideFace>& side_faces) const;

  std::shared_ptr<DiscreteOrdinatesProblem> do_problem_;
  /// Boundary names, as given
  std::vector<std::string> boundary_names_;
  /// Boundary IDs this postprocessor is restricted to
  std::vector<uint64_t> boundary_ids_;
  /// Logical volumes restricting the faces (empty for the whole boundaries)
  std::vector<std::shared_ptr<LogicalVolume>> logical_volumes_;
  /// Local selected faces, one list for each result row
  std::vector<std::vector<SideFace>> side_faces_;
  /// Groups
  std::vector<unsigned int> groups_;
  /// Groupset IDs
  std::vector<unsigned int> groupset_ids_;
  /// Type of value to compute
  ValueType value_type_;
  /// Type of current
  CurrentType current_type_;
  /// Computed postprocessed values
  std::vector<std::vector<double>> values_;
  /// Selected group, if the computation is restricted to one group
  std::optional<unsigned int> selected_group_;
  /// Selected groupset, if the computation is restricted to one groupset
  std::optional<unsigned int> selected_groupset_;

public:
  /// Returns the input parameters for this object.
  static InputParameters GetInputParameters();
  /// Validates the parameters and constructs the postprocessor. Collective, as the constructor.
  static std::shared_ptr<SurfacePostprocessor> Create(const ParameterBlock& params);
};

} // namespace opensn
