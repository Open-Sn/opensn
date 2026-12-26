// SPDX-FileCopyrightText: 2024 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#pragma once

#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep/angle_aggregation/flux_version.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep/angle_set/angle_set.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep/boundary/sweep_boundary.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep/spds/spds.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep/sweep.h"
#include "framework/math/quadratures/angular/angular_quadrature.h"
#include "framework/mesh/mesh/mesh.h"
#include <memory>
#include <map>
#include <set>
#include <span>
#include <vector>

namespace opensn
{

using DirIDs = std::vector<size_t>; ///< Direction-IDs
using UniqueSOGroupings = std::vector<DirIDs>;
using DirIDToSOMap = std::map<size_t, size_t>;

enum class AngleAggregationType
{
  UNDEFINED = 0,
  SINGLE = 1,
  POLAR = 2,
  AZIMUTHAL = 3,
  QUADRANT = 4,
  OCTANT = 5,
};

/**
 * Angle aggregation partitions the directions of a quadrature into angle sets. All directions in
 * an angle set share one SPDS (sweep ordering), so the set is swept together. The
 * AngleAggregationType determines the partition:
 *
 * - SINGLE: one direction per angle set.
 * - POLAR: directions with the same azimuthal angle in the same polar hemisphere.
 * - AZIMUTHAL: the inward or outward directions of a curvilinear direction set, in angular order.
 * - QUADRANT: directions in the same quadrant (same signs of Omega_x and Omega_y), on a 2D
 *   orthogonal mesh.
 * - OCTANT: directions in the same octant (same signs of Omega_x, Omega_y, and Omega_z), on a 3D
 *   orthogonal mesh.
 *
 * On an orthogonal mesh, directions in the same quadrant/octant have the same orientation
 * (incoming or outgoing) on every face.
 *
 * The angle sets of a groupset are stored in a flat list (GetAngleSetGroups()) that the sweep
 * scheduler iterates over.
 */
class AngleAggregation
{
public:
  AngleAggregation(const LBSGroupset& groupset,
                   std::map<uint64_t, std::shared_ptr<SweepBoundary>>& boundaries,
                   std::shared_ptr<AngularQuadrature>& quadrature,
                   std::shared_ptr<Mesh>& grid,
                   bool csda_enabled);

  using iterator = std::vector<std::shared_ptr<AngleSet>>::iterator;
  using const_iterator = std::vector<std::shared_ptr<AngleSet>>::const_iterator;
  iterator begin() { return angle_set_groups_.begin(); }
  iterator end() { return angle_set_groups_.end(); }
  const_iterator begin() const { return angle_set_groups_.begin(); }
  const_iterator end() const { return angle_set_groups_.end(); }
  std::shared_ptr<AngleSet> operator[](std::size_t idx) const { return angle_set_groups_[idx]; }

  std::vector<std::shared_ptr<AngleSet>>& GetAngleSetGroups() { return angle_set_groups_; }
  const std::vector<std::shared_ptr<AngleSet>>& GetAngleSetGroups() const
  {
    return angle_set_groups_;
  }
  std::size_t GetNumAngleSets() const { return angle_set_groups_.size(); }

  const std::map<uint64_t, std::shared_ptr<SweepBoundary>>& GetSimBoundaries() const
  {
    return boundaries_;
  }
  std::shared_ptr<AngularQuadrature> GetQuadrature() const { return quadrature_; }
  CoordinateSystemType GetCoordinateSystem() const
  {
    return grid_ ? grid_->GetCoordinateSystem() : CoordinateSystemType::UNDEFINED;
  }

  int GetGroupsetID() const { return groupset_id_; }

  /// Resets all the outgoing intra-location and inter-location cyclic interfaces.
  void ZeroOutgoingDelayedPsi();

  /// Zero the incoming intra-location and inter-location cyclic angular flux.
  void ZeroIncomingDelayedPsi();

  /// Resets dependencies between anglesets.
  void ResetAngleSetDependencies();

  /// Establishes dependencies between anglesets for reflecting boundaries and cylindrical geometry.
  void SetupAngleSetDependencies();

  /// Returns a map of following angle sets per angle set.
  const std::map<AngleSet*, std::set<AngleSet*>>& GetFollowingAngleSetsMap() const
  {
    return following_angle_sets_map_;
  }

  /// Builds the map from direction number to angleset pointer
  void BuildDirnumToAnglesetMap();

  /// Gets the angle set for a given angle index.
  AngleSet* GetAngleSetForAngleIndex(std::uint32_t angle_idx) const
  {
    return dir_to_angleset_.at(angle_idx);
  }

  /**
   * Return the number of delayed angular unknowns.
   *
   * Call collectively to populate the cache after a change to the delayed layout.
   *
   * \return Local count and global count.
   */
  std::pair<size_t, size_t> GetNumDelayedAngularDOFs();

  /// Assembles angular unknowns into the reference vector.
  void AppendNewDelayedAngularDOFsToArray(int64_t& index, double* x_ref);

  /// Assembles angular unknowns into the reference vector.
  void AppendOldDelayedAngularDOFsToArray(int64_t& index, double* x_ref);

  /// Assembles angular unknowns into the reference vector.
  void SetOldDelayedAngularDOFsFromArray(int64_t& index, const double* x_ref);

  /// Assembles angular unknowns into the reference vector.
  void SetNewDelayedAngularDOFsFromArray(int64_t& index, const double* x_ref);

  /**
   * Copy the CBC lagged banks to a device vector in the same order as the host array.
   *
   * \param destination Device memory with one entry for each lagged value in device storage. Empty
   * without device storage.
   * \throw std::logic_error If the destination has the wrong size.
   */
  void CopyNewDelayedAngularDOFsToDevice(std::span<double> destination) const;

  /**
   * Set the CBC lagged banks from a device vector in the same order as the host array.
   *
   * \param source Device memory with one entry for each lagged value in device storage. Empty
   * without device storage.
   * \throw std::logic_error If the source has the wrong size.
   */
  void SetOldDelayedAngularDOFsFromDevice(std::span<const double> source);

  /// Gets the current values of the angular unknowns as an STL vector.
  std::vector<double> GetNewDelayedAngularDOFsAsSTLVector();

  /// Gets the current values of the angular unknowns as an STL vector.
  void SetNewDelayedAngularDOFsFromSTLVector(const std::vector<double>& stl_vector);

  /// Gets the current values of the angular unknowns as an STL vector.
  std::vector<double> GetOldDelayedAngularDOFsAsSTLVector();

  /**
   * Set the previous delayed angular flux from a vector in the local delayed-DOF order.
   *
   * Validate the vector against the rank-local layout without a collective.
   *
   * \param stl_vector Previous delayed angular flux values for this rank.
   * \throw std::logic_error If the vector size differs from the local count.
   */
  void SetOldDelayedAngularDOFsFromSTLVector(const std::vector<double>& stl_vector);

  /**
   * Returns a 64-bit fingerprint of the rank-local layout of the delayed angular unknowns, the
   * order of the values that GetOldDelayedAngularDOFsAsSTLVector returns. It covers the local
   * cells in order, each boundary's delayed unknown count and direction-to-slot map, and for each
   * angle set that has delayed unknowns its directions, group count, local feedback arc set,
   * delayed location dependencies and delayed buffer sizes.
   * Two aggregations with equal fingerprints store their delayed unknowns in the same order. The
   * value is the same on every platform and build (FNV-1a over 64-bit integers).
   */
  std::uint64_t GetDelayedAngularDOFLayoutFingerprint() const;

  /// Copies the old delayed angular fluxes to the new.
  void SetDelayedPsiOld2New();

  /// Copies the new delayed angular fluxes to the old.
  void SetDelayedPsiNew2Old();

  /**
   * Adds an isotropic nodal correction to every new delayed angular flux of this groupset: the
   * lagged incoming fluxes of opposing reflecting boundaries and of broken cyclic dependencies
   * within and between locations.
   */
  void CorrectNewDelayedAngularFlux(const FLUDS::DelayedFluxCorrection& correction);

  /// True when this location holds delayed angular fluxes of this groupset. Not collective.
  bool HasLocalDelayedAngularFlux() const;

  /**
   * Passes to `tally` the nodal inward partial current of every delayed angular flux of this
   * groupset on this location: the lagged incoming fluxes of opposing reflecting boundaries
   * (SweepBoundary::TallyDelayedIncomingCurrent) and of broken cyclic dependencies within and
   * between locations (FLUDS::TallyDelayedIncomingCurrent). A face node receives one call per
   * angle set that reads delayed fluxes through it; the calls add up. Not collective.
   */
  void TallyDelayedIncomingCurrent(bool subtract_old,
                                   const FLUDS::DelayedCurrentTally& tally) const;

  /**
   * Adds the anisotropic part of the WGDSA correction to the new lagged fluxes of the opposing
   * reflecting boundaries (SweepBoundary::AddCurrentToNewDelayedAngularFlux). Call it before
   * CorrectNewDelayedAngularFlux. Not collective.
   */
  void AddCurrentToNewDelayedBoundaryFlux(bool subtract_old);

  /**
   * Returns a vector laid out like GetNewDelayedAngularDOFsAsSTLVector() that holds, for every
   * delayed angular flux and CSDA energy slope, the nodal value at the face node of the cell that
   * reads it, for its group. Not collective. The delayed angular fluxes are unchanged on return.
   */
  std::vector<double>
  MapNodalValuesToDelayedAngularDOFs(const FLUDS::DelayedFluxCorrection& nodal_value);

  /// Interface to the device layout of lagged angular flux.
  class DeviceDelayedFlux
  {
  public:
    /**
     * Count the lagged values in device storage on this rank.
     *
     * \return Number of values in one version.
     */
    virtual std::size_t Count() const = 0;
    /**
     * Check whether an angle set has lagged values in device storage.
     *
     * \param angle_set Angle-set index in the aggregation.
     * \return True if the angle set has at least one lagged value.
     */
    virtual bool HasAngleSetValues(std::size_t angle_set) const = 0;
    /**
     * Set the selected version to zero.
     *
     * \param version Version to clear.
     */
    virtual void Clear(FluxVersion version) = 0;
    /**
     * Copy the selected version to the first Count() entries of the host destination.
     *
     * \param version Version to read.
     * \param destination Host memory with at least Count() entries.
     */
    virtual void Read(FluxVersion version, std::span<double> destination) const = 0;
    /**
     * Overwrite the selected version from the first Count() entries of the host source.
     *
     * \param version Version to overwrite.
     * \param source Host memory with at least Count() entries.
     */
    virtual void Write(FluxVersion version, std::span<const double> source) = 0;
    /**
     * Copy the other version into the selected destination version.
     *
     * \param destination Version to overwrite.
     */
    virtual void CopyVersion(FluxVersion destination) = 0;
    /**
     * Read NEW into device memory.
     *
     * \param destination Device memory with Count() entries.
     */
    virtual void ReadNewToDevice(double* destination) const = 0;
    /**
     * Write OLD from device memory.
     *
     * \param source Device memory with Count() entries.
     */
    virtual void WriteOldFromDevice(const double* source) = 0;
    /**
     * Add a correction to NEW.
     *
     * \param correction Correction by cell, face, face node, and group.
     */
    virtual void Correct(const FLUDS::DelayedFluxCorrection& correction) = 0;
    /**
     * Tally NEW, or the difference between NEW and OLD if `subtract_old` is true.
     *
     * \param quadrature Quadrature that supplies the directions and weights.
     * \param subtract_old Whether to subtract OLD from NEW.
     * \param tally Function that receives the inward partial currents.
     */
    virtual void Tally(const AngularQuadrature& quadrature,
                       bool subtract_old,
                       const FLUDS::DelayedCurrentTally& tally) const = 0;
    virtual ~DeviceDelayedFlux() = default;
  };

  /**
   * Set the device storage and invalidate the delayed count.
   * Call on every device CBC rank.
   *
   * \param storage Lagged flux storage that the aggregation owns.
   * \throw std::logic_error If the problem uses CSDA.
   */
  void SetDeviceDelayedFlux(std::unique_ptr<DeviceDelayedFlux> storage);

private:
  /**
   * Count the lagged angular flux values owned by this rank.
   * \return Local count across the active lagged flux layout.
   */
  std::size_t GetLocalNumDelayedAngularDOFs() const;

  /**
   * Get one version of the local delayed angular flux in restart order.
   *
   * \param version Version to read.
   * \return One value for each local delayed unknown.
   */
  std::vector<double> GetDelayedVector(FluxVersion version);
  /**
   * Set one version of the local delayed angular flux from a vector in restart order.
   *
   * \param version Version to overwrite.
   * \param stl_vector One value for each local delayed unknown.
   * \throw std::logic_error If the vector size differs from the local count.
   */
  void SetDelayedVector(FluxVersion version, const std::vector<double>& stl_vector);

  /**
   * Write one version of the local delayed angular flux to an array.
   *
   * \param version Version to read.
   * \param index Position before the first value. On return, the position of the last value.
   * \param x_ref Array that receives the values.
   */
  void AppendDelayedToArray(FluxVersion version, int64_t& index, double* x_ref);
  /**
   * Set one version of the local delayed angular flux from an array.
   *
   * \param version Version to overwrite.
   * \param index Position before the first value. On return, the position of the last value.
   * \param x_ref Array that holds the values.
   */
  void SetDelayedFromArray(FluxVersion version, int64_t& index, const double* x_ref);

  int groupset_id_;
  bool num_ang_unknowns_avail_;
  std::pair<size_t, size_t> number_angular_unknowns_;
  /**
   * Visit host FLUDS banks in restart order, after the reflecting boundaries.
   *
   * \tparam Visit Callable that accepts a span of values.
   * \param version Version to visit.
   * \param visit Function to call for each bank.
   */
  template <class Visit>
  void VisitHostDelayedFlux(FluxVersion version, const Visit& visit);

  bool csda_enabled_;
  std::shared_ptr<Mesh> grid_;
  std::shared_ptr<AngularQuadrature> quadrature_;
  std::map<uint64_t, std::shared_ptr<SweepBoundary>>& boundaries_;
  std::vector<std::shared_ptr<AngleSet>> angle_set_groups_;
  std::map<std::uint32_t, AngleSet*> dir_to_angleset_;
  std::map<AngleSet*, std::set<AngleSet*>> following_angle_sets_map_;
  /// Device-backed lagged flux implementation when present.
  std::unique_ptr<DeviceDelayedFlux> device_delayed_flux_;
};

} // namespace opensn
