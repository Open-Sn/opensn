// SPDX-FileCopyrightText: 2024 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#pragma once

#include "modules/linear_boltzmann_solvers/lbs_problem/lbs_structs.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep/boundary/boundary_bank.h"
#include <cstdint>
#include <functional>
#include <limits>
#include <map>
#include <memory>
#include <set>
#include <vector>

namespace opensn
{

class AngleSet;
class AngleAggregation;
class FaceNode;
class Mesh;
class LBSGroupset;

/// Base class for sweep related boundaries.
class SweepBoundary
{
public:
  explicit SweepBoundary(BoundaryBank& bank, LBSBoundaryType bndry_type)
    : bank_(bank), type_(bndry_type)
  {
    offset_.reserve(bank_.GetSize());
    offset_.resize(bank_.GetSize());
  }

  virtual ~SweepBoundary() = default;

  LBSBoundaryType GetType() const { return type_; }

  bool IsReflecting() const { return type_ == LBSBoundaryType::REFLECTING; }
  bool IsAngleDependent() const
  {
    return type_ == LBSBoundaryType::REFLECTING || type_ == LBSBoundaryType::ARBITRARY;
  }

  double GetEvaluationTime() const { return evaluation_time_; }

  void SetEvaluationTime(double time) { evaluation_time_ = time; }

  void SetDelayedAngularSlopeEnabled(bool enabled) { delayed_angular_slope_enabled_ = enabled; }
  bool DelayedAngularSlopeEnabled() const { return delayed_angular_slope_enabled_; }

  virtual bool HasDelayedAngularFlux() const { return false; }

  /**
   * Get the list of anglesets that depend on a given angleset.
   * This function can only be applied to reflecting boundary and AAHD anglesets.
   */
  virtual void GetFollowingAngleSets(int groupset_id,
                                     std::set<AngleSet*>& following_angle_sets,
                                     const AngleAggregation& angle_agg,
                                     const AngleSet& angleset)
  {
  }

  virtual void
  SetOpposingReflected(std::uint64_t boundary_id,
                       const std::map<std::uint64_t, std::shared_ptr<SweepBoundary>>& boundaries)
  {
  }

  virtual void ZeroOpposingDelayedAngularFluxOld(int groupset_id) {}

  virtual size_t CountDelayedAngularDOFsNew(int groupset_id) const { return 0; }

  virtual size_t CountDelayedAngularDOFsOld(int groupset_id) const { return 0; }

  /**
   * Returns, for each direction of the groupset quadrature, the slot that holds its delayed
   * angular flux in this boundary. Empty for a boundary without delayed angular unknowns.
   */
  virtual std::vector<std::uint64_t> GetDelayedAngularSlots(int groupset_id) const { return {}; }

  virtual void AppendNewDelayedAngularDOFsToVector(int groupset_id,
                                                   std::vector<double>& output) const
  {
  }

  virtual void AppendOldDelayedAngularDOFsToVector(int groupset_id,
                                                   std::vector<double>& output) const
  {
  }

  virtual void
  AppendNewDelayedAngularDOFsToArray(int groupset_id, int64_t& index, double* buffer) const
  {
  }

  virtual void
  AppendOldDelayedAngularDOFsToArray(int groupset_id, int64_t& index, double* buffer) const
  {
  }

  virtual void
  SetNewDelayedAngularDOFsFromArray(int groupset_id, int64_t& index, const double* buffer)
  {
  }

  virtual void
  SetOldDelayedAngularDOFsFromArray(int groupset_id, int64_t& index, const double* buffer)
  {
  }

  virtual void SetNewDelayedAngularDOFsFromVector(int groupset_id,
                                                  const std::vector<double>& values,
                                                  size_t& index)
  {
  }

  virtual void SetOldDelayedAngularDOFsFromVector(int groupset_id,
                                                  const std::vector<double>& values,
                                                  size_t& index)
  {
  }

  virtual void CopyDelayedAngularFluxOldToNew(int groupset_id) {}

  virtual void CopyDelayedAngularFluxNewToOld(int groupset_id) {}

  /**
   * Nodal correction for a lagged boundary angular flux, indexed by (cell local id, face,
   * face node, group index within the groupset).
   */
  using DelayedFluxCorrection =
    std::function<double(std::uint32_t, unsigned int, unsigned int, unsigned int)>;

  /**
   * Adds an isotropic nodal correction to every new (latest-iterate) delayed angular flux of this
   * boundary. Used by diffusion synthetic acceleration to correct the lagged incoming angular flux
   * consistently with the scalar-flux correction. Every boundary type implements it, as a no-op if
   * it has no delayed angular flux, so that a new boundary type with lagged fluxes cannot leave
   * them uncorrected by omission.
   */
  virtual void CorrectNewDelayedAngularFlux(int groupset_id,
                                            const DelayedFluxCorrection& correction) = 0;

  /**
   * Adds a nodal value, as CorrectNewDelayedAngularFlux does, to every new delayed CSDA
   * energy-slope value of this boundary. No-op for boundaries without delayed slopes.
   */
  virtual void AddToNewDelayedAngularSlope(int groupset_id, const DelayedFluxCorrection& correction)
  {
  }

  /**
   * Receives a nodal inward partial current, indexed by (cell local id, face, face node, group
   * index within the groupset).
   */
  using DelayedCurrentTally =
    std::function<void(std::uint32_t, unsigned int, unsigned int, unsigned int, double)>;

  /**
   * Passes to `tally`, for every face node and groupset group of a boundary whose incoming angular
   * flux is lagged by one sweep, the inward partial current
   * \f$ \sum_{n:\, \Omega_n \cdot \hat{n} < 0} w_n |\Omega_n \cdot \hat{n}| \delta\psi_n \f$
   * of the lagged incoming fluxes, with `quadrature` the groupset quadrature. \f$\delta\psi_n\f$ is
   * the new delayed value minus the old one when `subtract_old` is true (after a sweep: the change
   * of the incoming flux the boundary condition asks for) and the new delayed value otherwise. A
   * boundary without lagged incoming fluxes passes nothing.
   */
  virtual void TallyDelayedIncomingCurrent(int groupset_id,
                                           const AngularQuadrature& quadrature,
                                           bool subtract_old,
                                           const DelayedCurrentTally& tally) const
  {
  }

  /**
   * Adds the anisotropic part of the WGDSA correction to every new delayed angular flux of this
   * boundary: \f$ -\tfrac{3}{2} \mu J \f$, with \f$J\f$ the current that
   * TallyDelayedIncomingCurrent passes for the same `subtract_old` and \f$\mu = |\Omega_n \cdot
   * \hat{n}|\f$. Call it after that tally and before any other correction of the new delayed
   * fluxes, from which it computes \f$J\f$. No-op for boundaries without lagged incoming fluxes.
   */
  virtual void AddCurrentToNewDelayedAngularFlux(int groupset_id,
                                                 const AngularQuadrature& quadrature,
                                                 bool subtract_old)
  {
  }

  virtual const Vector3* GetNormalForReflection() const { return nullptr; }

  virtual void GetReflectedMap(int groupset_id,
                               std::vector<std::vector<std::uint32_t>>& reflected_maps)
  {
  }

  /// Return a pointer to the location of the incoming flux.
  virtual double* PsiIncoming(std::uint32_t cell_local_id,
                              unsigned int face_num,
                              unsigned int fi,
                              unsigned int angle_num,
                              int groupset_id,
                              unsigned int group_idx);

  /// Returns a pointer to the location of the incoming slope data.
  virtual double* PsiIncomingE(std::uint32_t cell_local_id,
                               unsigned int face_num,
                               unsigned int fi,
                               unsigned int angle_num,
                               int groupset_id,
                               unsigned int group_num)
  {
    return ZeroFlux(groupset_id, group_num);
  }

  /// Returns a pointer to the location of the outgoing flux.
  virtual double* PsiOutgoing(uint64_t cell_local_id,
                              unsigned int face_num,
                              unsigned int fi,
                              unsigned int angle_num,
                              int groupset_id);

  /// Returns a pointer to the location of the outgoing slope data.
  virtual double* PsiOutgoingE(uint64_t cell_local_id,
                               unsigned int face_num,
                               unsigned int fi,
                               unsigned int angle_num,
                               int groupset_id)
  {
    return ZeroFlux(groupset_id, 0);
  }

  virtual void Setup(const std::shared_ptr<Mesh>& grid, const AngularQuadrature& quadrature) {}

  virtual void InitializeReflectingMap(const std::vector<LBSGroupset>& groupsets) {}

  /**
   * Perform additional setup required by angle-dependent boundaries.
   * Angle-dependent boundaries require an extra initialization step after flux data structures are
   * initialized. This phase cannot be executed in the constructor, which happens before the
   * initialization of flux data structures.
   */
  virtual void InitializeAngleDependent(const std::vector<LBSGroupset>& groupsets) {}

  /// Get pointer to the boundary flux section in the contigous bank for a given groupset.
  double* GetBoundaryFlux(int groupset_id, std::uint64_t extra_offset = 0)
  {
    auto& data = bank_[groupset_id];
    return data.boundary_flux.data() + (offset_[groupset_id] + extra_offset) * data.groupset_size;
  }

  /// Get pointer to the boundary flux section in the contigous bank for a given groupset.
  const double* GetBoundaryFlux(int groupset_id, std::uint64_t extra_offset = 0) const
  {
    auto& data = bank_[groupset_id];
    return data.boundary_flux.data() + (offset_[groupset_id] + extra_offset) * data.groupset_size;
  }

  /// Get offset to the data region of a given angleset.
  virtual std::uint64_t
  GetOffsetToAngleset(const FaceNode& face_node, AngleSet& anglset, bool is_outgoing)
  {
    return std::numeric_limits<std::uint64_t>::max();
  }

  double* ZeroFlux(int groupset_id, unsigned int group_num)
  {
    auto& data = bank_[groupset_id];
    return data.boundary_flux.data() + group_num;
  }

  virtual void UpdateBoundaryFlux(const std::vector<LBSGroupset>& groupsets) {}

protected:
  /// Reference to the boundary bank (contiguous memory allocated for all boundaries).
  BoundaryBank& bank_;
  /**
   * Offset used to access boundary flux data for each groupset.
   * Boundary fluxes for a given boundary start at offset * groupset.GetNumGroups().
   */
  std::vector<std::uint64_t> offset_;
  /// Boundary type.
  LBSBoundaryType type_;
  bool delayed_angular_slope_enabled_ = false;
  /// Time value passed to boundary functions.
  double evaluation_time_ = 0.0;
};

/**
 * This boundary function class can be derived from to
 * provide a much more custom experience. This function
 * is called during Setup.
 */
class BoundaryFunction
{
public:
  /// Customized boundary function by calling an input routine.
  virtual std::vector<double>
  Evaluate(size_t cell_global_id,
           int cell_block_id,
           unsigned int face_index,
           unsigned int face_node_index,
           const Vector3& face_node_location,
           const Vector3& face_node_normal,
           const std::vector<int>& quadrature_angle_indices,
           const std::vector<Vector3>& quadrature_angle_vectors,
           const std::vector<std::pair<double, double>>& quadrature_phi_theta_angles,
           const std::vector<int>& group_indices,
           double time) = 0;

  virtual ~BoundaryFunction() = default;
};

} // namespace opensn
