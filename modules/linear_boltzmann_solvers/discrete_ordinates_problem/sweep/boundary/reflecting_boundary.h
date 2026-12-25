// SPDX-FileCopyrightText: 2024 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#pragma once

#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep/boundary/sweep_boundary.h"
#include "framework/mesh/mesh/cell.h"
#include "framework/mesh/mesh/mesh.h"
#include <vector>
#include <limits>
namespace opensn
{
class AngularQuadrature;

/// Reflective boundary condition.
class ReflectingBoundary : public SweepBoundary
{
public:
  ReflectingBoundary(BoundaryBank& bank,
                     std::uint64_t bid,
                     const std::shared_ptr<Mesh>& grid,
                     const std::vector<LBSGroupset>& groupsets,
                     const Vector3& normal,
                     CoordinateSystemType coord_type = CoordinateSystemType::CARTESIAN);

  const Vector3& GetNormal() const { return normal_; }

  /**
   * Maps each direction of a quadrature to its mirror image across a reflecting boundary with
   * outward normal `normal`. In 1D spherical geometry the mirror changes the sign of mu. In RZ
   * geometry only the symmetry axis and constant-z planes have mirror directions.
   *
   * \throws std::invalid_argument for an RZ boundary that is neither the axis nor a constant-z
   *         plane.
   * \throws std::logic_error if a mirror direction is not in the quadrature, or if a direction and
   *         its mirror have different weights, which would make the boundary non-conservative.
   */
  static std::vector<std::uint32_t> MapReflectedDirections(const AngularQuadrature& quadrature,
                                                           const Vector3& normal,
                                                           CoordinateSystemType coord_type);

  const Vector3* GetNormalForReflection() const override { return &normal_; }

  bool HasDelayedAngularFlux() const override { return true; }

  /**
   * Get the list of anglesets that depend on a given angleset.
   * If the boundary is not opposing reflecting, this method extracts all anglesets in the angle
   * aggregation that can only begin sweeping after the given angle set has completed its sweep.
   * \param groupset_id Groupset whose per-groupset reflected-angle mapping is used.
   * \param following_angle_sets Output set to which the dependent anglesets will be added.
   * \param angle_agg Angle aggregation containing all anglesets.
   * \param angleset Angleset for which dependent anglesets are sought.
   */
  void GetFollowingAngleSets(int groupset_id,
                             std::set<AngleSet*>& following_angle_sets,
                             const AngleAggregation& angle_agg,
                             const AngleSet& angleset) override;

  void SetOpposingReflected(
    std::uint64_t boundary_id,
    const std::map<std::uint64_t, std::shared_ptr<SweepBoundary>>& boundaries) override;

  void ZeroOpposingDelayedAngularFluxOld(int groupset_id) override;

  /**
   * Return the local value count of one angular flux field after boundary setup.
   *
   * \param groupset_id Groupset index.
   * \return Number of values in one version of the angular flux on this rank.
   * \throw std::out_of_range If the boundary has no storage for the groupset.
   */
  std::size_t GetAngularFluxFieldSize(int groupset_id) const;

  size_t CountDelayedAngularDOFsNew(int groupset_id) const override;

  size_t CountDelayedAngularDOFsOld(int groupset_id) const override;

  std::vector<std::uint64_t> GetDelayedAngularSlots(int groupset_id) const override;

  void AppendNewDelayedAngularDOFsToVector(int groupset_id,
                                           std::vector<double>& output) const override;

  void AppendOldDelayedAngularDOFsToVector(int groupset_id,
                                           std::vector<double>& output) const override;

  void AppendNewDelayedAngularDOFsToArray(int groupset_id,
                                          int64_t& index,
                                          double* buffer) const override;

  void AppendOldDelayedAngularDOFsToArray(int groupset_id,
                                          int64_t& index,
                                          double* buffer) const override;

  void
  SetNewDelayedAngularDOFsFromArray(int groupset_id, int64_t& index, const double* buffer) override;

  void
  SetOldDelayedAngularDOFsFromArray(int groupset_id, int64_t& index, const double* buffer) override;

  void SetNewDelayedAngularDOFsFromVector(int groupset_id,
                                          const std::vector<double>& values,
                                          size_t& index) override;

  void SetOldDelayedAngularDOFsFromVector(int groupset_id,
                                          const std::vector<double>& values,
                                          size_t& index) override;

  void CopyDelayedAngularFluxOldToNew(int groupset_id) override;

  void CopyDelayedAngularFluxNewToOld(int groupset_id) override;

  void CorrectNewDelayedAngularFlux(int groupset_id,
                                    const DelayedFluxCorrection& correction) override;

  void AddToNewDelayedAngularSlope(int groupset_id,
                                   const DelayedFluxCorrection& correction) override;

  /**
   * Tallies the current of an opposing reflecting boundary, the only kind whose incoming flux is
   * lagged. Of a pair of opposing reflecting boundaries, only the one with the smaller boundary id
   * lags. The other reads fluxes reflected in the same sweep.
   */
  void TallyDelayedIncomingCurrent(int groupset_id,
                                   const AngularQuadrature& quadrature,
                                   bool subtract_old,
                                   const DelayedCurrentTally& tally) const override;

  /**
   * WGDSA imposes D n.grad(delta phi) = J on this boundary. The P1 flux of its correction that
   * leaves the domain, which the boundary reflects into its lagged incoming flux, is then
   * delta phi - 3 mu J, while CorrectNewDelayedAngularFlux adds delta phi. P1 overestimates the
   * anisotropy of errors that vary along the boundary within a mean free path, so half of the term
   * is added.
   */
  void AddCurrentToNewDelayedAngularFlux(int groupset_id,
                                         const AngularQuadrature& quadrature,
                                         bool subtract_old) override;

  void GetReflectedMap(int groupset_id,
                       std::vector<std::vector<std::uint32_t>>& reflected_maps) override
  {
    reflected_maps.push_back(extra_data_[groupset_id].reflected_anglenum);
  }

  double* PsiIncoming(std::uint32_t cell_local_id,
                      unsigned int face_num,
                      unsigned int fi,
                      unsigned int angle_num,
                      int groupset_id,
                      unsigned int group_idx) override;

  double* PsiIncomingE(std::uint32_t cell_local_id,
                       unsigned int face_num,
                       unsigned int fi,
                       unsigned int angle_num,
                       int groupset_id,
                       unsigned int group_num) override;

  double* PsiOutgoing(uint64_t cell_local_id,
                      unsigned int face_num,
                      unsigned int fi,
                      unsigned int angle_num,
                      int groupset_id) override;

  std::uint64_t
  GetOffsetToAngleset(const FaceNode& face_node, AngleSet& anglset, bool is_outgoing) override;

  double* PsiOutgoingE(uint64_t cell_local_id,
                       unsigned int face_num,
                       unsigned int fi,
                       unsigned int angle_num,
                       int groupset_id) override;

  void InitializeReflectingMap(const std::vector<LBSGroupset>& groupsets) override;
  void InitializeAngleDependent(const std::vector<LBSGroupset>& groupsets) override;

  /// Stride for computing psi pointer.
  struct Stride
  {
    std::uint64_t facenode_stride = 0;
    std::uint64_t angle_stride = 0;
  };

protected:
  const Vector3 normal_;
  CoordinateSystemType coord_type_;
  bool opposing_reflected_ = false;

  /// Map from face node to internal node-index.
  std::map<FaceNode, std::uint64_t> facenode_to_index_;

  /// Additional data specific to reflecting boundary for each groupset.
  struct ExtraData
  {
    /// Map from angle direction number in a quadrature to internal angle index
    std::vector<std::uint64_t> map_dirnum;
    /// Map from angle direction number in a quadrature to reflected angle index.
    std::vector<std::uint32_t> reflected_anglenum;
    /**
     * Number of angles recorded in the boundary, which is also the stride of the face node.
     * If the boundary is opposing reflected, all angles are recorded. Otherwise, only outgoing ones
     * are counted.
     */
    std::uint64_t node_stride = 0;
    /// Offset separating current and old boundary flux.
    std::uint64_t old_stride = 0;
    /// Offset from the current flux block to the current angular slope block.
    std::uint64_t slope_stride = 0;
  };
  /// List of data per groupset.
  std::vector<ExtraData> extra_data_;

private:
  template <bool ApplyOnOldFlux, typename Fn>
  void TransformGroupset(int groupset_id, Fn&& fn);

  template <bool ApplyOnOldFlux, typename Fn>
  void TransformGroupset(int groupset_id, Fn&& fn) const;

  template <bool ApplyOnOldFlux, typename Fn>
  void ForEachDelayedAngularFlux(int groupset_id, Fn&& fn);

  template <bool ApplyOnOldFlux, typename Fn>
  void ForEachDelayedAngularFlux(int groupset_id, Fn&& fn) const;

  template <bool ApplyOnOldFlux, typename Fn>
  void ForEachDelayedAngularSlope(int groupset_id, Fn&& fn);

  template <bool ApplyOnOldFlux, typename Fn>
  void ForEachDelayedAngularSlope(int groupset_id, Fn&& fn) const;

  template <typename Fn>
  void AppendDelayedAngularFields(int groupset_id, bool old_store, Fn fn) const;

private:
  /**
   * Adds the nodal values to the new delayed values that start `offset` node-direction blocks into
   * this groupset's boundary storage: the angular fluxes (0) or their CSDA energy slopes
   * (slope_stride).
   */
  void AddToNewDelayedValues(int groupset_id,
                             const DelayedFluxCorrection& correction,
                             std::uint64_t offset);

  /// An incoming direction of the quadrature. It shares the delayed-flux slot of its mirror image,
  /// whose outgoing flux the next sweep reads as its incoming flux.
  struct IncomingSlot
  {
    std::uint64_t slot;
    /// |Omega_n . n|
    double mu;
    double weight;
  };

  std::vector<IncomingSlot> GetIncomingSlots(int groupset_id,
                                             const AngularQuadrature& quadrature) const;

  /// Inward partial current of the delayed fluxes at a face node. See TallyDelayedIncomingCurrent.
  double ComputeDelayedCurrent(int groupset_id,
                               const std::vector<IncomingSlot>& incoming,
                               std::uint64_t facenode_idx,
                               unsigned int group_idx,
                               bool subtract_old) const;

  static constexpr double epsilon_ = 1.0e-8;
};

} // namespace opensn
