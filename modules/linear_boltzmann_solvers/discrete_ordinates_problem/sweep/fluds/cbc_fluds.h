// SPDX-FileCopyrightText: 2024 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#pragma once

#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep/fluds/cbc_fluds_common_data.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep/fluds/fluds.h"
#include "framework/simd/simd_allocator.h"
#include <cstddef>
#include <cstdint>
#include <span>
#include <vector>

namespace opensn
{

/**
 * Host CBC FLUDS.
 *
 * For a CSDA problem, every bank and send buffer also holds the energy slopes. Each direction of a
 * face node then has the angular flux of all groups, followed by the energy slope of all groups.
 * GetDirectionStride returns the number of values for one direction. Messages carry both.
 */
class CBC_FLUDS : public FLUDS
{
public:
  /// Incoming nonlocal face psi and owning local cell.
  struct IncomingNonlocalPsi
  {
    /// Face psi storage.
    std::span<double> psi;
    /// Local cell associated with the received face data.
    std::uint32_t cell_local_id = 0;
  };

  /**
   * FLUDS for one host CBC angle set.
   * Each angle set owns its bank. Angle sets can share face metadata.
   *
   * \param num_groups Number of energy groups in the groupset.
   * \param num_angles Number of directions in the angle set.
   * \param common_data Finalized face metadata. The metadata and its SPDS must outlive this FLUDS.
   * \param csda_enabled Whether to store the energy slopes after the angular fluxes.
   */
  CBC_FLUDS(unsigned int num_groups,
            std::size_t num_angles,
            const CBC_FLUDSCommonData& common_data,
            bool csda_enabled = false);

  CBC_FLUDS(const CBC_FLUDS&) = delete;

  const CBC_FLUDSCommonData& GetCommonData() const;

  /// Number of values for one direction of a face node, including any energy slopes.
  std::size_t GetDirectionStride() const { return direction_stride_; }

  /// Number of values for one face node, over all directions of the angle set.
  std::size_t GetFaceNodeStride() const { return face_node_stride_; }

  /**
   * Return a pointer to the first group at an ordinary local incoming face node.
   * Wait for the upwind cell to finish. Read the values before another face reuses the slot.
   *
   * \param cell_local_id Local downwind cell ID.
   * \param face_id Incoming face index in the downwind cell.
   * \param face_node_mapped Face-node index in the upwind cell's node order.
   * \param as_ss_idx Direction index in the angle set.
   * \return Pointer to num_groups contiguous values that this FLUDS owns.
   */
  double* UpwindPsi(std::uint32_t cell_local_id,
                    unsigned int face_id,
                    unsigned int face_node_mapped,
                    std::size_t as_ss_idx) noexcept;

  /**
   * Return the old lagged angular flux at a delayed local face node.
   *
   * \param cell_local_id Local downwind cell ID.
   * \param face_id Incoming face index in the downwind cell.
   * \param face_node_mapped Face-node index in the upwind cell's node order.
   * \param as_ss_idx Angle-set subset index.
   * \return Pointer to the first group at this node and direction.
   */
  double* DelayedUpwindPsi(std::uint32_t cell_local_id,
                           unsigned int face_id,
                           unsigned int face_node_mapped,
                           std::size_t as_ss_idx);

  /**
   * Return a pointer to the first group at an ordinary local outgoing face node.
   * If a slot permits same-cell reuse, obey this rule for each direction and group. Read all
   * ordinary incoming values before the first outgoing write.
   *
   * \param cell_local_id Local upwind cell ID.
   * \param face_id Outgoing face index in the upwind cell.
   * \param face_node Face-node index in the upwind cell's node order.
   * \param as_ss_idx Direction index in the angle set.
   * \return Pointer to num_groups contiguous writable values that this FLUDS owns.
   */
  double* OutgoingPsi(std::uint32_t cell_local_id,
                      unsigned int face_id,
                      unsigned int face_node,
                      std::size_t as_ss_idx) noexcept;

  /**
   * Return writable storage for new lagged angular flux at a delayed local face node.
   * Use the downwind cell and face index with the upwind cell's node order.
   *
   * \param cell_local_id Local downwind cell ID.
   * \param face_id Incoming face index in the downwind cell.
   * \param face_node Face-node index in the upwind cell's node order.
   * \param as_ss_idx Angle-set subset index.
   * \return Writable pointer to the first group at this node and direction.
   */
  double* DelayedLocalOutgoingPsi(std::uint32_t cell_local_id,
                                  unsigned int face_id,
                                  unsigned int face_node,
                                  std::size_t as_ss_idx);

  /**
   * Return received nonlocal upwind face psi for a mapped face node.
   * Read it before the slot is reused by a later face or invalidated at sweep reset.
   *
   * \param incoming_face_slot Incoming nonlocal face slot.
   * \param face_node_mapped Mapped upwind face node.
   * \param as_ss_idx Angle-set subset index.
   * \return Received face psi, or nullptr if the slot has not been received this sweep epoch.
   */
  double*
  NLUpwindPsi(std::size_t incoming_face_slot, unsigned int face_node_mapped, std::size_t as_ss_idx);

  /**
   * Return the old lagged angular flux at a delayed nonlocal face node.
   *
   * \param info Delayed nonlocal face metadata.
   * \param face_node_mapped Face-node index in the downwind cell's node order.
   * \param as_ss_idx Direction index in the angle set.
   * \return Pointer to the first group at this node and direction.
   */
  double* DelayedNLUpwindPsi(const CBC_FLUDSCommonData::LaggedFace& info,
                             unsigned int face_node_mapped,
                             std::size_t as_ss_idx);

  /**
   * Return writable nonlocal outgoing face psi for a face node.
   *
   * \param psi_nonlocal_outgoing Nonlocal outgoing face storage.
   * \param face_node Face node.
   * \param as_ss_idx Angle-set subset index.
   * \return Writable face psi for the specified face node and angle subset.
   */
  double*
  NLOutgoingPsi(double* psi_nonlocal_outgoing, std::size_t face_node, std::size_t as_ss_idx);

  /**
   * Return writable send storage for a delayed nonlocal face in upwind node order.
   *
   * \param cell Local upwind cell ID.
   * \param face Outgoing face index in that cell.
   * \return Pointer to the first value in the face range that this FLUDS owns.
   */
  double* GetDelayedRemoteSendFace(std::uint32_t cell, unsigned int face);

  /**
   * Put a completed send range in downwind node order before an MPI send.
   *
   * \param peer Index in the delayed destination list.
   */
  void OrderDelayedRemoteSendRange(std::size_t peer);

  /**
   * Return outgoing lagged angular flux for one destination.
   *
   * \param peer Index in the delayed destination list.
   * \return View of the send range that this FLUDS owns.
   */
  std::span<const double> GetDelayedRemoteSendRange(std::size_t peer) const;

  std::uint64_t GetDelayedPsiLayoutIdentifier() const override;

  /// Advance the receive epoch. Keep the ordinary bank allocated between sweeps.
  void ClearLocalAndReceivePsi() override;

  /// Allocate the old and new banks for lagged angular flux on local faces.
  void AllocateDelayedLocalPsi() override;

  /// Allocate the old and new receive banks and the send ranges for delayed nonlocal faces.
  void AllocateDelayedPrelocIOutgoingPsi() override;

  /// Copy lagged angular flux on local faces from the old bank to the new bank.
  void SetDelayedLocalPsiOldToNew() override;

  /// Copy lagged angular flux on local faces from the new bank to the old bank.
  void SetDelayedLocalPsiNewToOld() override;

  /// Copy lagged angular flux on incoming nonlocal faces from the old bank to the new bank.
  void SetDelayedOutgoingPsiOldToNew() override;

  /// Copy lagged angular flux on incoming nonlocal faces from the new bank to the old bank.
  void SetDelayedOutgoingPsiNewToOld() override;

  /**
   * Add an isotropic nodal correction to new lagged angular flux.
   * Use the downwind cell's node order on local and nonlocal faces.
   * Apply the same correction to each direction in the angle set.
   *
   * \param correction Function of local cell ID, face, face node, and group index.
   */
  void CorrectNewDelayedAngularFlux(const DelayedFluxCorrection& correction) override;

  /**
   * Add a nodal value to the new lagged energy slopes, as CorrectNewDelayedAngularFlux does for the
   * angular flux. This function does nothing if the FLUDS has no energy slopes.
   *
   * \param correction Function of local cell ID, face, face node, and group index.
   */
  void AddToNewDelayedAngularSlope(const DelayedFluxCorrection& correction) override;

  /**
   * Tally the nodal inward partial current from lagged angular flux on local and nonlocal faces.
   * Sum \f$ -w_n (\Omega_n \cdot \hat{n}) \delta\psi_n \f$ over the directions in this angle set.
   * Use the outward normal of the receiving face. The tally uses only this rank's values.
   * If subtract_old is true, \f$\delta\psi_n\f$ is the new-bank value less the old-bank value.
   * Otherwise, \f$\delta\psi_n\f$ is the new-bank value.
   *
   * \param quadrature Groupset quadrature.
   * \param angle_indices Directions in the quadrature, in FLUDS storage order.
   * \param subtract_old Whether to subtract the old-bank value.
   * \param tally Function of local cell ID, face, face node, group index, and current.
   */
  void TallyDelayedIncomingCurrent(const AngularQuadrature& quadrature,
                                   const std::vector<std::uint32_t>& angle_indices,
                                   bool subtract_old,
                                   const DelayedCurrentTally& tally) const override;

  /**
   * Prepare incoming nonlocal face-psi storage and return the owning local cell.
   *
   * \param incoming_face_slot Incoming nonlocal face slot.
   * \param data_size Number of angular flux values. Use the expected size of this face slot.
   * \return Prepared face-psi storage and associated local cell ID.
   */
  IncomingNonlocalPsi PrepareIncomingNonlocalPsiBySlot(std::size_t incoming_face_slot,
                                                       std::size_t data_size);

  /// Make a face readable after all fragments have been written to its prepared storage.
  void PublishIncomingNonlocalPsi(std::size_t incoming_face_slot);

  /**
   * Return the number of values for an ordinary incoming nonlocal face, including energy slopes.
   *
   * \param cell_local_id Local downwind cell ID.
   * \param face_id Incoming face index in that cell.
   * \return Face-node count times the face-node stride.
   */
  std::size_t GetIncomingNonlocalPsiSize(std::uint32_t cell_local_id, unsigned int face_id) const;

private:
  /**
   * Compute the angular flux offset for a face node and angle.
   *
   * \param node Face node index.
   * \param as_ss_idx Angle index in the angle set.
   * \return Offset of the first group for this node and angle.
   */
  std::size_t AngularFluxOffset(std::size_t node, std::size_t as_ss_idx) const noexcept
  {
    return node * face_node_stride_ + as_ss_idx * direction_stride_;
  }

  /**
   * Add a nodal value to the new lagged values of each direction.
   *
   * \param correction Function of local cell ID, face, face node, and group index.
   * \param group_offset Offset of the first group in the values of a direction.
   */
  void AddToNewDelayedValues(const DelayedFluxCorrection& correction, std::size_t group_offset);

protected:
  std::vector<SimdVector<double>> delayed_remote_sends_;
  /**
   * Shared face metadata from the problem.
   * The problem keeps this metadata valid for the lifetime of this FLUDS.
   */
  const CBC_FLUDSCommonData& common_data_;
  /// Number of values for one direction of a face node.
  const std::size_t direction_stride_;
  /// Number of values for one face node.
  const std::size_t face_node_stride_;
  /// Slot bank for ordinary local faces and ordinary incoming nonlocal faces.
  SimdVector<double> ordinary_psi_data_;
  /// Ordinary bank offsets in doubles, indexed by logical receive ID.
  std::vector<std::size_t> incoming_nonlocal_psi_offsets_;
  /// Receive epoch for each nonlocal face slot.
  std::vector<std::uint32_t> incoming_psi_epoch_;
  /// Current receive epoch.
  std::uint32_t current_psi_epoch_ = 1;
  /// New bank for lagged angular flux on local faces.
  SimdVector<double> delayed_local_psi_;
  /// Old bank for lagged angular flux on local faces.
  SimdVector<double> delayed_local_psi_old_;
  /// New bank for lagged angular flux on incoming nonlocal faces, by delayed source rank.
  std::vector<SimdVector<double>> delayed_prelocI_outgoing_psi_;
  /// Old bank for lagged angular flux on incoming nonlocal faces, by delayed source rank.
  std::vector<SimdVector<double>> delayed_prelocI_outgoing_psi_old_;
};

inline const CBC_FLUDSCommonData&
CBC_FLUDS::GetCommonData() const
{
  return common_data_;
}

inline double*
CBC_FLUDS::UpwindPsi(std::uint32_t cell_local_id,
                     unsigned int face_id,
                     unsigned int face_node_mapped,
                     std::size_t as_ss_idx) noexcept
{
  const auto slot_node_offset = common_data_.GetFaceSlotNodeOffset(cell_local_id, face_id);
  const auto index = AngularFluxOffset(slot_node_offset + face_node_mapped, as_ss_idx);
  return &ordinary_psi_data_[index];
}

inline double*
CBC_FLUDS::DelayedUpwindPsi(std::uint32_t cell_local_id,
                            unsigned int face_id,
                            unsigned int face_node_mapped,
                            std::size_t as_ss_idx)
{
  const auto& info = common_data_.GetDelayedLocalFace(cell_local_id, face_id);
  const auto index = AngularFluxOffset(info.node_offset + face_node_mapped, as_ss_idx);
  return &delayed_local_psi_old_[index];
}

inline double*
CBC_FLUDS::OutgoingPsi(std::uint32_t cell_local_id,
                       unsigned int face_id,
                       unsigned int face_node,
                       std::size_t as_ss_idx) noexcept
{
  const auto slot_node_offset = common_data_.GetFaceSlotNodeOffset(cell_local_id, face_id);
  const auto index = AngularFluxOffset(slot_node_offset + face_node, as_ss_idx);
  return &ordinary_psi_data_[index];
}

inline double*
CBC_FLUDS::DelayedLocalOutgoingPsi(std::uint32_t cell_local_id,
                                   unsigned int face_id,
                                   unsigned int face_node,
                                   std::size_t as_ss_idx)
{
  const auto& info = common_data_.GetDelayedLocalFace(cell_local_id, face_id);
  const auto index = AngularFluxOffset(info.node_offset + face_node, as_ss_idx);
  return &delayed_local_psi_[index];
}

inline double*
CBC_FLUDS::NLUpwindPsi(std::size_t incoming_face_slot,
                       unsigned int face_node_mapped,
                       std::size_t as_ss_idx)
{
  if (incoming_face_slot == CBC_FLUDSCommonData::INVALID_FACE_SLOT or
      incoming_psi_epoch_[incoming_face_slot] != current_psi_epoch_)
    return nullptr;

  const auto slot_offset = incoming_nonlocal_psi_offsets_[incoming_face_slot];
  return &ordinary_psi_data_[slot_offset + AngularFluxOffset(face_node_mapped, as_ss_idx)];
}

inline double*
CBC_FLUDS::DelayedNLUpwindPsi(const CBC_FLUDSCommonData::LaggedFace& info,
                              unsigned int face_node_mapped,
                              std::size_t as_ss_idx)
{
  auto& psi = delayed_prelocI_outgoing_psi_old_[info.peer_index];
  const auto index = AngularFluxOffset(info.node_offset + face_node_mapped, as_ss_idx);
  return &psi[index];
}

inline double*
CBC_FLUDS::NLOutgoingPsi(double* psi_nonlocal_outgoing,
                         std::size_t face_node,
                         std::size_t as_ss_idx)
{
  return psi_nonlocal_outgoing + AngularFluxOffset(face_node, as_ss_idx);
}

} // namespace opensn
