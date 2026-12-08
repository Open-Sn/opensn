// SPDX-FileCopyrightText: 2024 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#pragma once

#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep/fluds/fluds_common_data.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep/sweep.h"
#include <cstddef>
#include <cstdint>
#include <limits>
#include <map>
#include <memory>
#include <span>
#include <stdexcept>
#include <vector>

namespace opensn
{

class CBC_SPDS;

/**
 * Shared face-slot metadata for host CBC FLUDS.
 * The SPDS and mesh must outlive this object. Complete beta setup before you construct FLUDS
 * or query nonlocal slots.
 */
class CBC_FLUDSCommonData : public FLUDSCommonData
{
public:
  struct LaggedFace
  {
    std::uint64_t producer = 0;
    std::uint64_t consumer = 0;
    unsigned int producer_face = 0;
    unsigned int consumer_face = 0;
    std::uint32_t cell = 0;
    unsigned int face = 0;
    int peer = -1;
    std::size_t nodes = 0;
    std::size_t peer_index = 0;
    std::size_t node_offset = 0;
  };

  struct LaggedPeer
  {
    int rank;
    std::size_t nodes;
  };

  struct LaggedLayout
  {
    std::vector<LaggedFace> local;
    std::vector<LaggedFace> incoming;
    std::vector<LaggedFace> outgoing;
    std::vector<LaggedPeer> sources;
    std::vector<LaggedPeer> destinations;
    std::size_t local_nodes = 0;
  };

  /// Build the delayed layout shared by host and device CBC.
  static LaggedLayout BuildLaggedLayout(const CBC_SPDS& spds, const FLUDSCommonData& common);

  /// Hash a host or device delayed angular flux layout in its restart order.
  static std::uint64_t HashLaggedLayout(const CBC_SPDS& spds,
                                        const LaggedLayout& layout,
                                        std::size_t angles,
                                        std::size_t groups);

  /// Hash the old angular flux layout in its restart order.
  std::uint64_t GetDelayedLayoutIdentifier(std::size_t angles, std::size_t groups) const;

  /// Slot metadata for a delayed local incoming face.
  struct DelayedLocalFaceInfo
  {
    /// Offset in face nodes in the delayed local bank.
    std::size_t slot_address = 0;
    /// Number of nodes on the delayed local face.
    std::size_t num_face_nodes = 0;
  };

  /// Slot metadata for a delayed nonlocal incoming face.
  struct DelayedNonlocalFaceInfo
  {
    /// Index in the list of delayed source ranks.
    std::size_t prelocI = 0;
    /// Offset in face nodes in the delayed receive bank for prelocI.
    std::size_t slot_address = 0;
    /// Number of nodes on the delayed nonlocal face.
    std::size_t num_face_nodes = 0;
  };

  /// A delayed incoming face of a local cell, with the place of its values in the delayed banks.
  struct DelayedIncomingFace
  {
    /// Offset in face nodes in the delayed bank.
    std::uint64_t slot_address = 0;
    /// Local ID of the reading (downwind) cell.
    std::uint32_t cell_local_id = 0;
    /// Incoming face index in that cell.
    std::uint32_t face = 0;
    /// Index in the list of delayed source ranks, or -1 for the delayed local bank.
    std::int32_t prelocI = -1;
  };

  /**
   * Exchange nonlocal face slots and finalize the metadata.
   * All ranks in mpi_comm call this function after local construction, in the same SPDS order.
   *
   * \throw std::logic_error If setup is complete, an exchange count is too large, or a received
   * record is invalid or disagrees with the sweep graph.
   */
  void FinalizeBeta();

  /**
   * Finalize the face slots from exchanged records without MPI calls.
   * Group records by destination rank. Each face has four uint64_t fields.
   *
   * - Global ID of the downwind cell.
   * - Index of the incoming face.
   * - Receive slot or lagged node offset.
   * - Delayed flag (0 or 1).
   *
   * Include each outgoing nonlocal face once with the delayed flag from the SPDS.
   * This overload has no receiver slot count. The caller supplies ordinary slots below the
   * receiver's total ordinary slot count. An out-of-range slot raises std::logic_error during
   * message decoding in the first sweep. The MPI sweep aborts if this error occurs.
   * If a setup check fails, the metadata stays unfinalized.
   *
   * \param downstream_slot_records Complete incoming face records from all destination ranks.
   * \throw std::logic_error If setup is complete or a record count, endpoint, slot, flag, or
   * delayed classification is invalid, missing, or repeated.
   */
  void
  InitializeBetaElements(const std::map<int, std::vector<std::uint64_t>>& downstream_slot_records);

  /**
   * Require finalized face metadata before allocating angular values.
   *
   * \throw std::logic_error If beta setup is incomplete.
   */
  void CheckFinalized() const
  {
    if (not finalized_)
      throw std::logic_error("Finalize CBC FLUDS common data before use.");
  }

  /// Return the layout of delayed faces and peers for this ordering.
  const LaggedLayout& GetLaggedLayout() const { return lagged_layout_; }

  const auto& GetDelayedSendSwaps(std::size_t peer) const { return delayed_send_swaps_[peer]; }

  /**
   * Return the send metadata for a delayed nonlocal outgoing face.
   *
   * \param cell Local upwind cell ID.
   * \param face Outgoing face index in that cell.
   * \return Face metadata that this common-data object owns.
   */
  const LaggedFace& GetDelayedNonlocalOutgoingFace(std::uint32_t cell, unsigned int face) const;

  /// Return the number of ordinary incoming nonlocal faces.
  std::size_t NumIncomingFaces() const { return num_incoming_faces_; }

  /// Return the number of delayed incoming nonlocal face slots.
  std::size_t GetNumDelayedIncomingFaces() const { return lagged_layout_.incoming.size(); }

  /**
   * Return the delayed incoming faces of local cells, local and nonlocal, in local cell order and
   * then face order.
   *
   * \return Faces that this common-data object owns, final after construction.
   */
  const std::vector<DelayedIncomingFace>& GetDelayedIncomingFaces() const
  {
    return delayed_incoming_faces_;
  }

  /// Return the total number of delayed local face nodes.
  std::size_t GetNumDelayedLocalFaceNodes() const { return lagged_layout_.local_nodes; }

  /// Return the number of nodes in the ordinary slot bank.
  std::size_t GetTotalOrdinaryFaceSlotNodes() const noexcept
  {
    return total_ordinary_face_slot_nodes_;
  }

  /**
   * Return the planned slot offset for a face.
   * If the SPDS supplies a local-only plan, FLUDS assigns separate offsets for received faces.
   *
   * \param cell_local_id Local cell ID.
   * \param face_id Face index in that cell.
   * \return Offset in face nodes in the ordinary bank, or INVALID_FACE_SLOT for faces outside
   * the plan.
   */
  std::size_t GetFaceSlotNodeOffset(std::uint32_t cell_local_id,
                                    unsigned int face_id) const noexcept
  {
    const auto offset = face_slot_node_offsets_[face_offsets_[cell_local_id] + face_id];
    return offset == std::numeric_limits<std::uint32_t>::max() ? INVALID_FACE_SLOT : offset;
  }

  /**
   * Check whether a cell face reads lagged local incoming angular flux.
   *
   * \param cell_local_id Local cell ID.
   * \param face_id Face index in that cell.
   * \return True for a delayed local incoming face.
   */
  bool IsDelayedLocalIncomingFace(std::uint32_t cell_local_id, unsigned int face_id) const;

  /**
   * Check whether a cell face writes lagged local outgoing angular flux.
   *
   * \param cell_local_id Local cell ID.
   * \param face_id Face index in that cell.
   * \return True for a delayed local outgoing face.
   */
  bool IsDelayedLocalOutgoingFace(std::uint32_t cell_local_id, unsigned int face_id) const;

  /**
   * Check whether a cell face reads lagged nonlocal incoming angular flux.
   *
   * \param cell_local_id Local cell ID.
   * \param face_id Face index in that cell.
   * \return True for a delayed nonlocal incoming face.
   */
  bool IsDelayedNonlocalIncomingFace(std::uint32_t cell_local_id, unsigned int face_id) const;

  /**
   * Check whether a cell face writes lagged nonlocal outgoing angular flux.
   *
   * \param cell_local_id Local cell ID.
   * \param face_id Face index in that cell.
   * \return True for a delayed nonlocal outgoing face.
   */
  bool IsDelayedNonlocalOutgoingFace(std::uint32_t cell_local_id, unsigned int face_id) const;

  /**
   * Return metadata for a delayed local incoming face.
   *
   * \param cell_local_id Local downwind cell ID.
   * \param face_id Incoming face index in that cell.
   * \return Metadata valid for the lifetime of this common-data object.
   */
  const DelayedLocalFaceInfo& GetDelayedLocalFace(std::uint32_t cell_local_id,
                                                  unsigned int face_id) const;

  /**
   * Return metadata for a delayed nonlocal incoming face.
   *
   * \param cell_local_id Local downwind cell ID.
   * \param face_id Incoming face index in that cell.
   * \return Metadata valid for the lifetime of this common-data object.
   */
  const DelayedNonlocalFaceInfo& GetDelayedNonlocalFaceByLocalFace(std::uint32_t cell_local_id,
                                                                   unsigned int face_id) const;

  /**
   * Return metadata for a delayed nonlocal receive slot.
   *
   * \param delayed_face_slot Valid delayed receive slot.
   * \return Metadata valid for the lifetime of this common-data object.
   */
  const DelayedNonlocalFaceInfo& GetDelayedNonlocalFaceBySlot(std::size_t delayed_face_slot) const;

  /**
   * Return the incoming nonlocal face slot for a local face.
   *
   * \param cell_local_id Local cell ID.
   * \param face_id Local face ID.
   * \return Incoming face slot or `INVALID_FACE_SLOT`.
   */
  std::size_t IncomingFaceSlot(std::uint32_t cell_local_id, unsigned int face_id) const;

  /**
   * Return the receive slot on the downwind rank for an ordinary nonlocal outgoing face.
   *
   * \param cell_local_id Local cell ID.
   * \param face_id Local face ID.
   * \return Downstream incoming face slot or `INVALID_FACE_SLOT`.
   */
  std::size_t OutgoingFaceSlot(std::uint32_t cell_local_id, unsigned int face_id) const;

  /**
   * Return the SPDS successor index for an ordinary nonlocal outgoing face.
   *
   * \param cell_local_id Local cell ID.
   * \param face_id Local face ID.
   * \return Index in the ordinary successor list, or `INVALID_PEER_INDEX`.
   */
  std::size_t OutgoingPeerIndex(std::uint32_t cell_local_id, unsigned int face_id) const;

  /**
   * Return the local cell associated with an incoming face slot.
   *
   * \param incoming_face_slot Incoming face slot.
   * \return Local cell ID associated with the incoming face slot.
   */
  std::uint32_t IncomingFaceCell(std::size_t incoming_face_slot) const;

private:
  // A rank has at most UINT32_MAX local faces. Valid slots and peer indices are smaller.
  static constexpr std::uint32_t INVALID_COMPACT_FACE_INDEX =
    std::numeric_limits<std::uint32_t>::max();

  /// Independent delayed-flux classifications for a local cell face.
  enum DelayedFaceFlag : std::uint8_t
  {
    LOCAL_INCOMING = 1U << 0U,
    LOCAL_OUTGOING = 1U << 1U,
    NONLOCAL_INCOMING = 1U << 2U,
    NONLOCAL_OUTGOING = 1U << 3U
  };

  CBC_FLUDSCommonData(const SPDS& spds,
                      const std::vector<CellFaceNodalMapping>& grid_nodal_mappings,
                      const CBC_FLUDSCommonData* reversed);
  void BuildOrdinaryFaceSlotPlan(const CBC_SPDS& spds,
                                 std::size_t num_ordinary_local_faces,
                                 const CBC_FLUDSCommonData* reversed);
  void SetTotalOrdinaryFaceSlotNodes(const CBC_SPDS& spds, std::uint64_t total);

  /// Number of ordinary incoming nonlocal faces.
  std::size_t num_incoming_faces_;
  /// Number of outgoing nonlocal faces, including delayed faces.
  std::size_t num_outgoing_faces_;
  /// Whether the object completed the nonlocal face-slot exchange.
  bool finalized_ = false;
  LaggedLayout lagged_layout_;
  /// Borrowed SPDS offsets into arrays indexed by local face.
  const std::vector<std::uint32_t>& face_offsets_;
  /// Local-face-indexed incoming slots.
  std::vector<std::uint32_t> incoming_face_slots_;
  /// Slot-indexed local cells associated with received face psi.
  std::vector<std::uint32_t> incoming_face_cells_;
  /// Local-face-indexed downstream incoming slots.
  std::vector<std::uint32_t> outgoing_face_slots_;
  /// Ordinary successor peer indices by local face.
  std::vector<std::uint32_t> outgoing_peer_indices_;
  /// Incoming face-slot records grouped by upstream location.
  std::map<int, std::vector<std::uint64_t>> incoming_slot_records_by_upstream_location_;

  void
  InitializeBetaElements(const std::map<int, std::vector<std::uint64_t>>& downstream_slot_records,
                         const std::map<int, std::uint64_t>& downstream_slot_limits);
  /**
   * Outgoing face counts by destination rank.
   * These counts set the size of the setup exchange.
   */
  std::map<int, std::size_t> outgoing_face_counts_by_location_;
  /**
   * Record indices for delayed faces.
   * The face classification selects the record. The face count bounds the index.
   */
  std::vector<std::uint32_t> delayed_incoming_indices_;
  /// Metadata for delayed local incoming faces.
  std::vector<DelayedLocalFaceInfo> delayed_local_faces_;
  /// Metadata for delayed nonlocal incoming faces, by receiving slot.
  std::vector<DelayedNonlocalFaceInfo> delayed_nonlocal_face_info_by_slot_;
  std::vector<std::uint32_t> delayed_outgoing_indices_;
  std::vector<std::vector<std::pair<std::size_t, std::size_t>>> delayed_send_swaps_;
  /// Flags for delayed-face classification, by local face.
  std::vector<std::uint8_t> delayed_face_flags_;
  /// Delayed incoming faces of local cells (24 bytes per face).
  std::vector<DelayedIncomingFace> delayed_incoming_faces_;
  /// Total number of nodes in the ordinary face slot bank.
  std::uint32_t total_ordinary_face_slot_nodes_ = 0;
  /// Slot offsets in face nodes, by cell face.
  std::unique_ptr<std::uint32_t[]> face_slot_node_offsets_;

public:
  /**
   * Construct local face metadata without MPI calls.
   *
   * If `reversed` has the opposite orientation on every ordinary local face, and neither ordering
   * has ordinary received faces, the result uses the ordinary slots of `reversed`. Each chain of
   * `reversed` is a valid chain in the opposite order, so the slot count and the bank size stay
   * the same. Otherwise the result solves its own plan.
   *
   * \param spds CBC sweep ordering that the result borrows.
   * \param grid_nodal_mappings Face-node mappings, which must outlive the result.
   * \param reversed Completed alpha metadata of a candidate opposite ordering, or nullptr.
   * \return Owned local metadata. Complete beta setup before you construct FLUDS.
   */
  static std::unique_ptr<CBC_FLUDSCommonData>
  MakeAlpha(const SPDS& spds,
            const std::vector<CellFaceNodalMapping>& grid_nodal_mappings,
            const CBC_FLUDSCommonData* reversed = nullptr);

  /**
   * Find an earlier ordering with the opposite orientation on every cell face.
   * Parallel faces must stay parallel. Equal orientation hashes select the candidates. A complete
   * comparison confirms each match.
   *
   * \param orderings Orderings on the same grid.
   * \return For each ordering, the index of an earlier ordering that is not itself a match, or
   * the index of the ordering.
   */
  static std::vector<std::size_t> FindReversedOrderings(std::span<const CBC_SPDS* const> orderings);

  /**
   * Take the ordinary local slots of the opposite ordering.
   *
   * \param offsets Face ID or slot offset by cell face, or the maximum value for a face outside
   * the bank. On success, the slot offset of each ordinary local face of the opposite ordering.
   * \param orientations Face orientations of this ordering, by cell face.
   * \param reversed_offsets Slot offsets of the opposite ordering, by cell face.
   * \param reversed_orientations Face orientations of the opposite ordering, by cell face.
   * \return True if each ordering has the same ordinary local faces in opposite directions.
   * Otherwise false, with `offsets` unchanged.
   */
  static bool CopyReversedLocalFaceSlots(std::span<std::uint32_t> offsets,
                                         std::span<const FaceOrientation> orientations,
                                         std::span<const std::uint32_t> reversed_offsets,
                                         std::span<const FaceOrientation> reversed_orientations);

  /// Marker for cell faces without a nonlocal slot.
  static constexpr std::size_t INVALID_FACE_SLOT = std::numeric_limits<std::size_t>::max();

  /// Marker for cell faces without an outgoing nonlocal peer.
  static constexpr std::size_t INVALID_PEER_INDEX = std::numeric_limits<std::size_t>::max();
};

} // namespace opensn
