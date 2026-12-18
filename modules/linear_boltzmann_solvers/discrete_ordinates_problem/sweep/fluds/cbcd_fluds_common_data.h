// SPDX-FileCopyrightText: 2025 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#pragma once

#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep/fluds/cbc_fluds_common_data.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep/fluds/cbcd_structs.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep/fluds/fluds_common_data.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep/spds/spds.h"
#include "caribou/main.hpp"
#include <cstdint>
#include <limits>
#include <memory>
#include <span>
#include <utility>
#include <vector>

namespace crb = caribou;

namespace opensn
{

class SpatialDiscretization;
class CBC_SPDS;

/// Direction of angular flux at a face in a sweep ordering.
enum class FaceDirection
{
  INCOMING,
  OUTGOING
};

/**
 * Device face-node permutations in SPDS incidence order, shared by all orderings of a grid.
 * A rank with varying face counts prefixes the table with one face offset per cell.
 */
struct CBCD_FaceNodeLayout
{
  /**
   * Face-node layout and nodal mappings shared by CBCD sweep orderings.
   * \param spds Sweep ordering that provides the mesh.
   * \param mappings Nodal mappings for local cell faces.
   * \param sdm Spatial discretization that provides cell and face node counts.
   */
  CBCD_FaceNodeLayout(const CBC_SPDS& spds,
                      const std::vector<CellFaceNodalMapping>& mappings,
                      const SpatialDiscretization& sdm);

  const Mesh* grid;
  crb::DeviceMemory<std::uint64_t> table;
  std::uint32_t faces_per_cell = 0;
};

/**
 * Immutable indexing and communication metadata for device CBC FLUDS.
 *
 * Each distinct ordering stores one 64-bit entry per cell face. All orderings index the same
 * mesh table of packed face-node positions. Each angle set owns its local flux
 * bank. For a chain that reuses an ordinary receive range, the bank stores one address after its
 * private and local lagged values. The first cell of the chain writes the address from its launch
 * data. Each angle set also stores boundary addresses by face. An outgoing boundary address has a
 * node stride only if the face has more than one node.
 *
 * The SPDS and nodal mappings must outlive this object and its FLUDS.
 */
class CBCD_FLUDSCommonData : public FLUDSCommonData
{
public:
  /**
   * Ordinary local slots of an ordering without ordinary receives. The setup keeps them while it
   * builds the opposite ordering, and then releases them.
   */
  struct LocalFaceSlots
  {
    /// The ordering of the slots, or null if no ordering stored its slots.
    const CBC_SPDS* spds = nullptr;
    /// Slot node offset by cell face, or the maximum value for a face outside the bank.
    std::vector<std::uint32_t> offsets;
    std::size_t nodes = 0;
  };

  /**
   * Build the metadata and upload the face table during collective runtime setup.
   * Use the checked neighbor data during construction only.
   * Angle sets with this ordering share the table in all groupsets.
   *
   * \param spds Sweep ordering for this metadata.
   * \param grid_nodal_mappings Face-to-cell node mappings, by local cell.
   * \param sdm Spatial discretization that provides face-node layouts.
   * \param neighbors Checked face neighbors used during construction.
   * \param local_slots Optional. If it holds the slots of the opposite ordering, this ordering
   * uses them when neither ordering has ordinary receives and both have the same ordinary local
   * faces. Otherwise this ordering plans its own slots and, without ordinary receives, stores
   * them in `local_slots`.
   * \param mesh_layout Shared permutations for this grid and discretization.
   */
  CBCD_FLUDSCommonData(const SPDS& spds,
                       const std::vector<CellFaceNodalMapping>& grid_nodal_mappings,
                       const SpatialDiscretization& sdm,
                       const SPDSFaceNeighborInfoVec& neighbors,
                       LocalFaceSlots* local_slots,
                       std::shared_ptr<const CBCD_FaceNodeLayout> mesh_layout);

  /**
   * Share the layout of a representative ordering with the same faces, cuts, and cell order.
   *
   * \param spds Sweep ordering for this metadata.
   * \param grid_nodal_mappings Face-to-cell node mappings, by local cell.
   * \param representative Metadata that owns the compatible layout.
   */
  CBCD_FLUDSCommonData(const SPDS& spds,
                       const std::vector<CellFaceNodalMapping>& grid_nodal_mappings,
                       const CBCD_FLUDSCommonData& representative)
    : FLUDSCommonData(spds, grid_nodal_mappings),
      mesh_layout_(representative.mesh_layout_),
      layout_(representative.layout_)
  {
  }

  /// Return the number of incoming nonlocal face nodes.
  std::size_t GetNumIncomingNonlocalNodes() const { return layout_->num_incoming_nonlocal_nodes_; }

  /// Return the number of incoming nonlocal faces.
  std::size_t GetNumIncomingNonlocalFaces() const
  {
    return layout_->incoming_nonlocal_faces_.size();
  }

  /// Return the number of outgoing nonlocal faces.
  std::size_t GetNumOutgoingNonlocalFaces() const
  {
    return layout_->outgoing_nonlocal_faces_.size();
  }

  /// Return the incoming boundary faces in local-cell and face order.
  const std::vector<CBCD_BoundaryFace>& GetIncomingBoundaryFaces() const
  {
    return layout_->incoming_boundary_faces_;
  }

  /// Return the outgoing boundary faces in local-cell and face order.
  const std::vector<CBCD_BoundaryFace>& GetOutgoingBoundaryFaces() const
  {
    return layout_->outgoing_boundary_faces_;
  }

  /// Return the number of 64-bit entries for the outgoing boundary addresses.
  std::size_t GetNumOutgoingBoundaryWords() const { return layout_->num_outgoing_boundary_words_; }

  /// Return the outgoing nonlocal faces in local-cell and face order.
  const std::vector<CBCD_OutgoingNonlocalFace>& GetOutgoingNonlocalFaces() const
  {
    return layout_->outgoing_nonlocal_faces_;
  }

  /**
   * Borrow a host span of a source partition's incoming faces until destruction.
   * Both peers order these faces by downwind cell global ID and face index.
   */
  std::span<const CBCD_IncomingNonlocalFace>
  GetIncomingNonlocalFacesFromSource(std::size_t source_partition_index) const
  {
    const auto begin = layout_->source_to_incoming_face_offsets_[source_partition_index];
    const auto end = layout_->source_to_incoming_face_offsets_[source_partition_index + 1];
    return {layout_->incoming_nonlocal_faces_.data() + begin, end - begin};
  }

  /**
   * Return the first outgoing face index for a local cell in cell and face order.
   * Pass the local cell count for the final offset.
   */
  std::uint32_t GetOutgoingNonlocalFaceBegin(std::uint64_t cell_local_id) const
  {
    return layout_->cell_to_outgoing_nonlocal_face_offsets_[cell_local_id];
  }

  /**
   * Return the first incoming face index for a local cell in cell and face order.
   * Pass the local cell count for the final offset.
   */
  std::uint32_t GetIncomingNonlocalFaceBegin(std::uint64_t cell_local_id) const
  {
    return layout_->cell_to_incoming_nonlocal_face_offsets_[cell_local_id];
  }

  std::size_t GetNumLocalCells() const
  {
    return layout_->cell_to_outgoing_nonlocal_face_offsets_.size() - 1;
  }

  /// Return destination partitions indexed by `CBCD_OutgoingNonlocalFace::destination_index`.
  const std::vector<int>& GetDestinationPartitions() const
  {
    return layout_->destination_partitions_;
  }

  const std::vector<int>& GetIncomingSourcePartitions() const
  {
    return layout_->incoming_source_partitions_;
  }

  /// Borrow the device mesh table for the lifetime of this common data.
  const CBCD_FaceNodeLayout& GetFaceNodeLayout() const { return *mesh_layout_; }

  /// Return the device face words indexed by SPDS incidence.
  const std::uint64_t* GetDeviceIndex() const { return layout_->device_face_rows_.get(); }

  const CBC_FLUDSCommonData::LaggedLayout& GetLaggedLayout() const
  {
    return layout_->lagged_layout_;
  }

  /**
   * Count the nodes in the lagged remote receive layout.
   * \return Node count before multiplication by angles and groups.
   */
  std::size_t GetLaggedReceiveNodeCount() const
  {
    return layout_->lagged_receive_peer_offsets_.empty()
             ? 0
             : layout_->lagged_receive_peer_offsets_.back();
  }

  const std::vector<std::size_t>& GetLaggedReceivePeerOffsets() const
  {
    return layout_->lagged_receive_peer_offsets_;
  }

  /// Number of received chain addresses per angle set.
  std::size_t GetNumReceivedChains() const { return layout_->num_received_chains_; }

  /// Number of face nodes in the private and lagged ranges, before the chain addresses.
  std::size_t GetLocalBankNodes() const { return layout_->local_bank_nodes_; }

  /**
   * Get the start of the selected version of local lagged flux.
   * \param old Whether to address the old version.
   * \return Offset in node slots.
   */
  std::size_t GetLaggedLocalNodeOffset(bool old) const
  {
    return layout_->lagged_local_begin_ + (old ? 0 : layout_->lagged_layout_.local_nodes);
  }

  /// Return shared face indices in the order the GPU launch entries use.
  const std::vector<std::size_t>& GetLaggedRemoteFaceIndices(FaceDirection direction) const
  {
    return direction == FaceDirection::OUTGOING ? layout_->lagged_outgoing_indices_
                                                : layout_->lagged_incoming_indices_;
  }

  /**
   * Get the range of lagged remote faces for a local cell.
   * \param outgoing Whether to use outgoing faces.
   * \param cell Rank-local cell ID.
   * \return Start and end indices in the selected face layout.
   */
  std::pair<std::size_t, std::size_t> GetLaggedRemoteFaceRange(FaceDirection direction,
                                                               std::uint32_t cell) const;

private:
  static constexpr auto INVALID_LOCAL_SLOT = std::numeric_limits<std::uint32_t>::max();

  /**
   * Plan the ordinary local bank and assign its offsets to both incidences of each face.
   * Use the slots of the opposite ordering in `reversed` if its ordinary local faces match.
   */
  std::size_t BuildLocalFaceSlots(const CBC_SPDS& spds,
                                  std::vector<std::uint32_t>& slot_offsets,
                                  const LocalFaceSlots* reversed) const;

  /// Host layout and counts used to construct the device face rows.
  struct Layout
  {
    Layout(const CBCD_FLUDSCommonData& common,
           const CBC_SPDS& spds,
           const SpatialDiscretization& sdm,
           const SPDSFaceNeighborInfoVec& neighbors,
           LocalFaceSlots* local_slots);
    struct ClassifiedFaces;
    void BuildLaggedReceiveOffsets();
    ClassifiedFaces ClassifyFaces(const CBC_SPDS& spds,
                                  const SpatialDiscretization& sdm,
                                  const SPDSFaceNeighborInfoVec& neighbors,
                                  const std::vector<CellFaceNodalMapping>& grid_nodal_mappings,
                                  std::span<std::uint64_t> face_rows);
    void PlaceLaggedLocalFaces(const CBC_SPDS& spds, std::span<std::uint64_t> face_rows);
    void OrderPeerFaces(ClassifiedFaces& faces);
    void CopyFaceRowsToDevice(const std::vector<std::uint64_t>& face_rows);

    /// Number of node slots in the local face flux bank.
    std::size_t local_bank_nodes_ = 0;
    /// Number of words required by the outgoing boundary map.
    std::size_t num_outgoing_boundary_words_ = 0;
    /// Number of node slots for ordinary incoming nonlocal flux.
    std::size_t num_incoming_nonlocal_nodes_ = 0;
    /// Packed device rows describing face flux access.
    crb::DeviceMemory<std::uint64_t> device_face_rows_;
    /// Incoming boundary faces in the packed layout.
    std::vector<CBCD_BoundaryFace> incoming_boundary_faces_;
    /// Outgoing boundary faces in the packed layout.
    std::vector<CBCD_BoundaryFace> outgoing_boundary_faces_;
    /// CSR offsets of the incoming nonlocal faces indexed by local cell ID.
    std::vector<std::uint32_t> cell_to_incoming_nonlocal_face_offsets_;
    /// CSR offsets of the outgoing nonlocal faces indexed by local cell ID.
    std::vector<std::uint32_t> cell_to_outgoing_nonlocal_face_offsets_;
    /// Incoming nonlocal faces grouped by source partition, each group in source order.
    std::vector<CBCD_IncomingNonlocalFace> incoming_nonlocal_faces_;
    /// CSR offsets of incoming_nonlocal_faces_ indexed by source-partition index.
    std::vector<std::uint32_t> source_to_incoming_face_offsets_;
    /// Ordinary outgoing faces with a remote successor.
    std::vector<CBCD_OutgoingNonlocalFace> outgoing_nonlocal_faces_;
    /// Ranks that receive ordinary face flux from this rank.
    std::vector<int> destination_partitions_;
    /// Ranks that send ordinary face flux to this rank.
    std::vector<int> incoming_source_partitions_;
    /// Local and remote lagged face layout.
    CBC_FLUDSCommonData::LaggedLayout lagged_layout_;
    /// Number of chains that start with a remote receive.
    std::size_t num_received_chains_ = 0;
    /// First local lagged slot in the face flux layout.
    std::size_t lagged_local_begin_ = 0;
    /// Source offsets in the serialized remote lag, in nodes.
    std::vector<std::size_t> lagged_receive_peer_offsets_;
    /// Layout indices of incoming lagged faces.
    std::vector<std::size_t> lagged_incoming_indices_;
    /// Layout indices of outgoing lagged faces.
    std::vector<std::size_t> lagged_outgoing_indices_;
    /// Local cells with incoming lagged faces.
    std::vector<std::uint32_t> lagged_incoming_cells_;
    /// Local cells with outgoing lagged faces.
    std::vector<std::uint32_t> lagged_outgoing_cells_;
  };
  /// Face-node layout shared by sweep orderings on the mesh.
  std::shared_ptr<const CBCD_FaceNodeLayout> mesh_layout_;
  /// Packed face layout associated with this sweep ordering.
  std::shared_ptr<const Layout> layout_;
};

} // namespace opensn
