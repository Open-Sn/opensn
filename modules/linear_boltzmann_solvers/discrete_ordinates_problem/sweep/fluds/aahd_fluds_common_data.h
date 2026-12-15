// SPDX-FileCopyrightText: 2025 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#pragma once

#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep/fluds/fluds_common_data.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep/fluds/aahd_structs.h"
#include <cstddef>
#include <cstdint>
#include <ostream>
#include <limits>
#include <map>
#include <memory>
#include <stdexcept>
#include <string>
#include <vector>

namespace opensn
{

class AAHD_AngleSet;
class Mesh;
class SpatialDiscretization;
class SweepBoundary;

/**
 * Flat numbering of the face nodes of the local cells: cell by local index, then face, then face
 * node, with the face node counts of the spatial discretization. It is the order of the node
 * indexes that AAHD_FLUDSCommonData copies to the device. It depends only on the mesh and the
 * discretization, so the common data of every sweep ordering share one.
 */
class AAHD_FaceNodeLayout
{
public:
  AAHD_FaceNodeLayout(const Mesh& grid, const SpatialDiscretization& sdm);

  /// Number of face nodes of all local cells.
  std::size_t GetNumFaceNodes() const { return face_node_offsets_.back(); }
  /// Position of the first face node of a local cell.
  std::uint64_t GetCellOffset(std::uint32_t cell_local_id) const
  {
    return face_node_offsets_[cell_face_offsets_[cell_local_id]];
  }
  /// Number of face nodes of a local cell, over all its faces.
  std::uint64_t GetNumCellFaceNodes(std::uint32_t cell_local_id) const
  {
    return face_node_offsets_[cell_face_offsets_[cell_local_id + 1]] - GetCellOffset(cell_local_id);
  }
  /**
   * Get the position of a face node.
   * \param node Local cell, face, and face node.
   * \return Index of the node among all face nodes of the local cells.
   * \throw std::out_of_range If the cell layout does not contain the node.
   */
  std::size_t GetIndex(const FaceNode& node) const
  {
    const auto first_face = cell_face_offsets_.at(node.GetCellIndex());
    const auto face = first_face + node.GetFaceIndex();
    const auto end = cell_face_offsets_.at(static_cast<std::size_t>(node.GetCellIndex()) + 1);
    if (face >= end or
        node.GetFaceNodeIndex() >= face_node_offsets_[face + 1] - face_node_offsets_[face])
      throw std::out_of_range("Device AAH: node " + std::to_string(node.GetFaceNodeIndex()) +
                              " of face " + std::to_string(node.GetFaceIndex()) + " of cell " +
                              std::to_string(node.GetCellIndex()) + " is outside the cell layout.");
    return face_node_offsets_[face] + node.GetFaceNodeIndex();
  }

private:
  /// Position in face_node_offsets_ of the first face of each local cell, and the face count last.
  std::vector<std::uint64_t> cell_face_offsets_;
  /// Position of the first node of each face, and the face node count last.
  std::vector<std::uint64_t> face_node_offsets_;
};

/// An incoming face node of a local cell that reads delayed angular fluxes.
struct AAHD_DelayedIncomingNode
{
  /// Local ID of the reading (downwind) cell.
  std::uint32_t cell_local_id = 0;
  /// Face index in the reading cell.
  std::uint32_t face = 0;
  /// Face node index on that face.
  std::uint32_t face_node = 0;
  /// Index of the delayed predecessor location, or -1 for a cycle within this location.
  int location = -1;
  /// Index of the node in the delayed storage of its location.
  std::uint64_t node = 0;
};

/**
 * Random-access stack based FLUDS.
 */
class AAHD_FLUDSCommonData : public FLUDSCommonData
{
public:
  /**
   * Constructor from SPDS and grid nodal mappings.
   * Initialize the index of every face node of the grid. Once created, the indexes
   * are utilized by the AAHD_FLUDS to access the correct location in the flux storage arrays.
   * The layout numbers the face nodes; it must be built from the same mesh and discretization.
   */
  AAHD_FLUDSCommonData(const SPDS& spds,
                       const std::vector<CellFaceNodalMapping>& grid_nodal_mappings,
                       const SpatialDiscretization& sdm,
                       std::shared_ptr<const AAHD_FaceNodeLayout> layout);

  /**
   * Get the index of a face node. A node that has none, such as a node of a face parallel to the
   * sweep direction, gets an undefined index.
   */
  AAHD_NodeIndex GetNodeIndex(const FaceNode& node) const
  {
    return node_indexes_[layout_->GetIndex(node)];
  }

  /// \name Size getters
  /// \{
  /// Get size of the local face node stack.
  std::size_t GetLocalNodeStackSize() const { return local_node_stack_size_; }
  /// Get size of the delayed local face node stack.
  std::size_t GetNumDelayedLocalNodes() const { return delayed_local_node_stack_size_; }
  /// Get sizes of the incoming non-local face node banks.
  const std::vector<std::size_t>& GetNumNonLocalIncomingNodes() const
  {
    return nonlocal_incoming_node_sizes_;
  }
  /// Get offsets of the incoming non-local face node banks for each location.
  const std::vector<std::size_t>& GetNonLocalIncomingNodeOffsets() const
  {
    return nonlocal_incoming_node_offsets_;
  }
  /// Get sizes of the delayed incoming non-local face node banks.
  const std::vector<std::size_t>& GetNumNonLocalDelayedIncomingNodes() const
  {
    return nonlocal_delayed_incoming_node_sizes_;
  }
  /// Get offsets of the delayed incoming non-local face node banks for each location.
  const std::vector<std::size_t>& GetNonLocalDelayedIncomingNodeOffsets() const
  {
    return nonlocal_delayed_incoming_node_offsets_;
  }
  /**
   * Get the incoming face nodes of local cells that read delayed angular fluxes, ordered by local
   * cell, face and face node.
   */
  const std::vector<AAHD_DelayedIncomingNode>& GetDelayedIncomingNodes() const
  {
    return delayed_incoming_nodes_;
  }
  /// Get sizes of the outgoing non-local face node banks.
  const std::vector<std::size_t>& GetNumNonLocalOutgoingNodes() const
  {
    return nonlocal_outgoing_node_sizes_;
  }
  /// Get offsets of the outgoing non-local face node banks for each location.
  const std::vector<std::size_t>& GetNonLocalOutgoingNodeOffsets() const
  {
    return nonlocal_outgoing_node_offsets_;
  }
  /// \}

  /// Get pointer to indexes on device.
  const std::uint64_t* GetDeviceIndex() const { return device_node_indexes_; }

  /// Append an associated angle set pointer.
  void AddAssociatedAngleSet(AAHD_AngleSet* as) const { associated_anglesets_.push_back(as); }

  /// Update the node indexes with boundary data and transfer all data to device.
  void UpdateBoundaryAndSyncWithDevice(
    const SpatialDiscretization& sdm,
    const std::map<uint64_t, std::shared_ptr<SweepBoundary>>& boundaries);

  /// Destructor.
  ~AAHD_FLUDSCommonData() override;

protected:
  /// Set the index of a face node unless it already has one.
  void SetNodeIndexIfUndefined(const FaceNode& node, const AAHD_NodeIndex& index)
  {
    auto& slot = node_indexes_[layout_->GetIndex(node)];
    if (slot.IsUndefined())
      slot = index;
  }
  /// Set the index of a face node.
  void SetNodeIndex(const FaceNode& node, const AAHD_NodeIndex& index)
  {
    node_indexes_[layout_->GetIndex(node)] = index;
  }

  /// Numbering of the face nodes, shared with the common data of the other sweep orderings.
  std::shared_ptr<const AAHD_FaceNodeLayout> layout_;
  /// Index of each face node in its bank, in the order of the layout.
  std::vector<AAHD_NodeIndex> node_indexes_;
  /// List of anglesets associated to this sweep ordering.
  mutable std::vector<AAHD_AngleSet*> associated_anglesets_;

  /// \name Allocation sizes
  /// \{
  /// Size of the local face node stack.
  std::size_t local_node_stack_size_ = 0;
  /// Size of the delayed local face node vector.
  std::size_t delayed_local_node_stack_size_ = 0;
  /// Size of the incoming non-local face nodes.
  std::vector<std::size_t> nonlocal_incoming_node_sizes_;
  /// Offset of each location to its incoming non-local face nodes.
  std::vector<std::size_t> nonlocal_incoming_node_offsets_;
  /// Size of the delayed incoming non-local face nodes.
  std::vector<std::size_t> nonlocal_delayed_incoming_node_sizes_;
  /// Offset of each location to its delayed incoming non-local face nodes.
  std::vector<std::size_t> nonlocal_delayed_incoming_node_offsets_;
  /// Size of the outgoing non-local face nodes.
  std::vector<std::size_t> nonlocal_outgoing_node_sizes_;
  /// Offset of each location to its outgoing non-local face nodes.
  std::vector<std::size_t> nonlocal_outgoing_node_offsets_;
  /// \}

  /// Incoming face nodes of local cells that read delayed angular fluxes.
  std::vector<AAHD_DelayedIncomingNode> delayed_incoming_nodes_;

  /// \name Device storage for node indexes
  /// \{
  /**
   * Owner of the device storage for node indexes.
   *
   * In GPU builds, CopyFlattenNodeIndexToDevice() sets it to a
   * caribou::DeviceMemory<std::uint64_t>. caribou frees the memory and removes its bytes from the
   * device memory count when the last owner is released. The type is erased so that CPU-only builds
   * can compile this header without caribou.
   */
  std::shared_ptr<void> device_node_indexes_memory_;
  /// Device storage for node indexes. Non-owning pointer into device_node_indexes_memory_.
  std::uint64_t* device_node_indexes_ = nullptr;
  /// Copy the node indexes, with the offset and face node count of each cell, to device.
  void CopyFlattenNodeIndexToDevice();
  /// \}

  /// \name Index construction methods for each type of face nodes
  /// \{
  /// Compute the local face node stack for non delayed local face nodes.
  void ComputeNodeIndexForNonDelayedLocalFaces(const SpatialDiscretization& sdm);
  /// Compute the indexes for FAS face nodes.
  void ComputeNodeIndexForDelayedLocalFaces(const SpatialDiscretization& sdm);
  /// Compute the indexes for non-local face nodes.
  void ComputeNodeIndexForNonLocalFaces(const SpatialDiscretization& sdm);
  /// Compute the index for parallel faces.
  void ComputeNodeIndexForParallelFaces(const SpatialDiscretization& sdm);
  /// List the incoming face nodes of local cells that read delayed angular fluxes.
  void ComputeDelayedIncomingNodes();
  /// Compute the indexes for boundary face nodes.
  void ComputeNodeIndexForBoundaryFaces(
    const SpatialDiscretization& sdm,
    const std::map<uint64_t, std::shared_ptr<SweepBoundary>>& boundaries);
  /// \}

  /// Deallocate memory for flatten node indexes on device.
  void DeallocateDeviceMemory();
};

} // namespace opensn
