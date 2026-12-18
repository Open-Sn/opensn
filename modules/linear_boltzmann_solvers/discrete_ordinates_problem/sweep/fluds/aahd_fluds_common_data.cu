// SPDX-FileCopyrightText: 2025 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep/fluds/aahd_fluds_common_data.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep/angle_set/aahd_angle_set.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep/boundary/sweep_boundary.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep/spds/spds.h"
#include "framework/math/spatial_discretization/spatial_discretization.h"
#include "framework/mesh/mesh/mesh.h"
#include "caribou/main.hpp"
#include <cinttypes>

namespace crb = caribou;

namespace opensn
{

void
AAHD_FLUDSCommonData::UpdateBoundaryAndSyncWithDevice(
  const SpatialDiscretization& sdm,
  const std::map<uint64_t, std::shared_ptr<SweepBoundary>>& boundaries)
{
  ComputeNodeIndexForBoundaryFaces(sdm, boundaries);
  CopyFlattenNodeIndexToDevice();
  for (auto* angleset : associated_anglesets_)
  {
    angleset->CopyBoundaryOffsetToDevice();
  }
}

void
AAHD_FLUDSCommonData::ComputeNodeIndexForBoundaryFaces(
  const SpatialDiscretization& sdm,
  const std::map<uint64_t, std::shared_ptr<SweepBoundary>>& boundaries)
{
  std::uint64_t incremental_boundary_index = 0;
  const Mesh& grid = *(spds_.GetGrid());
  for (const auto& cell : grid.GetLocalCells())
  {
    for (std::uint32_t f = 0; f < cell->faces.size(); ++f)
    {
      const CellFace& face = cell->faces[f];
      const FaceOrientation& orientation = spds_.GetCellFaceOrientations()[cell->local_id][f];
      std::uint32_t num_face_nodes = sdm.GetCellMapping(*cell).GetNumFaceNodes(f);

      if (face.has_neighbor)
        continue;

      auto& boundary = *(boundaries.at(face.neighbor_id));
      if (orientation == FaceOrientation::INCOMING)
      {
        for (std::uint32_t fnode = 0; fnode < num_face_nodes; ++fnode)
        {
          FaceNode fn(cell->local_id, f, fnode);
          for (auto* angleset : associated_anglesets_)
          {
            std::uint64_t offset = boundary.GetOffsetToAngleset(fn, *angleset, false);
            angleset->AddBoundaryOffset(offset);
            if (boundary.DelayedAngularSlopeEnabled())
              angleset->AddBoundarySlopeOffset(
                offset + boundary.GetAngularSlopeShift(angleset->GetGroupsetID()));
          }
          SetNodeIndex(fn,
                       AAHD_NodeIndex(incremental_boundary_index,
                                      false,
                                      true,
                                      boundary.IsReflecting(),
                                      boundary.IsAngleDependent()));
          ++incremental_boundary_index;
        }
      }
      else if (orientation == FaceOrientation::OUTGOING && boundary.IsReflecting())
      {
        for (std::uint32_t fnode = 0; fnode < num_face_nodes; ++fnode)
        {
          FaceNode fn(cell->local_id, f, fnode);
          for (auto* angleset : associated_anglesets_)
          {
            std::uint64_t offset = boundary.GetOffsetToAngleset(fn, *angleset, true);
            angleset->AddBoundaryOffset(offset);
            if (boundary.DelayedAngularSlopeEnabled())
              angleset->AddBoundarySlopeOffset(
                offset + boundary.GetAngularSlopeShift(angleset->GetGroupsetID()));
          }
          SetNodeIndex(fn, AAHD_NodeIndex(incremental_boundary_index, true, true, true, true));
          ++incremental_boundary_index;
        }
      }
      else
      {
        for (std::uint32_t fnode = 0; fnode < num_face_nodes; ++fnode)
        {
          FaceNode fn(cell->local_id, f, fnode);
          SetNodeIndex(fn, AAHD_NodeIndex(0, true, true, false, false));
        }
      }
    }
  }
}

void
AAHD_FLUDSCommonData::CopyFlattenNodeIndexToDevice()
{
  // The device array starts with the offset and the face node count of each cell, by local index.
  // The offsets count from the start of the array, so they include these 2 * num_cells entries.
  // The node indexes follow, in the order of the layout.
  const auto num_cells = spds_.GetGrid()->GetLocalCellCount();
  const std::size_t header_size = 2 * num_cells;
  crb::HostVector<std::uint64_t> host_data(header_size + node_indexes_.size());
  for (std::uint32_t c = 0; c < num_cells; ++c)
  {
    const std::size_t entry = 2 * static_cast<std::size_t>(c);
    host_data[entry] = header_size + layout_->GetCellOffset(c);
    host_data[entry + 1] = layout_->GetNumCellFaceNodes(c);
  }
  for (std::size_t i = 0; i < node_indexes_.size(); ++i)
    host_data[header_size + i] = node_indexes_[i].GetCoreValue();
  // copy data to GPU
  DeallocateDeviceMemory();
  crb::DeviceMemory<std::uint64_t> device_mem_ptr(host_data.size());
  crb::copy(device_mem_ptr, host_data, host_data.size());
  device_node_indexes_ = device_mem_ptr.release();
}

void
AAHD_FLUDSCommonData::DeallocateDeviceMemory()
{
  if (device_node_indexes_)
  {
    crb::DeviceMemory<std::uint64_t> device_mem_ptr(device_node_indexes_);
    device_mem_ptr.reset();
    device_node_indexes_ = nullptr;
  }
}

} // namespace opensn
