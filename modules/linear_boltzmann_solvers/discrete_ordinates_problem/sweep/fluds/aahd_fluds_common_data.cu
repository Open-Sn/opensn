// SPDX-FileCopyrightText: 2025 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep/fluds/aahd_fluds_common_data.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep/angle_set/aahd_angle_set.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep/boundary/sweep_boundary.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep/spds/spds.h"
#include "framework/math/spatial_discretization/spatial_discretization.h"
#include "framework/mesh/mesh/mesh.h"
#include "framework/gpu/device_memory.h"
#include "caribou/main.hpp"
#include <algorithm>
#include <memory>
#include <utility>

namespace crb = caribou;

namespace opensn
{

void
AAHD_FLUDSCommonData::UpdateBoundaryAndSyncWithDevice(
  const SpatialDiscretization& sdm,
  const std::map<uint64_t, std::shared_ptr<SweepBoundary>>& boundaries)
{
  for (auto* angle_set : associated_anglesets_)
    angle_set->ClearBoundaryOffsets();
  ComputeNodeIndexForBoundaryFaces(sdm, boundaries);
  CopyNodeIndexesToDevice();
  for (auto* angle_set : associated_anglesets_)
    angle_set->CopyBoundaryOffsetToDevice();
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
AAHD_FLUDSCommonData::CopyNodeIndexesToDevice()
{
  const auto unassigned = std::find(node_indexes_.begin(), node_indexes_.end(), unassigned_node);
  if (unassigned != node_indexes_.end())
    throw std::logic_error("AAHD face-node table has an unassigned index.");
  if (node_indexes_.empty())
    return;

  if (device_node_indexes_ == nullptr)
  {
    DeviceMemoryScope memory_scope(DeviceMemoryCategory::FACE_TABLES);
    auto device_memory = std::make_shared<crb::DeviceMemory<std::uint64_t>>(node_indexes_.size());
    crb::copy(*device_memory, node_indexes_, node_indexes_.size());
    device_node_indexes_ = device_memory->get();
    device_node_indexes_memory_ = std::move(device_memory);
  }
  else
    crb::copy_h2d(device_node_indexes_, node_indexes_.data(), node_indexes_.size());
}

} // namespace opensn
