// SPDX-FileCopyrightText: 2024 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#include "framework/math/spatial_discretization/finite_element/piecewise_linear/piecewise_linear_base.h"
#include "framework/math/spatial_discretization/cell_mappings/finite_element/piecewise_linear/piecewise_linear_slab_mapping.h"
#include "framework/math/spatial_discretization/cell_mappings/finite_element/piecewise_linear/piecewise_linear_polygon_mapping.h"
#include "framework/math/spatial_discretization/cell_mappings/finite_element/piecewise_linear/piecewise_linear_polyhedron_mapping.h"
#include "framework/mesh/mesh/mesh.h"
#include "framework/runtime.h"
#include "framework/utils/collective_error.h"
#include <algorithm>
#include <limits>
#include <stdexcept>

namespace opensn
{

PieceWiseLinearBase::PieceWiseLinearBase(const std::shared_ptr<Mesh>& grid,
                                         QuadratureOrder q_order,
                                         SpatialDiscretizationType sdm_type)
  : FiniteElementBase(grid, sdm_type, q_order),
    line_quad_order_arbitrary_(q_order),
    tri_quad_order_arbitrary_(q_order),
    tet_quad_order_arbitrary_(q_order)
{
}

std::optional<std::string>
PieceWiseLinearBase::CreateCellMappings()
{
  auto MakeCellMapping = [this](const Cell& cell)
  {
    using namespace std;
    using namespace opensn;
    std::unique_ptr<CellMapping> mapping;

    switch (cell.GetType())
    {
      case CellType::SLAB:
      {
        const auto& vol_quad = line_quad_order_arbitrary_;

        mapping = make_unique<PieceWiseLinearSlabMapping>(cell, grid_, vol_quad);
        break;
      }
      case CellType::POLYGON:
      {
        const auto& vol_quad = tri_quad_order_arbitrary_;
        const auto& area_quad = line_quad_order_arbitrary_;

        mapping = make_unique<PieceWiseLinearPolygonMapping>(cell, grid_, vol_quad, area_quad);
        break;
      }
      case CellType::POLYHEDRON:
      {
        const auto& vol_quad = tet_quad_order_arbitrary_;
        const auto& area_quad = tri_quad_order_arbitrary_;

        mapping = make_unique<PieceWiseLinearPolyhedronMapping>(cell, grid_, vol_quad, area_quad);
        break;
      }
      default:
        throw std::invalid_argument("The piecewise-linear discretization does not support cell " +
                                    std::to_string(cell.global_id) + ", of type " +
                                    std::to_string(static_cast<int>(cell.GetType())) + ".");
    }
    return mapping;
  };

  return CaptureLocalError(
    [&]
    {
      for (const auto& cell : grid_->GetLocalCells())
        cell_mappings_.push_back(MakeCellMapping(*cell));

      const auto ghost_ids = grid_->GetGhostGlobalIDs();
      for (uint64_t ghost_id : ghost_ids)
      {
        auto ghost_mapping = MakeCellMapping(grid_->GetGlobalCell(ghost_id));
        nb_cell_mappings_.insert(std::make_pair(ghost_id, std::move(ghost_mapping)));
      }
    });
}

void
PieceWiseLinearBase::GatherNodeCounts(const uint64_t local_node_count,
                                      const std::optional<std::string>& mapping_error)
{
  // No rank can have this many nodes, so the count marks a rank that failed.
  constexpr auto failed = std::numeric_limits<uint64_t>::max();
  mpi_comm.all_gather(mapping_error.has_value() ? failed : local_node_count, locJ_block_size_);
  if (std::find(locJ_block_size_.begin(), locJ_block_size_.end(), failed) != locJ_block_size_.end())
    ThrowLocalErrorOnEveryRank<std::invalid_argument>(mapping_error);
}

} // namespace opensn
