// SPDX-FileCopyrightText: 2024 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#include "framework/math/spatial_discretization/finite_element/piecewise_linear/piecewise_linear_discontinuous.h"
#include "framework/math/unknown_manager/unknown_manager.h"
#include "framework/mesh/mesh/mesh.h"
#include "framework/utils/timer.h"
#include "framework/runtime.h"
#include "framework/logging/log.h"
#include "framework/mpi/mpi_utils.h"
#include <cstdint>
#include <sstream>

namespace opensn
{

PieceWiseLinearDiscontinuous::PieceWiseLinearDiscontinuous(const std::shared_ptr<Mesh>& grid,
                                                           QuadratureOrder q_order)
  : PieceWiseLinearBase(grid, q_order, SpatialDiscretizationType::PIECEWISE_LINEAR_DISCONTINUOUS)
{
  CreateCellMappings();
  OrderNodes();
}

std::shared_ptr<PieceWiseLinearDiscontinuous>
PieceWiseLinearDiscontinuous::New(const std::shared_ptr<Mesh>& grid, QuadratureOrder q_order)
{
  return std::shared_ptr<PieceWiseLinearDiscontinuous>(
    new PieceWiseLinearDiscontinuous(grid, q_order));
}

void
PieceWiseLinearDiscontinuous::OrderNodes()
{
  Timer t_stage[6];

  t_stage[0].Reset();
  // Check cell views avail
  size_t num_loc_cells = grid_->GetLocalCellCount();
  size_t num_ghost_cells = grid_->GhostCellCount();
  size_t num_total_cells = num_loc_cells + num_ghost_cells;

  // Get local and ghost DOF counts and set cell_local_block_address
  cell_local_block_address_.assign(num_total_cells, 0);

  uint64_t local_node_count = 0;
  for (std::uint32_t cell_local_id = 0; cell_local_id < num_loc_cells; ++cell_local_id)
  {
    const auto& cell_mapping = GetLocalCellMapping(cell_local_id);
    cell_local_block_address_[cell_local_id] = local_node_count;
    local_node_count += cell_mapping.GetNumNodes();
  }

  uint64_t ghost_node_count = 0;
  for (std::uint32_t cell_local_id = num_loc_cells; cell_local_id < num_total_cells;
       ++cell_local_id)
  {
    const auto& cell_mapping = GetLocalCellMapping(cell_local_id);
    cell_local_block_address_[cell_local_id] = local_node_count + ghost_node_count;
    ghost_node_count += cell_mapping.GetNumNodes();
  }

  // Allgather node_counts
  mpi_comm.all_gather(local_node_count, locJ_block_size_);

  // Assign
  // local_block_address
  uint64_t running_block_address = 0;
  for (int locI = 0; locI < opensn::mpi_comm.size(); ++locI)
  {
    if (locI == opensn::mpi_comm.rank())
      local_block_address_ = running_block_address;

    running_block_address += locJ_block_size_[locI];
  }
  const uint64_t global_node_count = running_block_address;

  local_base_block_size_ = local_node_count;
  global_base_block_size_ = global_node_count;
  ghost_base_block_size_ = ghost_node_count;

  // Collect ghost cell ids needing block addresses
  std::map<int, std::vector<uint64_t>> ghost_cell_ids_consolidated;

  for (std::uint32_t cell_local_id = num_loc_cells; cell_local_id < num_total_cells;
       ++cell_local_id)
  {
    const auto& cell = grid_->GetLocalCell(cell_local_id);
    ghost_cell_ids_consolidated[cell.partition_id].push_back(cell.global_id);
  }

  // AllToAll to get query cell-ids
  const std::map<int, std::vector<uint64_t>> query_ghost_cell_ids_consolidated =
    MapAllToAll(ghost_cell_ids_consolidated);

  // Map all query cell-ids
  std::map<int, std::vector<uint64_t>> mapped_ghost_cell_ids_consolidated;
  for (const auto& [pid, cell_id_list] : query_ghost_cell_ids_consolidated)
  {
    std::vector<uint64_t>& map_list = mapped_ghost_cell_ids_consolidated[pid];

    for (uint64_t cell_global_id : cell_id_list)
    {
      auto cell_local_id = grid_->MapCellGlobalID2LocalID(cell_global_id);

      const auto cell_block_address =
        local_block_address_ + cell_local_block_address_[cell_local_id];
      map_list.push_back(cell_block_address);
    }
  }

  // Communicate back the mapping
  const std::map<int, std::vector<uint64_t>> global_id_mapping =
    MapAllToAll(mapped_ghost_cell_ids_consolidated);

  // Process global id mapping
  ghost_cell_block_address_.assign(num_ghost_cells, 0);
  neighbor_cell_block_address_.clear();
  for (const auto& [pid, mapping_list] : global_id_mapping)
  {
    const auto& global_id_list = ghost_cell_ids_consolidated.at(pid);

    if (mapping_list.size() != global_id_list.size())
      throw std::logic_error("PieceWiseLinearDiscontinuous: Ghost cell mapping error");

    const size_t list_size = mapping_list.size();
    for (size_t k = 0; k < list_size; ++k)
    {
      auto ghost_local_id = grid_->MapCellGlobalID2LocalID(global_id_list[k]);
      ghost_cell_block_address_[ghost_local_id - num_loc_cells] = mapping_list[k];
      neighbor_cell_block_address_.emplace_back(global_id_list[k],
                                                static_cast<int64_t>(mapping_list[k]));
    }
  }

  // Print info
  log.LogAllVerbose2() << "Local dof count, start, total " << local_node_count << " "
                       << local_block_address_ << " " << global_node_count;
}

void
PieceWiseLinearDiscontinuous::BuildSparsityPattern(std::vector<int64_t>& nodal_nnz_in_diag,
                                                   std::vector<int64_t>& nodal_nnz_off_diag,
                                                   const UnknownManager& unknown_manager) const
{
  //%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%% LOCAL CONNECTIVITY
  size_t local_dof_count = local_base_block_size_;

  nodal_nnz_in_diag.clear();
  nodal_nnz_off_diag.clear();

  nodal_nnz_in_diag.resize(local_dof_count, 0);
  nodal_nnz_off_diag.resize(local_dof_count, 0);

  int lc = 0;
  for (std::uint32_t cell_local_id = 0; cell_local_id < grid_->GetLocalCellCount(); ++cell_local_id)
  {
    const auto& cell_mapping = GetLocalCellMapping(cell_local_id);
    size_t num_nodes = cell_mapping.GetNumNodes();

    // Self connection
    for (size_t i = 0; i < num_nodes; ++i)
    {
      auto ir = cell_local_block_address_[lc] + i;
      nodal_nnz_in_diag[ir] += static_cast<int64_t>(num_nodes);
    }

    // Local adjacent cell connections
    const auto cell_faces = grid_->GetCellFaces(cell_local_id);
    for (const auto& face : cell_faces)
    {
      if (face.has_neighbor and face.IsNeighborLocal(grid_.get()))
      {
        const auto& adj_cell = grid_->GetGlobalCell(face.neighbor_id);
        const auto adj_cell_local_id = grid_->MapCellGlobalID2LocalID(face.neighbor_id);
        const auto& adj_cell_mapping = GetLocalCellMapping(adj_cell_local_id);

        for (size_t i = 0; i < num_nodes; ++i)
        {
          auto ir = cell_local_block_address_[lc] + i;
          nodal_nnz_in_diag[ir] += static_cast<int64_t>(adj_cell_mapping.GetNumNodes());
        }
      }
    } // for face
    ++lc;
  } // for local cell

  //%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%% NEIGHBORING CONNECTIVITY
  lc = 0;
  for (std::uint32_t cell_local_id = 0; cell_local_id < grid_->GetLocalCellCount(); ++cell_local_id)
  {
    const auto& cell = grid_->GetLocalCell(cell_local_id);
    const auto& cell_mapping = GetLocalCellMapping(cell_local_id);

    // Local adjacent cell connections
    const auto cell_faces = grid_->GetCellFaces(cell_local_id);
    for (const auto& face : cell_faces)
    {
      if (face.has_neighbor and (not face.IsNeighborLocal(grid_.get())))
      {
        const auto& adj_cell = grid_->GetGlobalCell(face.neighbor_id);
        const auto adj_cell_local_id = grid_->MapCellGlobalID2LocalID(face.neighbor_id);
        const auto& adj_cell_mapping = GetLocalCellMapping(adj_cell_local_id);

        for (int i = 0; i < cell_mapping.GetNumNodes(); ++i)
        {
          auto ir = cell_local_block_address_[lc] + i;
          nodal_nnz_off_diag[ir] += static_cast<int64_t>(adj_cell_mapping.GetNumNodes());
        }
      }
    }
    ++lc;
  } // for local cell

  // Spacing according to unknown manager
  auto backup_nnz_in_diag = nodal_nnz_in_diag;
  auto backup_nnz_off_diag = nodal_nnz_off_diag;

  unsigned int N = unknown_manager.GetTotalUnknownStructureSize();

  nodal_nnz_in_diag.clear();
  nodal_nnz_off_diag.clear();

  nodal_nnz_in_diag.resize(local_base_block_size_ * N, 0);
  nodal_nnz_off_diag.resize(local_base_block_size_ * N, 0);

  if (unknown_manager.dof_storage_type == UnknownStorageType::NODAL)
  {
    int ir = -1;
    for (uint64_t i = 0; i < local_base_block_size_; ++i)
    {
      for (unsigned int j = 0; j < N; ++j)
      {
        ++ir;
        nodal_nnz_in_diag[ir] = backup_nnz_in_diag[i];
        nodal_nnz_off_diag[ir] = backup_nnz_off_diag[i];
      } // for j
    } // for i
  }
  else if (unknown_manager.dof_storage_type == UnknownStorageType::BLOCK)
  {
    int ir = -1;
    for (unsigned int j = 0; j < N; ++j)
    {
      for (uint64_t i = 0; i < local_base_block_size_; ++i)
      {
        ++ir;
        nodal_nnz_in_diag[ir] = backup_nnz_in_diag[i];
        nodal_nnz_off_diag[ir] = backup_nnz_off_diag[i];
      } // for i
    } // for j
  }

  opensn::mpi_comm.barrier();
}

uint64_t
PieceWiseLinearDiscontinuous::MapDOF(std::uint64_t cell_global_id,
                                     const unsigned int node,
                                     const UnknownManager& unknown_manager,
                                     const unsigned int unknown_id,
                                     const unsigned int component) const
{
  auto cell_local_id = GetMesh()->MapCellGlobalID2LocalID(cell_global_id);
  auto partition_id = GetMesh()->GetCellPartition(cell_local_id);
  auto storage = unknown_manager.dof_storage_type;

  size_t num_unknowns = unknown_manager.GetTotalUnknownStructureSize();
  size_t block_id = unknown_manager.MapUnknown(unknown_id, component);

  if (partition_id == opensn::mpi_comm.rank())
  {
    if (storage == UnknownStorageType::BLOCK)
    {
      auto address = local_block_address_ * num_unknowns +
                     cell_local_block_address_[cell_local_id] + local_base_block_size_ * block_id +
                     node;
      return address;
    }
    else if (storage == UnknownStorageType::NODAL)
    {
      auto address = local_block_address_ * num_unknowns +
                     cell_local_block_address_[cell_local_id] * num_unknowns + node * num_unknowns +
                     block_id;
      return address;
    }
  }
  else
  {
    const auto num_loc_cells = grid_->GetLocalCellCount();
    uint64_t cell_block_addr = ghost_cell_block_address_[cell_local_id - num_loc_cells];
    if (storage == UnknownStorageType::BLOCK)
    {
      auto address = cell_block_addr + locJ_block_size_[partition_id] * block_id + node;
      return address;
    }
    else if (storage == UnknownStorageType::NODAL)
    {
      auto address = cell_block_addr * num_unknowns + node * num_unknowns + block_id;
      return address;
    }
  }

  return -1;
}

uint64_t
PieceWiseLinearDiscontinuous::MapDOFLocal(std::uint32_t cell_local_id,
                                          const unsigned int node,
                                          const UnknownManager& unknown_manager,
                                          const unsigned int unknown_id,
                                          const unsigned int component) const
{
  auto storage = unknown_manager.dof_storage_type;

  size_t num_unknowns = unknown_manager.GetTotalUnknownStructureSize();
  size_t block_id = unknown_manager.MapUnknown(unknown_id, component);

  if (storage == UnknownStorageType::BLOCK)
  {
    if (cell_local_id < grid_->GetLocalCellCount())
    {
      auto address =
        cell_local_block_address_[cell_local_id] + local_base_block_size_ * block_id + node;
      return address;
    }
    else
    {
      const auto num_local_dofs = GetNumLocalDOFs(unknown_manager);
      auto address = num_local_dofs +
                     (cell_local_block_address_[cell_local_id] - local_base_block_size_) +
                     ghost_base_block_size_ * block_id + node;
      return address;
    }
  }
  else if (storage == UnknownStorageType::NODAL)
  {
    auto address =
      cell_local_block_address_[cell_local_id] * num_unknowns + node * num_unknowns + block_id;
    return address;
  }
  else
    return -1;
}

std::uint64_t
PieceWiseLinearDiscontinuous::GetNumGhostDOFs(const UnknownManager& unknown_manager) const
{
  return ghost_base_block_size_ * unknown_manager.GetTotalUnknownStructureSize();
}

std::vector<uint64_t>
PieceWiseLinearDiscontinuous::GetGhostDOFIndices(const UnknownManager& unknown_manager) const
{
  std::vector<uint64_t> dof_ids;
  dof_ids.reserve(GetNumGhostDOFs(unknown_manager));

  const size_t num_unknowns = unknown_manager.GetTotalUnknownStructureSize();
  const size_t num_loc_cells = grid_->GetLocalCellCount();
  const size_t num_total_cells = num_loc_cells + grid_->GhostCellCount();

  if (unknown_manager.dof_storage_type == UnknownStorageType::NODAL)
  {
    for (std::uint32_t cell_local_id = num_loc_cells; cell_local_id < num_total_cells;
         ++cell_local_id)
    {
      const auto& cell_mapping = GetLocalCellMapping(cell_local_id);
      const size_t num_nodes = cell_mapping.GetNumNodes();
      const uint64_t cell_block_addr = ghost_cell_block_address_[cell_local_id - num_loc_cells];

      for (unsigned int i = 0; i < num_nodes; ++i)
      {
        for (unsigned int u = 0; u < unknown_manager.unknowns.size(); ++u)
        {
          const auto& unkn = unknown_manager.unknowns[u];
          const size_t num_comps = unkn.num_components;
          for (unsigned int c = 0; c < num_comps; ++c)
          {
            const size_t block_id = unknown_manager.MapUnknown(u, c);
            auto address = cell_block_addr * num_unknowns + i * num_unknowns + block_id;
            dof_ids.push_back(address);
          }
        }
      }
    }
  }
  else if (unknown_manager.dof_storage_type == UnknownStorageType::BLOCK)
  {
    for (unsigned int u = 0; u < unknown_manager.unknowns.size(); ++u)
    {
      const auto& unkn = unknown_manager.unknowns[u];
      const size_t num_comps = unkn.num_components;
      for (unsigned int c = 0; c < num_comps; ++c)
      {
        const size_t block_id = unknown_manager.MapUnknown(u, c);
        for (std::uint32_t cell_local_id = num_loc_cells; cell_local_id < num_total_cells;
             ++cell_local_id)
        {
          const auto& cell = grid_->GetLocalCell(cell_local_id);
          const auto& cell_mapping = GetLocalCellMapping(cell_local_id);
          const size_t num_nodes = cell_mapping.GetNumNodes();
          const uint64_t cell_block_addr = ghost_cell_block_address_[cell_local_id - num_loc_cells];
          const int partition_id = cell.partition_id;

          for (unsigned int i = 0; i < num_nodes; ++i)
          {
            auto address = cell_block_addr + locJ_block_size_[partition_id] * block_id + i;
            dof_ids.push_back(address);
          }
        }
      }
    }
  }

  return dof_ids;
}

} // namespace opensn
