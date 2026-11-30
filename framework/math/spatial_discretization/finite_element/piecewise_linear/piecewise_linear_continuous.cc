// SPDX-FileCopyrightText: 2024 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#include "framework/math/spatial_discretization/finite_element/piecewise_linear/piecewise_linear_continuous.h"
#include "framework/mesh/mesh/mesh.h"
#include "framework/runtime.h"
#include "framework/logging/log.h"
#include "framework/utils/timer.h"
#include "framework/mpi/mpi_utils.h"
#include <algorithm>

namespace opensn
{

PieceWiseLinearContinuous::PieceWiseLinearContinuous(const std::shared_ptr<Mesh> grid,
                                                     QuadratureOrder q_order)
  : PieceWiseLinearBase(grid, q_order, SpatialDiscretizationType::PIECEWISE_LINEAR_CONTINUOUS)
{
  CreateCellMappings();

  OrderNodes();
}

std::shared_ptr<PieceWiseLinearContinuous>
PieceWiseLinearContinuous::New(const std::shared_ptr<Mesh> grid, QuadratureOrder q_order)
{
  return std::shared_ptr<PieceWiseLinearContinuous>(new PieceWiseLinearContinuous(grid, q_order));
}

void
PieceWiseLinearContinuous::OrderNodes()
{
  // Build set of local scope nodes
  // ls_node_id = local scope node id
  std::set<uint64_t> ls_node_ids_set;
  for (std::size_t cell_local_id = 0; cell_local_id < grid_->GetLocalCellCount(); ++cell_local_id)
  {
    auto cell_vertex_ids = grid_->GetCellConnectivity(cell_local_id);
    for (uint64_t node_id : cell_vertex_ids)
      ls_node_ids_set.insert(node_id);
  }

  // Build node partition subscriptions
  // psub = partition subscription
  // Multiple partitions can subscribe to a given
  // node. We build this list here.
  // We start by adding the current location id
  // as the first subscription
  std::map<uint64_t, std::set<int>> ls_node_ids_psubs;
  for (const uint64_t node_id : ls_node_ids_set)
    ls_node_ids_psubs[node_id] = {opensn::mpi_comm.rank()};

  // Now we add the partitions associated with the
  // ghost cells.
  const size_t num_loc_cells = grid_->GetLocalCellCount();
  const size_t num_ghost_cells = grid_->GhostCellCount();
  for (std::size_t cell_local_id = num_loc_cells; cell_local_id < num_loc_cells + num_ghost_cells;
       ++cell_local_id)
  {
    const auto& ghost_cell = grid_->GetLocalCell(cell_local_id);
    auto ghost_cell_vertex_ids = grid_->GetCellConnectivity(cell_local_id);
    for (const uint64_t vid : ghost_cell_vertex_ids)
      ls_node_ids_psubs[vid].insert(ghost_cell.partition_id);
  } // for cell_local_id

  // Build lists of local- and non-local nodes
  // The lowest partition-# owns a node.
  std::vector<uint64_t> local_node_ids;
  std::map<uint64_t, std::vector<uint64_t>> nonlocal_node_ids_map;
  for (const uint64_t node_id : ls_node_ids_set)
  {
    auto smallest_partition_id = opensn::mpi_comm.rank();
    for (const auto pid : ls_node_ids_psubs[node_id]) // pid = partition id
      smallest_partition_id = std::min(smallest_partition_id, pid);

    if (smallest_partition_id == opensn::mpi_comm.rank())
      local_node_ids.push_back(node_id);
    else
      nonlocal_node_ids_map[smallest_partition_id].push_back(node_id);
  }

  // Communicate node counts
  const uint64_t local_num_nodes = local_node_ids.size();
  mpi_comm.all_gather(local_num_nodes, locJ_block_size_);

  // Build block addresses
  locJ_block_address_.assign(opensn::mpi_comm.size(), 0);
  uint64_t global_num_nodes = 0;
  for (int j = 0; j < opensn::mpi_comm.size(); ++j)
  {
    locJ_block_address_[j] = global_num_nodes;
    global_num_nodes += locJ_block_size_[j];
  }

  local_block_address_ = locJ_block_address_[opensn::mpi_comm.rank()];

  local_base_block_size_ = local_num_nodes;
  global_base_block_size_ = global_num_nodes;

  // Build node mapping for local nodes
  node_mapping_.clear();
  for (uint64_t i = 0; i < local_num_nodes; ++i)
    node_mapping_[local_node_ids[i]] = static_cast<int64_t>(local_block_address_ + i);

  // Communicate nodes in need of mapping
  std::map<uint64_t, std::vector<uint64_t>> query_node_ids = MapAllToAll(nonlocal_node_ids_map);

  // Map the query nodes
  std::map<uint64_t, std::vector<int64_t>> mapped_node_ids;
  for (const auto& key_value : query_node_ids)
  {
    const uint64_t& pid = key_value.first;
    const auto& node_list = key_value.second;

    for (const uint64_t node_id : node_list)
      if (node_mapping_.count(node_id) == 0)
        throw std::logic_error("PieceWiseLinearContinuous: Error mapping query node");
      else
      {
        const int64_t mapping = node_mapping_.at(node_id);
        mapped_node_ids[pid].push_back(mapping);
      }
  } // for query location and nodes

  // Communicate back the mappings
  std::map<uint64_t, std::vector<int64_t>> nonlocal_node_ids_map_mapped =
    MapAllToAll(mapped_node_ids);

  // Processing the mapping for non-local nodes
  ghost_node_mapping_.clear();
  try
  {
    for (const auto& pid_node_ids : nonlocal_node_ids_map)
    {
      const uint64_t& pid = pid_node_ids.first;
      const auto& node_list = pid_node_ids.second;
      const auto& mappings = nonlocal_node_ids_map_mapped.at(pid);

      if (mappings.size() != node_list.size())
        throw std::logic_error("PieceWiseLinearContinuous: mappings.size() != node_list.size()");

      const size_t num_nodes = node_list.size();
      for (size_t i = 0; i < num_nodes; ++i)
      {
        node_mapping_[node_list[i]] = mappings[i];
        ghost_node_mapping_[node_list[i]] = mappings[i];
      }
    } // for pid and non-local id
  }
  catch (const std::out_of_range& oor)
  {
    throw std::out_of_range("PieceWiseLinearContinuous: Processing non-local mapping failed");
  }
  catch (const std::logic_error& lerr)
  {
    std::ostringstream oss;
    oss << "PieceWiseLinearContinuous: Processing non-local mapping failed: " << lerr.what();
    throw std::logic_error(oss.str());
  }

  // Communicate mappings for any remaining vertices on ghost cells
  std::map<uint64_t, std::vector<uint64_t>> ghost_query_node_ids;
  for (std::size_t cell_local_id = num_loc_cells; cell_local_id < num_loc_cells + num_ghost_cells;
       ++cell_local_id)
  {
    const auto& ghost_cell = grid_->GetLocalCell(cell_local_id);
    auto ghost_cell_vertex_ids = grid_->GetCellConnectivity(cell_local_id);
    for (const uint64_t vid : ghost_cell_vertex_ids)
    {
      if (node_mapping_.count(vid) == 0)
        ghost_query_node_ids[ghost_cell.partition_id].push_back(vid);
    }
  }

  if (not ghost_query_node_ids.empty())
  {
    std::map<uint64_t, std::vector<uint64_t>> query_from_neighbors =
      MapAllToAll(ghost_query_node_ids);

    std::map<uint64_t, std::vector<int64_t>> response_to_neighbors;
    for (const auto& [pid, node_list] : query_from_neighbors)
    {
      for (const uint64_t node_id : node_list)
      {
        if (node_mapping_.count(node_id) == 0)
          throw std::logic_error("PieceWiseLinearContinuous: Error mapping ghost query node");
        response_to_neighbors[pid].push_back(node_mapping_.at(node_id));
      }
    }

    std::map<uint64_t, std::vector<int64_t>> received_responses =
      MapAllToAll(response_to_neighbors);

    for (const auto& [pid, node_list] : ghost_query_node_ids)
    {
      const auto& mappings = received_responses.at(pid);
      for (size_t i = 0; i < node_list.size(); ++i)
      {
        node_mapping_[node_list[i]] = mappings[i];
        ghost_node_mapping_[node_list[i]] = mappings[i];
      }
    }
  }
}

void
PieceWiseLinearContinuous::BuildSparsityPattern(std::vector<int64_t>& nodal_nnz_in_diag,
                                                std::vector<int64_t>& nodal_nnz_off_diag,
                                                const UnknownManager& unknown_manager) const
{
  //**************************************** DEFINE UTILITIES

  // Dof-handler
  /**Utility mappings*/
  struct DOFHandler
  {
    const uint64_t local_block_start = 0;
    const uint64_t local_block_end = 0;
    const std::vector<uint64_t>& locI_block_addr;

    DOFHandler(uint64_t block_start,
               uint64_t block_end,
               const std::vector<uint64_t>& locJ_block_address)
      : local_block_start(block_start),
        local_block_end(block_end),
        locI_block_addr(locJ_block_address)
    {
    }

    bool IsMapLocal(uint64_t ir) const
    {
      return (ir >= local_block_start and ir < local_block_end);
    }

    uint64_t MapIRLocal(uint64_t ir) const { return ir - local_block_start; }

    uint64_t GetLocFromIR(uint64_t ir)
    {
      auto locI = std::upper_bound(locI_block_addr.begin(), locI_block_addr.end(), ir) -
                  locI_block_addr.begin() - 1;
      return locI;
    }

  } dof_handler(
    local_block_address_, local_block_address_ + local_base_block_size_, locJ_block_address_);

  // Writes a message on ir error
  auto IR_MAP_ERROR = []()
  { throw std::runtime_error("PieceWiseLinearContinuous: ir mapping error"); };

  // Checks whether an integer is already in a vector
  auto IS_VALUE_IN_VECTOR = [](const std::vector<uint64_t>& vec, uint64_t val)
  {
    bool already_there = false;
    for (auto check_val : vec)
      if (check_val == val)
      {
        already_there = true;
        break;
      }
    return already_there;
  };

  // Build local sparsity pattern
  log.Log0Verbose1() << "Building local sparsity pattern.";
  std::vector<std::vector<uint64_t>> nodal_connections(local_base_block_size_);

  nodal_nnz_in_diag.clear();
  nodal_nnz_off_diag.clear();

  nodal_nnz_in_diag.resize(local_base_block_size_, 0);
  nodal_nnz_off_diag.resize(local_base_block_size_, 0);

  for (std::uint32_t cell_local_id = 0; cell_local_id < grid_->GetLocalCellCount(); ++cell_local_id)
  {
    const auto& cell = grid_->GetLocalCell(cell_local_id);
    const auto& cell_mapping = GetLocalCellMapping(cell_local_id);
    for (unsigned int i = 0; i < cell_mapping.GetNumNodes(); ++i)
    {
      const auto ir = MapDOF(cell.global_id, i);

      if (dof_handler.IsMapLocal(ir))
      {
        const auto il = dof_handler.MapIRLocal(ir);
        std::vector<uint64_t>& node_links = nodal_connections[il];

        for (unsigned int j = 0; j < cell_mapping.GetNumNodes(); ++j)
        {
          const auto jr = MapDOF(cell.global_id, j);

          if (IS_VALUE_IN_VECTOR(node_links, jr))
            continue;

          node_links.push_back(jr);
          if (dof_handler.IsMapLocal(jr))
            nodal_nnz_in_diag[il] += 1;
          else
            nodal_nnz_off_diag[il] += 1;
        } // for j
      } // if i local
    } // for i
  } // for cell

  // Build non-local sparsity pattern
  log.Log0Verbose1() << "Building non-local sparsity pattern.";

  // In this process we build a list
  // of ir-nodes that are not local. Each ir-node needs to
  // be furnished with the jr-nodes it links to.

  using ROWJLINKS = std::pair<uint64_t, std::vector<uint64_t>>;
  std::vector<ROWJLINKS> ir_links;

  for (std::uint32_t cell_local_id = 0; cell_local_id < grid_->GetLocalCellCount(); ++cell_local_id)
  {
    const auto& cell = grid_->GetLocalCell(cell_local_id);
    const auto& cell_mapping = GetLocalCellMapping(cell_local_id);

    for (unsigned int i = 0; i < cell_mapping.GetNumNodes(); ++i)
    {
      const auto ir = MapDOF(cell.global_id, i);

      if (not dof_handler.IsMapLocal(ir))
      {
        ROWJLINKS new_ir_link;
        ROWJLINKS* cur_ir_link = &new_ir_link;

        // Check if ir already there
        bool ir_already_there = false;
        for (auto& ir_link : ir_links)
          if (ir == ir_link.first)
          {
            ir_already_there = true;
            cur_ir_link = &ir_link;
            break;
          }

        // Now add links
        auto& node_links = cur_ir_link->second;
        for (unsigned int j = 0; j < cell_mapping.GetNumNodes(); ++j)
        {
          const auto jr = MapDOF(cell.global_id, j);

          if (IS_VALUE_IN_VECTOR(node_links, jr))
            continue;
          else
            node_links.push_back(jr);
        } // for j

        // If its not add it
        if (not ir_already_there)
        {
          cur_ir_link->first = ir;
          ir_links.push_back(*cur_ir_link);
        }

      } // if i not local
    } // for i
  } // for cell

  // Build communication structure
  log.Log0Verbose1() << "Building communication structure.";

  // Step 1
  // We now serialize the non-local data
  std::vector<std::vector<uint64_t>> locI_serialized(opensn::mpi_comm.size());

  for (const auto& ir_linkage : ir_links)
  {
    const auto locI = dof_handler.GetLocFromIR(ir_linkage.first);

    // row cols amount
    locI_serialized[locI].push_back(ir_linkage.second.size());
    // row num
    locI_serialized[locI].push_back(ir_linkage.first);
    for (uint64_t jr : ir_linkage.second)
      locI_serialized[locI].push_back(jr); // col num
  }

  std::vector<uint64_t> recvbuf;
  mpi_comm.all_to_all(locI_serialized, recvbuf);

  // Deserialze data
  log.Log0Verbose1() << "Deserialize data.";

  std::vector<ROWJLINKS> foreign_ir_links;

  for (size_t k = 0; k < recvbuf.size();)
  {
    const auto num_values = recvbuf[k++];
    const auto ir = recvbuf[k++];

    ROWJLINKS new_links;
    new_links.first = ir;
    new_links.second.reserve(num_values);
    for (uint64_t i = 0; i < num_values; ++i)
      new_links.second.push_back(recvbuf[k++]);

    foreign_ir_links.push_back(std::move(new_links));
  }

  // Adding to sparsity pattern
  for (const auto& ir_linkage : foreign_ir_links)
  {
    const auto ir = ir_linkage.first;

    if (not dof_handler.IsMapLocal(ir))
      IR_MAP_ERROR();

    auto il = dof_handler.MapIRLocal(ir);
    auto& node_links = nodal_connections[il];

    for (auto jr : ir_linkage.second)
    {
      if (IS_VALUE_IN_VECTOR(node_links, jr))
        continue;

      node_links.push_back(jr);
      if (dof_handler.IsMapLocal(jr))
        nodal_nnz_in_diag[il] += 1;
      else
        nodal_nnz_off_diag[il] += 1;
    }
  }

  opensn::mpi_comm.barrier();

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
}

uint64_t
PieceWiseLinearContinuous::MapDOF(std::uint64_t cell_global_id,
                                  const unsigned int node,
                                  const UnknownManager& unknown_manager,
                                  const unsigned int unknown_id,
                                  const unsigned int component) const
{
  auto cell_local_id = GetMesh()->MapCellGlobalID2LocalID(cell_global_id);
  auto cell_vertex_ids = GetMesh()->GetCellConnectivity(cell_local_id);
  const uint64_t vertex_id = cell_vertex_ids[node];

  OpenSnLogicalErrorIf(node_mapping_.count(vertex_id) == 0,
                       std::string("Bad trouble mapping vertex ") + std::to_string(vertex_id));
  const int64_t global_id = node_mapping_.at(vertex_id);

  size_t num_unknowns = unknown_manager.GetTotalUnknownStructureSize();
  size_t block_id = unknown_manager.MapUnknown(unknown_id, component);
  auto storage = unknown_manager.dof_storage_type;

  int64_t address = -1;
  if (storage == UnknownStorageType::BLOCK)
  {
    for (int locJ = 0; locJ < opensn::mpi_comm.size(); ++locJ)
    {
      const int64_t local_id = global_id - static_cast<int64_t>(locJ_block_address_[locJ]);

      if (local_id < 0 or std::cmp_greater_equal(local_id, locJ_block_size_[locJ]))
        continue;

      address = static_cast<int64_t>(locJ_block_address_[locJ] * num_unknowns) +
                static_cast<int64_t>(locJ_block_size_[locJ] * block_id) + local_id;
      break;
    }
  }
  else if (storage == UnknownStorageType::NODAL)
    address = global_id * static_cast<int64_t>(num_unknowns) + static_cast<int64_t>(block_id);

  return address;
}

uint64_t
PieceWiseLinearContinuous::MapDOFLocal(std::uint32_t cell_local_id,
                                       const unsigned int node,
                                       const UnknownManager& unknown_manager,
                                       const unsigned int unknown_id,
                                       const unsigned int component) const
{
  auto cell_vertex_ids = GetMesh()->GetCellConnectivity(cell_local_id);
  const uint64_t vertex_id = cell_vertex_ids[node];

  OpenSnLogicalErrorIf(node_mapping_.count(vertex_id) == 0, "Bad trouble");
  const int64_t node_global_id = node_mapping_.at(vertex_id);

  size_t num_unknowns = unknown_manager.GetTotalUnknownStructureSize();
  size_t block_id = unknown_manager.MapUnknown(unknown_id, component);
  auto storage = unknown_manager.dof_storage_type;

  const int64_t local_id = node_global_id - static_cast<int64_t>(local_block_address_);
  const bool is_local = local_id >= 0 and std::cmp_less(local_id, local_base_block_size_);

  int64_t address = -1;
  if (is_local)
  {
    if (storage == UnknownStorageType::BLOCK)
    {
      address = static_cast<int64_t>(local_base_block_size_ * block_id) + local_id;
    }
    else if (storage == UnknownStorageType::NODAL)
      address = local_id * static_cast<int64_t>(num_unknowns) + static_cast<int64_t>(block_id);
  } // if is_local
  else
  {
    const auto num_local_dofs = GetNumLocalDOFs(unknown_manager);
    int64_t ghost_local_node_id = -1;
    int64_t counter = 0;
    for (const auto& vid_gnid : ghost_node_mapping_)
    {
      if (node_global_id == vid_gnid.second)
      {
        ghost_local_node_id = counter;
        break;
      }
      ++counter;
    }
    if (storage == UnknownStorageType::BLOCK)
    {
      address = static_cast<int64_t>(ghost_node_mapping_.size() * block_id) + ghost_local_node_id;
    }
    else if (storage == UnknownStorageType::NODAL)
      address =
        ghost_local_node_id * static_cast<int64_t>(num_unknowns) + static_cast<int64_t>(block_id);

    address += static_cast<int64_t>(num_local_dofs);
  }

  return address;
}

std::uint64_t
PieceWiseLinearContinuous::GetNumGhostDOFs(const UnknownManager& unknown_manager) const
{
  unsigned int N = unknown_manager.GetTotalUnknownStructureSize();

  return ghost_node_mapping_.size() * N;
}

std::vector<uint64_t>
PieceWiseLinearContinuous::GetGhostDOFIndices(const UnknownManager& unknown_manager) const
{
  std::vector<uint64_t> dof_ids;
  dof_ids.reserve(GetNumGhostDOFs(unknown_manager));

  const size_t num_unknown_comps = unknown_manager.GetTotalUnknownStructureSize();
  const auto storage = unknown_manager.dof_storage_type;
  const size_t num_unknowns = unknown_manager.unknowns.size();

  for (const auto& vid_gnid : ghost_node_mapping_)
  {
    const int64_t global_id = vid_gnid.second;

    for (size_t u = 0; u < num_unknowns; ++u)
    {
      const auto& unkn = unknown_manager.unknowns[u];
      const size_t num_comps = unkn.num_components;
      for (size_t c = 0; c < num_comps; ++c)
      {
        size_t block_id = unknown_manager.MapUnknown(u, c);
        int64_t address = -1;
        if (storage == UnknownStorageType::BLOCK)
        {
          for (int locJ = 0; locJ < opensn::mpi_comm.size(); ++locJ)
          {
            const int64_t local_id = global_id - static_cast<int64_t>(locJ_block_address_[locJ]);

            if (local_id < 0 or std::cmp_greater_equal(local_id, locJ_block_size_[locJ]))
              continue;

            address = static_cast<int64_t>(locJ_block_address_[locJ] * num_unknown_comps) +
                      static_cast<int64_t>(locJ_block_size_[locJ] * block_id) + local_id;
            break;
          }
        }
        else if (storage == UnknownStorageType::NODAL)
          address =
            global_id * static_cast<int64_t>(num_unknown_comps) + static_cast<int64_t>(block_id);

        dof_ids.push_back(address);
      } // for c
    } // for u
  }

  return dof_ids;
}

} // namespace opensn
