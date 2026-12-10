// SPDX-FileCopyrightText: 2024 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep/fluds/aah_fluds_common_data.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep/spds/spds.h"
#include "framework/mesh/mesh/mesh.h"
#include "framework/mesh/mesh/grid_face_histogram.h"
#include "framework/logging/log.h"
#include "framework/runtime.h"
#include "framework/utils/error.h"
#include <algorithm>
#include <limits>
#include <memory>
#include <stdexcept>
#include <string>
#include <unordered_set>
#include <utility>

namespace opensn
{

namespace
{

/// Converts a face offset or lock-box slot to the 32-bit type of the face arrays.
std::uint32_t
ToFaceIndex(std::size_t value, const char* what)
{
  OpenSnRuntimeErrorIf(value > std::numeric_limits<std::uint32_t>::max(),
                       std::string("AAH sweep data: The ") + what + " " + std::to_string(value) +
                         " exceeds the 32-bit face index range.");
  return static_cast<std::uint32_t>(value);
}

/// Key of the local sweep graph edge from cell `u` to cell `v`.
std::uint64_t
FASEdgeKey(std::uint32_t u, std::uint32_t v)
{
  return (static_cast<std::uint64_t>(u) << 32) | v;
}

} // namespace

std::unique_ptr<AAH_FLUDSCommonData>
AAH_FLUDSCommonData::MakeAlpha(const std::vector<CellFaceNodalMapping>& grid_nodal_mappings,
                               const SPDS& spds,
                               const GridFaceHistogram& grid_face_histogram)
{
  return std::unique_ptr<AAH_FLUDSCommonData>(
    new AAH_FLUDSCommonData(grid_nodal_mappings, spds, grid_face_histogram));
}

AAH_FLUDSCommonData::AAH_FLUDSCommonData(
  const std::vector<CellFaceNodalMapping>& grid_nodal_mappings,
  const SPDS& spds,
  const GridFaceHistogram& grid_face_histogram)
  : FLUDSCommonData(spds, grid_nodal_mappings)
{
  this->InitializeAlphaElements(spds, grid_face_histogram);
}

void
AAH_FLUDSCommonData::FinalizeBeta(const SPDS& spds)
{
  OpenSnInternalErrorIf(finalized_, "AAH sweep data: The common data has already been finalized.");
  this->InitializeBetaElements(spds); // NOLINT
  ComputeDelayedIncomingFaces(spds);
  finalized_ = true;
}

void
AAH_FLUDSCommonData::ComputeDelayedIncomingFaces(const SPDS& spds)
{
  const auto& grid = *spds.GetGrid();
  const auto& spls = spds.GetLocalSubgrid();
  const auto& face_orientations = spds.GetCellFaceOrientations();

  // Local faces are counted per cell, non-local faces over the whole ordering. These counters
  // select the FLUDS slots.
  int nonlocal_face_counter = -1;
  for (std::size_t so_index = 0; so_index < spls.size(); ++so_index)
  {
    const auto cell_local_id = static_cast<std::uint32_t>(spls[so_index]);
    const auto& cell = grid.GetLocalCell(cell_local_id);
    int local_face_counter = -1;
    for (unsigned int f = 0; f < cell.faces.size(); ++f)
    {
      const auto& face = cell.faces[f];
      if (face_orientations[cell_local_id][f] != FaceOrientation::INCOMING or not face.has_neighbor)
        continue;

      AAH_DelayedIncomingFace delayed_face;
      delayed_face.cell_local_id = cell_local_id;
      delayed_face.face = f;
      if (grid.IsCellLocal(face.neighbor_id))
      {
        ++local_face_counter;
        const std::size_t k = inco_face_offsets_[so_index] + local_face_counter;
        if (inco_face_categories_[k] >= 0)
          continue;
        const std::size_t slot = inco_face_slots_[k];
        const auto& upwind_dofs = GetFaceNodalMapping(cell_local_id, f).face_node_mapping_;
        for (const auto dof : upwind_dofs)
          delayed_face.face_dofs.push_back(slot * delayed_local_psi_stride_ +
                                           static_cast<std::size_t>(dof));
      }
      else
      {
        ++nonlocal_face_counter;
        if (nonlocal_inc_face_prelocI_slot_dof_[nonlocal_face_counter].first >= 0)
          continue;
        const auto& [prelocI, slot_dofs] =
          delayed_nonlocal_inc_face_prelocI_slot_dof_[nonlocal_face_counter];
        delayed_face.prelocI = static_cast<int>(prelocI);
        for (const auto dof : slot_dofs.second)
          delayed_face.face_dofs.push_back(static_cast<std::size_t>(slot_dofs.first + dof));
      }
      delayed_incoming_faces_.push_back(std::move(delayed_face));
    }
  }
}

void
AAH_FLUDSCommonData::InitializeAlphaElements(const SPDS& spds,
                                             const GridFaceHistogram& grid_face_histogram)
{

  const auto grid = spds.GetGrid();
  const auto& spls = spds.GetLocalSubgrid();

  // Initialize face categorization
  num_face_categories_ = grid_face_histogram.GetNumberOfFaceHistogramBins();
  // TODO: Check if we can move this down
  local_psi_stride_.resize(num_face_categories_, 0);
  local_psi_max_elements_.resize(num_face_categories_, 0);
  local_psi_n_block_stride_.resize(num_face_categories_, 0);
  local_psi_Gn_block_strideG_.resize(num_face_categories_, 0);

  // Initialize dependent locations
  size_t num_of_deplocs = spds.GetLocationSuccessors().size();
  deplocI_face_dof_count_.resize(num_of_deplocs, 0);
  deplocI_cell_views_.resize(num_of_deplocs);
  deploc_i_cell_idx_.resize(num_of_deplocs);

  // Perform slot dynamics
  // Loop over cells in sweep order

  // Given a local cell index, gives the so index
  std::vector<uint64_t> local_so_cell_mapping;
  local_so_cell_mapping.resize(grid->GetLocalCellCount(), 0);

  largest_face_ = 0;                                     // Will contain the max dofs per face
  std::vector<LockBox> lock_boxes(num_face_categories_); // cell,face index pairs
  LockBox delayed_lock_box;

  // Local feedback arc set. All edges (u -> v) that need to be removed from the sweep graph to
  // make it acyclic.
  std::unordered_set<std::uint64_t> fas_edges;
  for (const auto& [u, v] : spds.GetLocalSweepFAS())
    fas_edges.insert(FASEdgeKey(u, v));

  // A face is incoming or outgoing, so the cells' face count bounds both face arrays.
  std::size_t num_cell_faces = 0;
  for (const auto cell_local_id : spls)
    num_cell_faces += grid->GetLocalCell(cell_local_id).faces.size();
  ToFaceIndex(num_cell_faces, "number of cell faces");
  outb_face_offsets_.reserve(spls.size() + 1);
  outb_face_slots_.reserve(num_cell_faces);
  outb_face_categories_.reserve(num_cell_faces);
  inco_face_offsets_.reserve(spls.size() + 1);
  inco_face_categories_.reserve(num_cell_faces);

  // csoi = cell sweep order index
  for (auto csoi = 0; csoi < spls.size(); ++csoi)
  {
    auto cell_local_id = spls[csoi];
    const auto& cell = grid->GetLocalCell(cell_local_id);

    local_so_cell_mapping[cell.local_id] = csoi; // Set mapping

    SlotDynamics(cell,
                 spds,
                 grid_face_histogram,
                 local_so_cell_mapping,
                 fas_edges,
                 lock_boxes,
                 delayed_lock_box);

  } // for csoi
  outb_face_offsets_.push_back(ToFaceIndex(outb_face_slots_.size(), "face offset"));
  inco_face_offsets_.push_back(ToFaceIndex(inco_face_categories_.size(), "face offset"));

  log.Log(Logger::LOG_LVL::LOG_0VERBOSE_2) << "Done with Slot Dynamics";

  // PERFORM INCIDENT MAPPING
  // Loop over cells in sweep order
  inco_face_slots_.reserve(inco_face_categories_.size());
  inco_face_upwind_dofs_.reserve(inco_face_categories_.size());
  for (auto csoi = 0; csoi < spls.size(); ++csoi)
  {
    auto cell_local_id = spls[csoi];
    const auto& cell = grid->GetLocalCell(cell_local_id);

    LocalIncidentMapping(cell, spds, local_so_cell_mapping);

  } // for csoi

  for (size_t fc = 0; fc < num_face_categories_; ++fc)
  {
    local_psi_stride_[fc] = grid_face_histogram.GetFaceHistogramBinDOFSize(fc);
    local_psi_max_elements_[fc] = lock_boxes[fc].slots.size();
    local_psi_n_block_stride_[fc] = local_psi_stride_[fc] * lock_boxes[fc].slots.size();
    local_psi_Gn_block_strideG_[fc] = local_psi_n_block_stride_[fc] * /*G=*/1;
  }
  delayed_local_psi_stride_ = largest_face_;
  delayed_local_psi_max_elements_ = delayed_lock_box.slots.size();
  delayed_local_psi_Gn_block_stride_ = largest_face_ * delayed_lock_box.slots.size();
  delayed_local_psi_Gn_block_strideG_ = delayed_local_psi_Gn_block_stride_ * /*G=*/1;

  log.Log(Logger::LOG_LVL::LOG_0VERBOSE_2) << "Done with Local Incidence mapping";

  // The incident mapping visits the same incoming faces as the slot dynamics.
  OpenSnInternalErrorIf(inco_face_slots_.size() != inco_face_categories_.size(),
                        "AAH sweep data: " + std::to_string(inco_face_slots_.size()) +
                          " incoming-face slots for " +
                          std::to_string(inco_face_categories_.size()) + " incoming faces.");

  // Clean up
  outb_face_slots_.shrink_to_fit();
  outb_face_categories_.shrink_to_fit();
  inco_face_categories_.shrink_to_fit();

  local_so_cell_mapping.clear();
  local_so_cell_mapping.shrink_to_fit();

  nonlocal_outb_face_deplocI_slot_.shrink_to_fit();
}

void
AAH_FLUDSCommonData::SlotDynamics(const Cell& cell,
                                  const SPDS& spds,
                                  const GridFaceHistogram& grid_face_histogram,
                                  const std::vector<uint64_t>& local_so_cell_mapping,
                                  const std::unordered_set<std::uint64_t>& fas_edges,
                                  std::vector<LockBox>& lock_boxes,
                                  LockBox& delayed_lock_box)
{

  const auto& grid_ptr = spds.GetGrid();
  const auto& face_orientations = spds.GetCellFaceOrientations();

  // Mark an edge as delayed
  auto mark_delayed = [](short& cat) { cat = static_cast<short>(-cat - 1); };

  // Does FAS contain (u -> v)?
  auto is_fas_edge = [&](std::uint32_t u, std::uint32_t v)
  { return fas_edges.count(FASEdgeKey(u, v)) > 0; };

  const auto cell_id = cell.local_id;

  // Incoming faces
  inco_face_offsets_.push_back(ToFaceIndex(inco_face_categories_.size(), "face offset"));
  for (auto f = 0; f < cell.faces.size(); ++f)
  {
    const CellFace& face = cell.faces[f];
    const auto& orientation = face_orientations[cell.local_id][f];

    if (orientation != FaceOrientation::INCOMING or not face.IsNeighborLocal(grid_ptr.get()))
      continue;

    const auto num_face_dofs = face.vertex_ids.size();
    const auto face_categ =
      static_cast<short>(grid_face_histogram.MapFaceHistogramBins(num_face_dofs));
    const auto nbr_cell_id = face.GetNeighborLocalID(grid_ptr.get());

    inco_face_categories_.push_back(face_categ);

    // Mark as delayed ONLY if FAS says the incoming edge from this cell's neighbor
    // should be removed (neighbor -> cell).
    if (is_fas_edge(nbr_cell_id, cell_id))
    {
      mark_delayed(inco_face_categories_.back());
      continue;
    }

    // The upwind cell precedes this cell in the sweep order and put this face's data in the slot
    // of its outgoing face. Find that slot from the upwind cell's outgoing face slots and free it.
    auto& lock_box = lock_boxes[face_categ];
    const auto adj_face_idx = grid_nodal_mappings_[cell.local_id][f].associated_face_;
    const auto& nbr_orientations = face_orientations[nbr_cell_id];
    std::size_t adj_outgoing_index = 0;
    for (int af = 0; af < adj_face_idx; ++af)
      if (nbr_orientations[af] == FaceOrientation::OUTGOING)
        ++adj_outgoing_index;
    // Cells visited so far have their outgoing faces in outb_face_slots_, in sweep order.
    const auto nbr_so_index = local_so_cell_mapping[nbr_cell_id];
    bool found = false;
    if (nbr_so_index < outb_face_offsets_.size())
    {
      const std::size_t outb_end = nbr_so_index + 1 < outb_face_offsets_.size()
                                     ? outb_face_offsets_[nbr_so_index + 1]
                                     : outb_face_slots_.size();
      const auto outb_index = outb_face_offsets_[nbr_so_index] + adj_outgoing_index;
      if (outb_index < outb_end)
      {
        const auto slot_index = outb_face_slots_[outb_index];
        auto& slot = lock_box.slots[slot_index];
        if (slot.first.has_value() and std::cmp_equal(slot.first.value(), face.neighbor_id) and
            (slot.second == adj_face_idx))
        {
          slot.first.reset();
          lock_box.free_slots.push(slot_index);
          found = true;
        }
      }
    }

    if (not found)
    {
      std::ostringstream oss;
      oss << "AAH sweep data: No lock-box slot was found for face " << f << " of local cell "
          << cell.local_id << " (neighbor local cell " << nbr_cell_id << ", adjacent face "
          << adj_face_idx << ", category " << face_categ << ", direction "
          << spds.GetOmega().PrintStr() << ", lock-box size " << lock_box.slots.size() << ").";
      OpenSnRuntimeError(oss.str());
    }
  }

  // Outgoing faces
  outb_face_offsets_.push_back(ToFaceIndex(outb_face_slots_.size(), "face offset"));
  for (auto f = 0; f < cell.faces.size(); ++f)
  {
    const CellFace& face = cell.faces[f];
    const auto& orientation = face_orientations[cell.local_id][f];

    if (orientation != FaceOrientation::OUTGOING)
      continue;

    const auto num_face_dofs = face.vertex_ids.size();
    const auto face_categ =
      static_cast<short>(grid_face_histogram.MapFaceHistogramBins(num_face_dofs));
    outb_face_categories_.push_back(face_categ);

    // Choose target lock box (default non-delayed)
    auto* target_lock_box = &lock_boxes[face_categ];

    // Mark as delayed ONLY if FAS says the outgoing edge from this cell to its
    // neighbor should be removed (cell -> neighbor)
    if (face.IsNeighborLocal(grid_ptr.get()))
    {
      const auto nbr_cell_id = face.GetNeighborLocalID(grid_ptr.get());
      if (is_fas_edge(cell_id, nbr_cell_id))
      {
        target_lock_box = &delayed_lock_box;
        mark_delayed(outb_face_categories_.back());
      }
    }

    auto& lock_box = *target_lock_box;

    // Track largest face
    largest_face_ = std::max(num_face_dofs, largest_face_);

    // Take the smallest free slot, or open a new one.
    if (not lock_box.free_slots.empty())
    {
      const auto slot_index = lock_box.free_slots.top();
      lock_box.free_slots.pop();
      lock_box.slots[slot_index] = {cell.global_id, static_cast<short>(f)};
      outb_face_slots_.push_back(slot_index);
    }
    else
    {
      outb_face_slots_.push_back(ToFaceIndex(lock_box.slots.size(), "lock-box slot"));
      lock_box.slots.emplace_back(cell.global_id, static_cast<short>(f));
    }

    // Non-local outgoing
    if (face.has_neighbor and not face.IsNeighborLocal(grid_ptr.get()))
    {
      const auto locJ = face.GetNeighborPartitionID(grid_ptr.get());
      const auto deplocI = spds.MapLocJToDeplocI(locJ);
      const auto face_slot = deplocI_face_dof_count_[deplocI];
      deplocI_face_dof_count_[deplocI] += face.vertex_ids.size();
      nonlocal_outb_face_deplocI_slot_.emplace_back(deplocI, face_slot);
      AddFaceViewToDepLocI(deplocI, cell.global_id, face_slot, face);
    }
  }
}

void
AAH_FLUDSCommonData::AddFaceViewToDepLocI(int deplocI,
                                          uint64_t cell_g_index,
                                          uint64_t face_slot,
                                          const CellFace& face)
{
  auto& idx_map = deploc_i_cell_idx_[deplocI];
  auto it = idx_map.find(cell_g_index);
  if (it != idx_map.end())
  {
    deplocI_cell_views_[deplocI][it->second].second.emplace_back(face_slot, face.vertex_ids);
  }
  else
  {
    const size_t pos = deplocI_cell_views_[deplocI].size();
    CompactCellView new_cell_view;
    new_cell_view.first = cell_g_index;
    new_cell_view.second.emplace_back(face_slot, face.vertex_ids);
    deplocI_cell_views_[deplocI].push_back(std::move(new_cell_view));
    idx_map.emplace(cell_g_index, pos);
  }
}

void
AAH_FLUDSCommonData::LocalIncidentMapping(const Cell& cell,
                                          const SPDS& spds,
                                          std::vector<uint64_t>& local_so_cell_mapping)
{

  const auto grid = spds.GetGrid();
  const auto& cell_nodal_mapping = grid_nodal_mappings_[cell.local_id];

  // Loop over faces but process only incident faces
  for (auto f = 0; f < cell.faces.size(); ++f)
  {
    const CellFace& face = cell.faces[f];
    const auto& orienation = spds.GetCellFaceOrientations()[cell.local_id][f];

    // Incident face
    if (orienation == FaceOrientation::INCOMING)
    {
      if (face.IsNeighborLocal(grid.get()))
      {
        // Find associated face for dof mapping
        auto adj_face_idx = cell_nodal_mapping[f].associated_face_;

        // Find associated face counter for slot lookup
        const auto& adj_cell = grid->GetGlobalCell(face.neighbor_id);
        const auto adj_so_index = local_so_cell_mapping[adj_cell.local_id];
        const auto& face_oris = spds.GetCellFaceOrientations()[adj_cell.local_id];
        int adj_f_counter = -1;

        int out_f = -1;
        for (auto af = 0; af < adj_cell.faces.size(); ++af)
        {
          if (face_oris[af] == FaceOrientation::OUTGOING)
          {
            ++out_f;
          }

          if (af == adj_face_idx)
          {
            adj_f_counter = out_f;
            break;
          }
        }

        // The upwind cell stores this face's data in the slot of its outgoing face. The face's
        // grid nodal mapping maps its nodes to the upwind face nodes.
        inco_face_slots_.push_back(
          outb_face_slots_[outb_face_offsets_[adj_so_index] + adj_f_counter]);
        inco_face_upwind_dofs_.push_back(cell_nodal_mapping[f].face_node_mapping_.data());
      } // if local
    } // if incident
  } // for incindent f
}

void
AAH_FLUDSCommonData::InitializeBetaElements(const SPDS& spds, int tag_index /*=0*/)
{

  const auto grid = spds.GetGrid();
  const auto& spls = spds.GetLocalSubgrid();

  // The first two major steps here are: Send delayed successor information
  // and Receive delayed predecessor information. The send portion is done
  // first because the delayed information does not follow the
  // Task Dependency Graph and hence when a location receives its delayed
  // information, the information might not have been sent yet.

  // Send delayed successor information
  const auto& location_successors = spds.GetLocationSuccessors();
  const auto& delayed_location_successors = spds.GetDelayedLocationSuccessors();
  std::vector<mpi::Request> send_requests;
  send_requests.resize(location_successors.size());
  std::vector<std::vector<int64_t>> multi_face_indices(location_successors.size(),
                                                       std::vector<int64_t>());
  for (auto deplocI = 0; deplocI < location_successors.size(); ++deplocI)
  {
    auto locJ = location_successors[deplocI];

    auto delayed_successor =
      std::find(delayed_location_successors.begin(), delayed_location_successors.end(), locJ);
    if ((delayed_successor == delayed_location_successors.end()))
      continue;

    std::vector<CompactCellView> cell_views = deplocI_cell_views_[deplocI];

    SerializeCellInfo(cell_views, multi_face_indices[deplocI], deplocI_face_dof_count_[deplocI]);

    send_requests[deplocI] =
      mpi_comm.isend(locJ, mpi::Tag{101 + tag_index}, multi_face_indices[deplocI]);

    // TODO: Watch eager limits on sent data

    deplocI_cell_views_[deplocI].clear();
    deplocI_cell_views_[deplocI].shrink_to_fit();
  }

  // Receive delayed predecessor information
  const auto& delayed_location_dependencies = spds.GetDelayedLocationDependencies();
  delayed_prelocI_cell_views_.resize(delayed_location_dependencies.size(),
                                     std::vector<CompactCellView>());
  delayed_prelocI_face_dof_count_.resize(delayed_location_dependencies.size(), 0);
  for (auto prelocI = 0; prelocI < delayed_location_dependencies.size(); ++prelocI)
  {
    auto locJ = delayed_location_dependencies[prelocI];

    std::vector<int64_t> face_indices;
    mpi_comm.recv(locJ, mpi::Tag{101 + tag_index}, face_indices);

    DeSerializeCellInfo(delayed_prelocI_cell_views_[prelocI],
                        &face_indices,
                        delayed_prelocI_face_dof_count_[prelocI]);
  }

  // The next two operations is to receive predecessor information followed
  // by the sending of successor information. The receives are blocking but
  // will cause a dead lock because the successor/predecessor combination
  // follows the TDG.

  // Receive predecessor information
  const auto& location_dependencies = spds.GetLocationDependencies();
  prelocI_cell_views_.resize(location_dependencies.size(), std::vector<CompactCellView>());
  prelocI_face_dof_count_.resize(location_dependencies.size(), 0);
  for (auto prelocI = 0; prelocI < location_dependencies.size(); ++prelocI)
  {
    auto locJ = location_dependencies[prelocI];

    std::vector<int64_t> face_indices;
    mpi_comm.recv(locJ, mpi::Tag{101 + tag_index}, face_indices);

    DeSerializeCellInfo(
      prelocI_cell_views_[prelocI], &face_indices, prelocI_face_dof_count_[prelocI]);
  }

  // Send successor information
  for (auto deplocI = 0; deplocI < location_successors.size(); ++deplocI)
  {
    auto locJ = location_successors[deplocI];

    auto delayed_successor =
      std::find(delayed_location_successors.begin(), delayed_location_successors.end(), locJ);
    if ((delayed_successor != delayed_location_successors.end()))
      continue;

    std::vector<CompactCellView> cell_views = deplocI_cell_views_[deplocI];

    SerializeCellInfo(cell_views, multi_face_indices[deplocI], deplocI_face_dof_count_[deplocI]);

    send_requests[deplocI] =
      mpi_comm.isend(locJ, mpi::Tag{101 + tag_index}, multi_face_indices[deplocI]);

    // TODO: Watch eager limits on sent data

    deplocI_cell_views_[deplocI].clear();
    deplocI_cell_views_[deplocI].shrink_to_fit();
  }

  // Verify sends completed
  for (auto deplocI = 0; deplocI < location_successors.size(); ++deplocI)
    mpi::wait(send_requests[deplocI]);
  multi_face_indices.clear();
  multi_face_indices.shrink_to_fit();

  // Map each cell id directly to its entry in the incoming cell views
  std::vector<std::unordered_map<uint64_t, size_t>> preloc_i_idx(prelocI_cell_views_.size());
  for (size_t pi = 0; pi < prelocI_cell_views_.size(); ++pi)
    for (size_t c = 0; c < prelocI_cell_views_[pi].size(); ++c)
      preloc_i_idx[pi].emplace(prelocI_cell_views_[pi][c].first, c);

  std::vector<std::unordered_map<uint64_t, size_t>> dpreloc_i_idx(
    delayed_prelocI_cell_views_.size());
  for (size_t pi = 0; pi < delayed_prelocI_cell_views_.size(); ++pi)
    for (size_t c = 0; c < delayed_prelocI_cell_views_[pi].size(); ++c)
      dpreloc_i_idx[pi].emplace(delayed_prelocI_cell_views_[pi][c].first, c);

  for (auto csoi = 0; csoi < spls.size(); ++csoi)
  {
    auto cell_local_index = spls[csoi];
    const auto& cell = grid->GetLocalCell(cell_local_index);

    NonLocalIncidentMapping(cell, spds, preloc_i_idx, dpreloc_i_idx);
  }

  deplocI_cell_views_.clear();
  deplocI_cell_views_.shrink_to_fit();
  deploc_i_cell_idx_.clear();
  deploc_i_cell_idx_.shrink_to_fit();

  prelocI_cell_views_.clear();
  prelocI_cell_views_.shrink_to_fit();

  delayed_prelocI_cell_views_.clear();
  delayed_prelocI_cell_views_.shrink_to_fit();

  // Clear unnecessary data
  auto empty_vector = std::vector<std::vector<CompactCellView>>(0);
  deplocI_cell_views_.swap(empty_vector);

  empty_vector = std::vector<std::vector<CompactCellView>>(0);
  prelocI_cell_views_.swap(empty_vector);

  empty_vector = std::vector<std::vector<CompactCellView>>(0);
  delayed_prelocI_cell_views_.swap(empty_vector);
}

void
AAH_FLUDSCommonData::SerializeCellInfo(std::vector<CompactCellView>& cell_views,
                                       std::vector<int64_t>& face_indices,
                                       uint64_t num_face_dofs)
{

  const size_t num_cells = cell_views.size();

  // First entry is number of face dofs
  face_indices.push_back(static_cast<int64_t>(num_face_dofs));

  // Second entry is amount of cells
  face_indices.push_back(static_cast<int64_t>(num_cells));

  // Third entry is negative global cell index
  // Each time a negative entry occurs it denotes a cell face but
  // the actual number is -cell_g_index-1. The offset is necessary
  // for evaluating the negative. The offset is restored during the
  // deserialization process.
  // It is followed by a positive number which is the store location
  // of the face
  for (size_t c = 0; c < num_cells; ++c)
  {
    auto glob_index = -static_cast<int64_t>(cell_views[c].first) - 1;

    std::vector<CompactFaceView>& cell_face_views = cell_views[c].second;

    size_t num_faces = cell_face_views.size();
    for (size_t f = 0; f < num_faces; ++f)
    {
      face_indices.push_back(glob_index);
      face_indices.push_back(cell_face_views[f].first);
      std::vector<uint64_t>& face_vertices = cell_face_views[f].second;

      size_t num_verts = face_vertices.size();
      for (size_t fi = 0; fi < num_verts; ++fi)
      {
        face_indices.push_back(static_cast<int>(face_vertices[fi]));
      }
    }
  }
}

void
AAH_FLUDSCommonData::DeSerializeCellInfo(std::vector<CompactCellView>& cell_views,
                                         std::vector<int64_t>* face_indices,
                                         int64_t& num_face_dofs)
{

  num_face_dofs = (*face_indices)[0];
  auto num_cells = (*face_indices)[1];

  cell_views.clear();
  cell_views.reserve(num_cells);

  int k = 2;
  int64_t last_cell = -1;
  int c = -1; // cell counter
  int f = -1;
  while (k < face_indices->size())
  {
    auto entry = (*face_indices)[k];
    // Cell/Face indicator
    if (entry < 0)
    {
      if (-entry != last_cell)
      {
        cell_views.emplace_back();
        c++;
        cell_views[c].first = -entry - 1;

        cell_views[c].second.emplace_back();
        f = 0;

        last_cell = -entry;

        cell_views[c].second[f].first = (*face_indices)[k + 1];
        k++;
      }
      else
      {
        cell_views[c].second.emplace_back();
        f++;

        cell_views[c].second[f].first = (*face_indices)[k + 1];
        k++;
      }
    }
    // Face vertex
    else
    {
      cell_views[c].second[f].second.push_back(entry);
    }
    k++;
  } // while k
}

void
AAH_FLUDSCommonData::NonLocalIncidentMapping(
  const Cell& cell,
  const SPDS& spds,
  const std::vector<std::unordered_map<uint64_t, size_t>>& preloc_i_idx,
  const std::vector<std::unordered_map<uint64_t, size_t>>& dpreloc_i_idx)
{

  const auto grid = spds.GetGrid();

  // Loop over faces but process only incident faces
  for (auto f = 0; f < cell.faces.size(); ++f)
  {
    const CellFace& face = cell.faces[f];
    const auto& orientation = spds.GetCellFaceOrientations()[cell.local_id][f];

    // Incident face
    if (orientation == FaceOrientation::INCOMING)
    {
      if ((face.has_neighbor) and (!face.IsNeighborLocal(grid.get())))
      {
        // Find prelocI
        auto locJ = face.GetNeighborPartitionID(grid.get());
        auto prelocI = spds.MapLocJToPrelocI(locJ);

        const auto face_context = [&]
        {
          return "cell " + std::to_string(cell.global_id) + " face " + std::to_string(f) +
                 " (neighbor partition " + std::to_string(locJ) + ")";
        };

        // Build vertex set once per face. It is reused in both the prelocI and delayed branches.
        const std::unordered_set<uint64_t> cfvid_set(face.vertex_ids.begin(),
                                                     face.vertex_ids.end());

        if (prelocI >= 0)
        {
          // Find the cell in prelocI cell views via hash lookup
          const auto cell_it = preloc_i_idx[prelocI].find(face.neighbor_id);
          if (cell_it == preloc_i_idx[prelocI].end())
          {
            OpenSnRuntimeError("AAH sweep data: The predecessor cell " +
                               std::to_string(face.neighbor_id) + " of " + face_context() +
                               " was not found.");
          }
          const size_t adj_cell = cell_it->second;

          // Find associated face via vertex-set membership
          CompactCellView* adj_cell_view = &prelocI_cell_views_[prelocI][adj_cell];
          int adj_face_idx = -1, af = -1;
          for (const auto& adj_face : adj_cell_view->second)
          {
            ++af;
            const auto& afvids = adj_face.second;
            if (afvids.size() != face.vertex_ids.size())
              continue;
            bool match = true;
            for (uint64_t vid : afvids)
              if (!cfvid_set.count(vid))
              {
                match = false;
                break;
              }
            if (match)
            {
              adj_face_idx = af;
              break;
            }
          }
          OpenSnRuntimeErrorIf(adj_face_idx < 0,
                               "AAH sweep data: The face of predecessor cell " +
                                 std::to_string(face.neighbor_id) + " that matches " +
                                 face_context() + " was not found.");

          // Map dofs
          std::pair<int64_t, std::vector<int64_t>> dof_mapping;
          dof_mapping.first = adj_cell_view->second[adj_face_idx].first;
          std::vector<uint64_t>* adj_face_verts = &adj_cell_view->second[adj_face_idx].second;
          for (auto fv = 0; fv < face.vertex_ids.size(); ++fv)
          {
            bool match_found = false;
            for (auto afv = 0; afv < adj_face_verts->size(); ++afv)
            {
              if (face.vertex_ids[fv] == adj_face_verts->operator[](afv))
              {
                match_found = true;
                dof_mapping.second.push_back(afv);
                break;
              }
            }

            OpenSnRuntimeErrorIf(not match_found,
                                 "AAH sweep data: Vertex " + std::to_string(face.vertex_ids[fv]) +
                                   " of " + face_context() +
                                   " is not on the matching face of predecessor cell " +
                                   std::to_string(face.neighbor_id) + ".");
          }

          // Push back final face info
          std::pair<int, std::pair<int64_t, std::vector<int64_t>>> inc_face_prelocI_info;
          inc_face_prelocI_info.first = prelocI;
          inc_face_prelocI_info.second = std::pair<int64_t, std::vector<int64_t>>(dof_mapping);

          std::pair<int, std::pair<int64_t, std::vector<int64_t>>> empty_delayed_info;
          empty_delayed_info.first = prelocI;

          nonlocal_inc_face_prelocI_slot_dof_.push_back(inc_face_prelocI_info);
          delayed_nonlocal_inc_face_prelocI_slot_dof_.push_back(empty_delayed_info);
        } // If not delayed predecessor

        else
        {
          int delayed_preLocI = abs(prelocI) - 1;
          // Find the cell via hash lookup
          const auto dcell_it = dpreloc_i_idx[delayed_preLocI].find(face.neighbor_id);
          if (dcell_it == dpreloc_i_idx[delayed_preLocI].end())
          {
            OpenSnRuntimeError("AAH sweep data: The delayed predecessor cell " +
                               std::to_string(face.neighbor_id) + " of " + face_context() +
                               " was not found.");
          }
          const size_t ass_cell = dcell_it->second;

          // Find associated face via vertex-set membership (same cfvid_set built above)
          CompactCellView* adj_cell_view = &delayed_prelocI_cell_views_[delayed_preLocI][ass_cell];
          int adj_face_idx = -1;
          for (size_t af = 0; af < adj_cell_view->second.size(); ++af)
          {
            const auto& afvids = adj_cell_view->second[af].second;
            if (afvids.size() != face.vertex_ids.size())
              continue;
            bool match = true;
            for (uint64_t vid : afvids)
              if (!cfvid_set.count(vid))
              {
                match = false;
                break;
              }
            if (match)
            {
              adj_face_idx = static_cast<int>(af);
              break;
            }
          }
          OpenSnRuntimeErrorIf(adj_face_idx < 0,
                               "AAH sweep data: The face of predecessor cell " +
                                 std::to_string(face.neighbor_id) + " that matches " +
                                 face_context() + " was not found.");

          // Map dofs
          std::pair<int64_t, std::vector<int64_t>> dof_mapping;
          dof_mapping.first = adj_cell_view->second[adj_face_idx].first;
          std::vector<uint64_t>* adj_face_verts = &adj_cell_view->second[adj_face_idx].second;
          for (auto fv = 0; fv < face.vertex_ids.size(); ++fv)
          {
            bool match_found = false;
            for (auto afv = 0; afv < adj_face_verts->size(); ++afv)
            {
              if (face.vertex_ids[fv] == adj_face_verts->operator[](afv))
              {
                match_found = true;
                dof_mapping.second.push_back(afv);
                break;
              }
            }

            OpenSnRuntimeErrorIf(not match_found,
                                 "AAH sweep data: Vertex " + std::to_string(face.vertex_ids[fv]) +
                                   " of " + face_context() +
                                   " is not on the matching face of predecessor cell " +
                                   std::to_string(face.neighbor_id) + ".");
          }

          // Push back final face info
          std::pair<int, std::pair<int64_t, std::vector<int64_t>>> inc_face_prelocI_info;
          inc_face_prelocI_info.first = delayed_preLocI;
          inc_face_prelocI_info.second = std::pair<int64_t, std::vector<int64_t>>(dof_mapping);

          std::pair<int, std::pair<int64_t, std::vector<int64_t>>> delayed_info;
          delayed_info.first = -(delayed_preLocI + 1);

          delayed_nonlocal_inc_face_prelocI_slot_dof_.push_back(inc_face_prelocI_info);
          nonlocal_inc_face_prelocI_slot_dof_.push_back(delayed_info);
        } // If delayed predecessor

      } // if not local and not boundary
    } // if incident
  } // for incindent f
}

} // namespace opensn
