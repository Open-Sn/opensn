// SPDX-FileCopyrightText: 2024 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep/spds/cbc.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep/sweep_setup_error.h"
#include "framework/mesh/mesh/mesh.h"
#include "framework/logging/log.h"
#include "framework/runtime.h"
#include "framework/graphs/feedback_arc_set.h"
#include "caliper/cali.h"
#include <boost/concept/assert.hpp>
#include <boost/graph/graph_concepts.hpp>
#include <boost/graph/graph_traits.hpp>
#include <boost/graph/strong_components.hpp>
#include <boost/graph/topological_sort.hpp>
#include <boost/iterator/counting_iterator.hpp>
#include <boost/property_map/property_map.hpp>
#include <boost/unordered/unordered_flat_map.hpp>
#include <algorithm>
#include <array>
#include <cassert>
#include <cmath>
#include <cstdint>
#include <iterator>
#include <limits>
#include <map>
#include <numeric>
#include <set>
#include <stdexcept>
#include <unordered_map>
#include <utility>

namespace opensn
{

namespace
{

std::uint32_t
CheckedCBCTaskCount(std::uint32_t count, std::size_t increment)
{
  if (increment > std::numeric_limits<std::uint32_t>::max() - count)
    throw std::length_error("CBC task count exceeds its 32-bit storage range.");
  return count + static_cast<std::uint32_t>(increment);
}

std::uint64_t
PackDirectedEdge(const std::uint32_t upstream_id, const std::uint32_t downstream_id) noexcept
{
  // Each uint32_t endpoint occupies one half of the uint64_t key.
  return (static_cast<std::uint64_t>(upstream_id) << 32) |
         static_cast<std::uint64_t>(downstream_id);
}

// Boost.Graph view of the cell successor lists in CSR form. Each cell keeps the order of its
// successor list, as an adjacency_list with vecS out-edges does. A depth-first search therefore
// visits the cells in the same order and gives the same topological order.
struct CellSuccessorGraph
{
  using vertex_descriptor = std::size_t;
  using edge_descriptor = std::size_t;
  using directed_category = boost::directed_tag;
  using edge_parallel_category = boost::allow_parallel_edge_tag;
  struct traversal_category : boost::incidence_graph_tag, boost::vertex_list_graph_tag
  {
  };
  using out_edge_iterator = boost::counting_iterator<std::size_t>;
  using vertex_iterator = boost::counting_iterator<std::size_t>;
  using degree_size_type = std::size_t;
  using vertices_size_type = std::size_t;
  using edges_size_type = std::size_t;
  static vertex_descriptor null_vertex() { return std::numeric_limits<std::size_t>::max(); }

  explicit CellSuccessorGraph(
    const std::vector<std::vector<std::pair<std::uint32_t, double>>>& successors)
    : offsets(successors.size() + 1, 0)
  {
    for (std::size_t cell = 0; cell < successors.size(); ++cell)
      offsets[cell + 1] = offsets[cell] + successors[cell].size();
    targets.reserve(offsets.back());
    for (const auto& row : successors)
      for (const auto& [successor, weight] : row)
        targets.push_back(successor);
  }

  std::vector<std::size_t> offsets;
  std::vector<std::uint32_t> targets;
};

// IncidenceGraph and VertexListGraph (found by argument-dependent lookup).
std::pair<CellSuccessorGraph::out_edge_iterator, CellSuccessorGraph::out_edge_iterator>
out_edges(std::size_t cell, const CellSuccessorGraph& graph)
{
  return {CellSuccessorGraph::out_edge_iterator(graph.offsets[cell]),
          CellSuccessorGraph::out_edge_iterator(graph.offsets[cell + 1])};
}
std::size_t
out_degree(std::size_t cell, const CellSuccessorGraph& graph)
{
  return graph.offsets[cell + 1] - graph.offsets[cell];
}
std::size_t
target(std::size_t edge, const CellSuccessorGraph& graph)
{
  return graph.targets[edge];
}
std::size_t
source(std::size_t edge, const CellSuccessorGraph& graph)
{
  return static_cast<std::size_t>(std::ranges::upper_bound(graph.offsets, edge) -
                                  graph.offsets.begin() - 1);
}
std::pair<CellSuccessorGraph::vertex_iterator, CellSuccessorGraph::vertex_iterator>
vertices(const CellSuccessorGraph& graph)
{
  return {CellSuccessorGraph::vertex_iterator(0),
          CellSuccessorGraph::vertex_iterator(graph.offsets.size() - 1)};
}
std::size_t
num_vertices(const CellSuccessorGraph& graph)
{
  return graph.offsets.size() - 1;
}

BOOST_CONCEPT_ASSERT((boost::IncidenceGraphConcept<CellSuccessorGraph>));
BOOST_CONCEPT_ASSERT((boost::VertexListGraphConcept<CellSuccessorGraph>));

// Append the cells in reverse topological order. Throw boost::not_a_dag for a cycle.
template <typename CellGraph, typename IndexMap>
void
AppendReverseTopologicalOrder(const CellGraph& graph,
                              IndexMap index,
                              std::size_t num_cells,
                              std::vector<std::uint32_t>& order)
{
  // An explicit color map avoids analyzer false positives in Boost's shared_array map.
  std::vector<boost::default_color_type> colors(num_cells, boost::white_color);
  boost::topological_sort(
    graph,
    std::back_inserter(order),
    boost::color_map(boost::make_iterator_property_map(colors.begin(), index))); // NOLINT
}

} // namespace

CBC_SPDS::CBC_SPDS(int id,
                   const Vector3& omega,
                   const std::shared_ptr<Mesh>& grid,
                   std::shared_ptr<const SPDSFaceNeighborInfoVec> face_neighbor_info,
                   bool allow_cycles,
                   TaskStorage task_storage)
  : SPDS(omega, grid),
    face_neighbor_info_(std::move(face_neighbor_info)),
    id_(id),
    allow_cycles_(allow_cycles),
    task_storage_(task_storage)
{
  CALI_CXX_MARK_SCOPE("CBC_SPDS::CBC_SPDS");
  if (not face_neighbor_info_)
    throw std::invalid_argument("CBC_SPDS requires face neighbor information.");
  const auto& neighbors = *face_neighbor_info_;

  const auto num_loc_cells = grid->GetLocalCellCount();
  if (neighbors.size() != num_loc_cells)
    throw std::invalid_argument("CBC_SPDS requires a neighbor row for each local cell.");
  for (const auto& cell : grid->GetLocalCells())
    if (neighbors[cell->local_id].size() != cell->faces.size())
      throw std::invalid_argument("CBC_SPDS requires a neighbor entry for each local face.");
  if (task_storage_ == TaskStorage::HOST_CSR)
    CheckedCBCTaskCount(0, num_loc_cells);

  // Free the cell graph before CBC builds the tasks.
  {
    std::vector<std::vector<std::pair<std::uint32_t, double>>> cell_successors(num_loc_cells);
    std::vector<int> location_successors;
    std::vector<int> location_dependencies;

    PopulateCellRelationships(
      omega, neighbors, location_dependencies, location_successors, cell_successors);

    location_successors_ = std::move(location_successors);
    location_dependencies_ = std::move(location_dependencies);

    // Only the cycle cut needs a mutable cell graph.
    Graph local_cell_graph;
    bool sort_successor_lists = not allow_cycles;

    // Use the face-node count as the cut weight to favor smaller delayed banks.
    if (allow_cycles) // NOLINT
    {
      std::vector<LocalFaceEdge> face_edges;
      for (const auto& cell_ptr : grid->GetLocalCells())
      {
        const auto& cell = *cell_ptr;
        const auto& cell_neighbors = neighbors[cell.local_id];
        for (std::size_t f = 0; f < cell.faces.size(); ++f)
        {
          const auto& neighbor = cell_neighbors[f];
          if (cell_face_orientations_[cell.local_id][f] == FaceOrientation::OUTGOING and
              neighbor.neighbor_local)
            face_edges.push_back({static_cast<std::uint32_t>(cell.local_id),
                                  neighbor.neighbor_local_id,
                                  static_cast<double>(cell.faces[f].vertex_ids.size())});
        }
      }

      local_cell_graph = Graph(num_loc_cells);
      local_sweep_fas_ = RemoveLocalCellCycles(local_cell_graph, face_edges);
      for (const auto& [upwind, downwind] : local_sweep_fas_)
        delayed_local_dependency_set_.insert(PackDirectedEdge(upwind, downwind));
      sort_successor_lists =
        task_storage_ == TaskStorage::DEVICE_TASKS and local_sweep_fas_.empty();
    }

    // The order has one entry per cell. Reserve it so that it keeps no spare capacity.
    spls_.clear();
    spls_.reserve(num_loc_cells);
    try
    {
      if (sort_successor_lists)
        AppendReverseTopologicalOrder(CellSuccessorGraph(cell_successors),
                                      boost::typed_identity_property_map<std::size_t>(),
                                      num_loc_cells,
                                      spls_);
      else
        AppendReverseTopologicalOrder(local_cell_graph,
                                      boost::get(boost::vertex_index, local_cell_graph),
                                      num_loc_cells,
                                      spls_);
    }
    catch (const boost::not_a_dag&)
    {
      throw std::logic_error(
        "CBC_SPDS: Cyclic dependencies found in the local cell graph.\n"
        "Set allow_cycles=True in the groupset to lag the faces that close the cycles.");
    }
    std::reverse(spls_.begin(), spls_.end());
  }

  BuildTaskList();
}

std::vector<std::pair<std::uint32_t, std::uint32_t>>
CBC_SPDS::RemoveLocalCellCycles(Graph& graph, const std::vector<LocalFaceEdge>& face_edges)
{
  std::unordered_map<std::uint64_t, std::size_t> pair_index;
  std::vector<LocalFaceEdge> cell_edges;
  cell_edges.reserve(face_edges.size());
  for (const auto& edge : face_edges)
  {
    assert(edge.upwind != edge.downwind);
    const auto [it, inserted] =
      pair_index.try_emplace(PackDirectedEdge(edge.upwind, edge.downwind), cell_edges.size());
    if (inserted)
      cell_edges.push_back(edge);
    else
      cell_edges[it->second].weight += edge.weight;
  }
  for (const auto& edge : cell_edges)
    boost::add_edge(edge.upwind, edge.downwind, edge.weight, graph);

  const auto edges_to_remove = RemoveCyclicDependencies(graph);
  std::vector<std::pair<std::uint32_t, std::uint32_t>> removed_pairs;
  removed_pairs.reserve(edges_to_remove.size());
  for (const auto& [upwind, downwind] : edges_to_remove)
    removed_pairs.emplace_back(static_cast<std::uint32_t>(upwind),
                               static_cast<std::uint32_t>(downwind));
#ifndef NDEBUG
  const std::set<std::pair<std::uint32_t, std::uint32_t>> unique_pairs(removed_pairs.begin(),
                                                                       removed_pairs.end());
  assert(unique_pairs.size() == removed_pairs.size());
#endif
  return removed_pairs;
}

void
CBC_SPDS::PublishTasks(PendingTasks pending) noexcept
{
  device_task_rows_ = {};
  task_list_ = std::move(pending.tasks);
  host_task_graph_ = std::move(pending.host_graph);
  initial_task_dependency_counts_ = std::move(pending.dependency_counts);
  initial_ready_tasks_ = std::move(pending.ready_tasks);
}

void
CBC_SPDS::BuildTaskList()
{
  PublishTasks(MakeTaskList(remote_cycle_faces_));
}

CBC_SPDS::PendingTasks
CBC_SPDS::MakeTaskList(std::span<const std::uint32_t> remote_cuts) const
{
  CALI_CXX_MARK_SCOPE("CBC_SPDS::BuildTaskList");

  if (task_storage_ == TaskStorage::HOST_CSR)
    return MakeHostTaskGraph(remote_cuts);

  PendingTasks pending;

  const auto& grid = *grid_;
  constexpr auto INCOMING = FaceOrientation::INCOMING;
  constexpr auto OUTGOING = FaceOrientation::OUTGOING;

  pending.tasks.assign(grid.GetLocalCellCount(), Task{});
  pending.dependency_counts.assign(pending.tasks.size(), 0);
  for (const auto& cell_ptr : grid.GetLocalCells())
  {
    const auto& cell = *cell_ptr;
    const auto num_faces = cell.faces.size();
    unsigned int num_dependencies = 0;
    std::vector<std::uint32_t> successors;
    successors.reserve(num_faces);

    const auto& cell_neighbors = GetFaceNeighborInfo()[cell.local_id];
    for (std::size_t f = 0; f < num_faces; ++f)
    {
      const auto& neighbor = cell_neighbors[f];
      const auto& orientation = cell_face_orientations_[cell.local_id][f];

      if (orientation == INCOMING)
      {
        if (neighbor.has_neighbor)
        {
          if (neighbor.neighbor_local)
          {
            const auto upwind_local_id = neighbor.neighbor_local_id;
            if (allow_cycles_ and IsDelayedLocalDependency(upwind_local_id, cell.local_id))
              continue;
          }
          else
          {
            if (std::ranges::binary_search(remote_cuts, GetCellFaceOffsets()[cell.local_id] + f))
              continue;
          }

          ++num_dependencies;
        }
      }
      else if (orientation == OUTGOING)
      {
        if (neighbor.neighbor_local)
        {
          const auto successor_local_id = neighbor.neighbor_local_id;
          if (allow_cycles_ and IsDelayedLocalDependency(cell.local_id, successor_local_id))
            continue;

          successors.push_back(successor_local_id);
        }
      }
    }

    pending.tasks[cell.local_id] = {
      num_dependencies, std::move(successors), cell.local_id, &cell, false};
    pending.dependency_counts[cell.local_id] = num_dependencies;
  }

  for (std::uint32_t task = 0; task < pending.dependency_counts.size(); ++task)
    if (pending.dependency_counts[task] == 0)
      pending.ready_tasks.push_back(task);

  if (not host_task_graph_.successor_offsets.empty())
    pending.host_graph = MakeHostTaskGraphFromTasks(pending.tasks);
  return pending;
}

void
CBC_SPDS::BuildHostTaskGraph()
{
  PublishTasks(MakeHostTaskGraph(remote_cycle_faces_));
}

CBC_SPDS::PendingTasks
CBC_SPDS::MakeHostTaskGraph(std::span<const std::uint32_t> remote_cuts) const
{
  const auto& grid = *grid_;
  const std::size_t num_cells = CheckedCBCTaskCount(0, grid.GetLocalCellCount());
  if (num_cells == std::numeric_limits<std::size_t>::max())
    throw std::length_error("CBC host task offsets require a final sentinel entry.");
  PendingTasks pending;
  auto& graph = pending.host_graph;
  graph.cells.resize(num_cells);
  graph.successor_offsets.resize(static_cast<std::size_t>(num_cells) + 1, 0);
  pending.dependency_counts.resize(num_cells);

  // Mesh::AddGlobalCell assigns local IDs in GetLocalCells() order.
  std::uint32_t num_edges = 0;
  for (const auto& cell_ptr : grid.GetLocalCells())
  {
    const auto& cell = *cell_ptr;
    CheckedCBCTaskCount(0, cell.faces.size());
    graph.cells[cell.local_id] = &cell;
    const auto& cell_neighbors = GetFaceNeighborInfo()[cell.local_id];
    for (std::size_t f = 0; f < cell.faces.size(); ++f)
    {
      const auto& neighbor = cell_neighbors[f];
      if (cell_face_orientations_[cell.local_id][f] == FaceOrientation::OUTGOING and
          neighbor.neighbor_local)
      {
        const auto successor = neighbor.neighbor_local_id;
        if (not(allow_cycles_ and IsDelayedLocalDependency(cell.local_id, successor)))
          num_edges = CheckedCBCTaskCount(num_edges, 1);
      }
    }
    graph.successor_offsets[cell.local_id + 1] = num_edges;
  }
  graph.successors.resize(num_edges);

  for (const auto& cell_ptr : grid.GetLocalCells())
  {
    const auto& cell = *cell_ptr;
    auto edge = graph.successor_offsets[cell.local_id];
    auto& dependencies = pending.dependency_counts[cell.local_id];
    const auto& cell_neighbors = GetFaceNeighborInfo()[cell.local_id];
    for (std::size_t f = 0; f < cell.faces.size(); ++f)
    {
      const auto& neighbor = cell_neighbors[f];
      const auto orientation = cell_face_orientations_[cell.local_id][f];
      if (orientation == FaceOrientation::INCOMING and neighbor.has_neighbor)
      {
        if (neighbor.neighbor_local)
        {
          const auto upwind = neighbor.neighbor_local_id;
          if (allow_cycles_ and IsDelayedLocalDependency(upwind, cell.local_id))
            continue;
        }
        else
        {
          if (std::ranges::binary_search(remote_cuts, GetCellFaceOffsets()[cell.local_id] + f))
            continue;
        }
        ++dependencies; // Bounded by the checked face count for this cell.
      }
      else if (orientation == FaceOrientation::OUTGOING and neighbor.neighbor_local)
      {
        const auto successor = neighbor.neighbor_local_id;
        if (not(allow_cycles_ and IsDelayedLocalDependency(cell.local_id, successor)))
          graph.successors[edge++] = successor;
      }
    }
    assert(edge == graph.successor_offsets[cell.local_id + 1]);
  }

  for (std::uint32_t task = 0; task < num_cells; ++task)
    if (pending.dependency_counts[task] == 0)
      pending.ready_tasks.push_back(task);

  return pending;
}

const std::vector<Task>&
CBC_SPDS::GetTaskList() const
{
  if (task_storage_ != TaskStorage::DEVICE_TASKS)
    throw std::logic_error("CBC_SPDS::GetTaskList requires DEVICE_TASKS storage.");
  return task_list_;
}

const CBC_SPDS::DeviceTaskRows&
CBC_SPDS::PrepareDeviceTaskRows(bool local_levels) const
{
  const auto& tasks = GetTaskList();
  auto& cached = device_task_rows_[local_levels];
  if (not cached.offsets.empty())
    return cached;

  DeviceTaskRows rows{{0}, {}};
  if (local_levels)
  {
    // Match the order in which the last predecessor releases each cell during a sweep.
    auto dependencies = initial_task_dependency_counts_;
    CheckedCBCTaskCount(0, tasks.size());
    rows.cells.reserve(tasks.size());
    rows.cells = initial_ready_tasks_;
    for (std::size_t first = 0; first < rows.cells.size();)
    {
      const auto end = rows.cells.size();
      rows.offsets.push_back(static_cast<std::uint32_t>(end));
      for (; first < end; ++first)
        for (const auto cell : tasks[rows.cells[first]].successors)
          if (--dependencies[cell] == 0)
            rows.cells.push_back(cell);
    }
    if (rows.cells.size() != tasks.size())
      throw std::logic_error("Device CBC could not order every cell of a local angle set.");
  }
  else
  {
    std::uint32_t count = 0;
    for (const auto& task : tasks)
    {
      count = CheckedCBCTaskCount(count, task.successors.size());
      rows.cells.insert(rows.cells.end(), task.successors.begin(), task.successors.end());
      rows.offsets.push_back(count);
    }
  }
  cached = std::move(rows);
  return cached;
}

void
CBC_SPDS::BuildHostTaskGraphFromTasks() const
{
  host_task_graph_ = MakeHostTaskGraphFromTasks(task_list_);
}

CBC_SPDS::HostTaskGraph
CBC_SPDS::MakeHostTaskGraphFromTasks(std::span<const Task> tasks)
{
  const std::size_t num_cells = CheckedCBCTaskCount(0, tasks.size());
  if (num_cells == std::numeric_limits<std::size_t>::max())
    throw std::length_error("CBC host task offsets require a final sentinel entry.");
  CBC_SPDS::HostTaskGraph graph;
  graph.cells.resize(num_cells);
  graph.successor_offsets.resize(num_cells + 1, 0);
  std::uint32_t num_edges = 0;
  for (std::size_t cell = 0; cell < num_cells; ++cell)
  {
    graph.cells[cell] = tasks[cell].cell_ptr;
    num_edges = CheckedCBCTaskCount(num_edges, tasks[cell].successors.size());
    graph.successor_offsets[cell + 1] = num_edges;
  }
  graph.successors.resize(num_edges);
  for (std::size_t cell = 0; cell < num_cells; ++cell)
    if (not tasks[cell].successors.empty())
      std::copy(tasks[cell].successors.begin(),
                tasks[cell].successors.end(),
                graph.successors.begin() + graph.successor_offsets[cell]);
  return graph;
}

const CBC_SPDS::HostTaskGraph&
CBC_SPDS::PrepareHostTaskGraph() const
{
  if (host_task_graph_.successor_offsets.empty())
    BuildHostTaskGraphFromTasks();
  return host_task_graph_;
}

const CBC_SPDS::HostTaskGraph&
CBC_SPDS::GetHostTaskGraph() const
{
  if (host_task_graph_.successor_offsets.empty())
    throw std::logic_error("CBC_SPDS::GetHostTaskGraph requires host setup first.");
  return host_task_graph_;
}

bool
CBC_SPDS::IsDelayedLocalDependency(const std::uint32_t upwind_local_id,
                                   const std::uint32_t downwind_local_id) const noexcept
{
  return delayed_local_dependency_set_.contains(
    PackDirectedEdge(upwind_local_id, downwind_local_id));
}

std::span<const std::uint32_t>
CBC_SPDS::GetLocalSuccessors(const std::uint32_t cell) const
{
  if (task_storage_ == TaskStorage::DEVICE_TASKS)
    return task_list_.at(cell).successors;
  const auto first = host_task_graph_.successor_offsets.at(cell);
  const auto end = host_task_graph_.successor_offsets.at(static_cast<std::size_t>(cell) + 1);
  return std::span<const std::uint32_t>(host_task_graph_.successors).subspan(first, end - first);
}

void
CBC_SPDS::ApplyRemoteCycleFaces(std::vector<std::uint32_t> faces)
{
  if (faces.empty() and remote_cycle_faces_.empty())
    return;
  PublishRemoteCycleFaces(StageRemoteCycleFaces(std::move(faces)));
}

CBC_SPDS::PendingCuts
CBC_SPDS::StageRemoteCycleFaces(std::vector<std::uint32_t> faces) const
{
  if (not allow_cycles_ and (not faces.empty() or not remote_cycle_faces_.empty()))
    throw std::logic_error("CBC requires allow_cycles=True for remote cuts.");
  std::ranges::sort(faces);
  const auto& offsets = GetCellFaceOffsets();
  if ((not faces.empty() and faces.back() >= offsets.back()) or
      std::ranges::adjacent_find(faces) != faces.end())
    throw std::logic_error("CBC cut face indices are invalid.");
  for (const auto index : faces)
  {
    const auto cell_id = std::ranges::upper_bound(offsets, index) - offsets.begin() - 1;
    const auto face_id = index - offsets[cell_id];
    const auto& neighbor = GetFaceNeighborInfo()[cell_id][face_id];
    if (not neighbor.has_neighbor or neighbor.neighbor_local or
        cell_face_orientations_[cell_id][face_id] == FaceOrientation::PARALLEL)
      throw std::logic_error("CBC remote cut must name a directed remote face.");
  }
  auto tasks = MakeTaskList(faces);
  return {std::move(faces), std::move(tasks)};
}

void
CBC_SPDS::PublishRemoteCycleFaces(PendingCuts pending) noexcept
{
  remote_cycle_faces_ = std::move(pending.faces);
  PublishTasks(std::move(pending.tasks));
}

bool
CBC_SPDS::IsDelayedRemoteFace(const std::uint32_t cell, const unsigned int face) const
{
  return not remote_cycle_faces_.empty() and
         std::ranges::binary_search(remote_cycle_faces_, GetCellFaceOffsets()[cell] + face);
}

std::string
CBC_SPDS::CheckGlobalCellCycles() const
{
  if (allow_cycles_)
    throw std::logic_error("CBC global no-lag validation requires allow_cycles=False");
  const auto components = GetCyclicRankPeers(location_dependencies_, location_successors_);
  if (not components.any_cycle)
    return {};
  std::vector<std::uint64_t> ids;
  std::vector<std::uint32_t> successor_offsets(1, 0), successors;
  std::vector<BoundaryEdge> incoming, outgoing;
  detail::RunSweepSetupCollectively(
    [&]
    {
      if (components.peers.empty())
        return;
      const auto num_cells = grid_->GetLocalCellCount();
      ids.resize(num_cells);
      successor_offsets.assign(num_cells + 1, 0);
      for (std::uint32_t cell = 0; cell < num_cells; ++cell)
        successor_offsets[cell + 1] =
          successor_offsets[cell] + static_cast<std::uint32_t>(GetLocalSuccessors(cell).size());
      successors.reserve(successor_offsets.back());
      for (std::uint32_t cell = 0; cell < num_cells; ++cell)
      {
        const auto row = GetLocalSuccessors(cell);
        successors.insert(successors.end(), row.begin(), row.end());
      }
      for (const auto& cell_ptr : grid_->GetLocalCells())
      {
        const auto& cell = *cell_ptr;
        ids[cell.local_id] = cell.global_id;
        const auto& cell_neighbors = GetFaceNeighborInfo()[cell.local_id];
        for (std::size_t f = 0; f < cell.faces.size(); ++f)
        {
          const auto& neighbor = cell_neighbors[f];
          if (not neighbor.has_neighbor or neighbor.neighbor_local)
            continue;
          const BoundaryEdge edge{
            cell.local_id, neighbor.neighbor_partition_id, cell.faces[f].neighbor_id};
          if (cell_face_orientations_[cell.local_id][f] == FaceOrientation::INCOMING)
            incoming.push_back(edge);
          else if (cell_face_orientations_[cell.local_id][f] == FaceOrientation::OUTGOING)
            outgoing.push_back(edge);
        }
      }
    },
    "CBC");
  return CheckGlobalCellGraph(ids, successor_offsets, successors, incoming, outgoing, &components);
}

void
CBC_SPDS::CheckOrderingAgreement(std::span<const std::uint64_t> descriptor)
{
  const auto n = descriptor.size(), max = std::numeric_limits<std::size_t>::max();
  const std::array<std::size_t, 2> local{n, max - n};
  std::array<std::size_t, 2> bounds{};
  mpi_comm.all_reduce(
    local.data(), static_cast<int>(local.size()), bounds.data(), mpi::op::max<std::size_t>());
  if (bounds[0] != max - bounds[1])
    throw std::logic_error(
      "CBC groupset or sweep ordering counts or settings differ across MPI ranks.");
  // Compare the descriptors directly so hash collisions cannot hide configuration differences.
  std::vector<std::uint64_t> reference;
  detail::RunSweepSetupCollectively([&] { reference.assign(descriptor.begin(), descriptor.end()); },
                                    "CBC");
  std::size_t offset = 0;
  while (offset < n)
  {
    const auto count = static_cast<int>(
      std::min(n - offset, static_cast<std::size_t>(std::numeric_limits<int>::max())));
    mpi_comm.broadcast(reference.data() + offset, count, 0);
    offset += static_cast<std::size_t>(count);
  }
  int differs = not std::equal(descriptor.begin(), descriptor.end(), reference.begin());
  int any_differs = 0;
  mpi_comm.all_reduce(differs, any_differs, mpi::op::max<int>());
  if (any_differs)
    throw std::logic_error("CBC groupset or sweep ordering settings differ across MPI ranks.");
}

namespace
{
using Node = std::pair<int, std::uint64_t>;
using Words = std::vector<std::uint64_t>;
using LocationMessageMap = std::map<int, std::vector<std::uint64_t>>;

LocationMessageMap
Exchange(const LocationMessageMap& messages,
         const std::vector<int>& incoming,
         const std::vector<int>& outgoing,
         const mpi::Communicator& comm)
{
  constexpr mpi::Tag COUNTS{0};
  constexpr mpi::Tag PAYLOAD{1};
  std::vector<int> send_counts, receive_counts;
  std::vector<mpi::Request> requests;
  detail::RunSweepSetupCollectively(
    [&]
    {
      send_counts.resize(outgoing.size());
      receive_counts.resize(incoming.size());
      requests.reserve(incoming.size() + outgoing.size());
      for (std::size_t i = 0; i < outgoing.size(); ++i)
      {
        const auto it = messages.find(outgoing[i]);
        if (it == messages.end())
          continue;
        if (it->second.size() > static_cast<std::size_t>(std::numeric_limits<int>::max()))
          throw std::logic_error("The CBC boundary graph exceeds the MPI message count range.");
        send_counts[i] = static_cast<int>(it->second.size());
      }
    },
    "CBC",
    comm);
  detail::RunSweepCollectiveSequence(
    [&]
    {
      for (std::size_t i = 0; i < incoming.size(); ++i)
        requests.push_back(comm.irecv(incoming[i], COUNTS, &receive_counts[i], 1));
      for (std::size_t i = 0; i < outgoing.size(); ++i)
        requests.push_back(comm.isend(outgoing[i], COUNTS, &send_counts[i], 1));
      mpi::wait_all(requests);
    },
    "CBC no-lag graph count exchange",
    comm);
  requests.clear();
  LocationMessageMap result;
  detail::RunSweepSetupCollectively(
    [&]
    {
      for (std::size_t i = 0; i < incoming.size(); ++i)
      {
        if (receive_counts[i] < 0)
          throw std::logic_error("The CBC boundary graph has a negative receive count.");
        if (receive_counts[i] != 0)
          result[incoming[i]].resize(static_cast<std::size_t>(receive_counts[i]));
      }
    },
    "CBC",
    comm);
  detail::RunSweepCollectiveSequence(
    [&]
    {
      for (auto& [peer, values] : result)
        requests.push_back(
          comm.irecv(peer, PAYLOAD, values.data(), static_cast<int>(values.size())));
      for (std::size_t i = 0; i < outgoing.size(); ++i)
        if (send_counts[i] != 0)
          requests.push_back(
            comm.isend(outgoing[i], PAYLOAD, messages.at(outgoing[i]).data(), send_counts[i]));
      mpi::wait_all(requests);
    },
    "CBC no-lag graph payload exchange",
    comm);
  return result;
}
} // namespace

CBC_SPDS::RankGraph
CBC_SPDS::FilterRankGraph(const RankEdges& outgoing, const RankEdges& incoming, int num_ranks)
{
  if (outgoing != incoming)
    throw std::logic_error("The incoming and outgoing rank graph metadata for CBC disagree.");
  boost::adjacency_list<boost::vecS, boost::vecS, boost::directedS> graph(num_ranks);
  for (const auto& [from, to] : outgoing)
    boost::add_edge(from, to, graph);
  std::vector<int> component(num_ranks);
  boost::strong_components(graph, component.data());

  RankGraph result;
  result.neighbors.resize(num_ranks);
  for (const auto& [from, to] : outgoing)
  {
    const bool cyclic = component[from] == component[to];
    result.any_cycle |= cyclic;
    result.neighbors[from].emplace_back(to, cyclic);
    result.neighbors[to].emplace_back(from, cyclic);
  }
  for (auto& peers : result.neighbors)
  {
    std::ranges::sort(peers);
    peers.erase(std::unique(peers.begin(), peers.end()), peers.end());
  }
  return result;
}

CBC_SPDS::CyclicRankPeers
CBC_SPDS::GetCyclicRankPeers(const std::vector<int>& incoming_ranks,
                             const std::vector<int>& outgoing_ranks)
{
  const int rank = mpi_comm.rank(), size = mpi_comm.size();
  Words local;
  std::set<int> incoming, outgoing;
  CyclicRankPeers result;
  std::vector<int> local_neighbors, counts, offsets, reply;
  detail::RunSweepSetupCollectively(
    [&]
    {
      incoming.insert(incoming_ranks.begin(), incoming_ranks.end());
      outgoing.insert(outgoing_ranks.begin(), outgoing_ranks.end());
      for (const auto* peers : {&incoming, &outgoing})
        for (const int peer : *peers)
          if (peer < 0 or peer >= size or peer == rank)
            throw std::logic_error("CBC rank graph has an invalid endpoint.");
      local.push_back(outgoing.size());
      local.insert(local.end(), outgoing.begin(), outgoing.end());
      local.insert(local.end(), incoming.begin(), incoming.end());
      if (local.size() > static_cast<std::size_t>(std::numeric_limits<int>::max()))
        throw std::logic_error("CBC rank graph exceeds the MPI count limit.");
      std::ranges::set_union(incoming, outgoing, std::back_inserter(local_neighbors));
      reply.resize(local_neighbors.size() + 1);
      result.receive_peers.reserve(incoming.size());
      result.send_peers.reserve(outgoing.size());
      counts.resize(size);
      offsets.resize(size);
    },
    "CBC");

  const auto count = static_cast<int>(local.size());
  detail::RunSweepCollectiveSequence([&] { mpi_comm.gather(count, counts, 0); },
                                     "CBC no-lag rank graph count exchange");
  Words values;
  detail::RunSweepSetupCollectively(
    [&]
    {
      int total = 0;
      for (int p = 0; p < size; ++p)
      {
        if (counts[p] < 0 or counts[p] > std::numeric_limits<int>::max() - total)
          throw std::logic_error("CBC rank graph gather exceeds the MPI count limit.");
        offsets[p] = total;
        total += counts[p];
      }
      values.resize(total);
    },
    "CBC");
  detail::RunSweepCollectiveSequence([&] { mpi_comm.gather(local, values, counts, offsets, 0); },
                                     "CBC no-lag rank graph payload exchange");

  std::vector<std::vector<int>> replies;
  std::vector<mpi::Request> requests;
  detail::RunSweepSetupCollectively(
    [&]
    {
      if (rank != 0)
        return;
      RankEdges forward, backward;
      for (int p = 0; p < size; ++p)
      {
        const auto begin = static_cast<std::size_t>(offsets[p]);
        const auto n = static_cast<std::size_t>(counts[p]);
        if (n == 0 or values[begin] >= n)
          throw std::logic_error("The CBC rank graph neighbor record is incomplete.");
        const auto split = values[begin];
        for (std::size_t i = 1; i < n; ++i)
        {
          const auto peer = values[begin + i];
          if (std::cmp_greater_equal(peer, size) or std::cmp_equal(peer, p))
            throw std::logic_error("The CBC rank graph neighbor record has an invalid rank.");
          const bool inserted = i <= split ? forward.emplace(p, static_cast<int>(peer)).second
                                           : backward.emplace(static_cast<int>(peer), p).second;
          if (not inserted)
            throw std::logic_error("The CBC rank graph neighbor record has duplicate ranks.");
        }
      }
      const auto graph = FilterRankGraph(forward, backward, size);
      replies.resize(size);
      for (int p = 0; p < size; ++p)
      {
        const auto& peers = graph.neighbors[p];
        auto& words = replies[p];
        words.reserve(peers.size() + 1);
        words.push_back(graph.any_cycle);
        for (const auto& peer : peers)
          words.push_back(peer.second);
      }
      requests.reserve(size - 1);
    },
    "CBC");

  constexpr mpi::Tag reply_tag{3};
  detail::RunSweepCollectiveSequence(
    [&]
    {
      if (rank == 0)
      {
        for (int p = 1; p < size; ++p)
          requests.push_back(
            mpi_comm.isend(p, reply_tag, replies[p].data(), static_cast<int>(replies[p].size())));
        mpi::wait_all(requests);
        reply = std::move(replies[0]);
      }
      else
      {
        auto request = mpi_comm.irecv(0, reply_tag, reply.data(), static_cast<int>(reply.size()));
        mpi::wait(request);
      }
    },
    "CBC no-lag rank graph reply");
  auto kept = local_neighbors.begin();
  for (std::size_t i = 0; i < local_neighbors.size(); ++i)
    if (reply[i + 1] != 0)
    {
      const int peer = local_neighbors[i];
      *kept++ = peer;
      if (incoming.contains(peer))
        result.receive_peers.push_back(peer);
      if (outgoing.contains(peer))
        result.send_peers.push_back(peer);
    }
  local_neighbors.erase(kept, local_neighbors.end());
  result.any_cycle = reply.front() != 0;
  result.peers = std::move(local_neighbors);
  return result;
}

std::string
CBC_SPDS::CheckGlobalCellGraph(const std::vector<std::uint64_t>& global_ids,
                               std::span<const std::uint32_t> successor_offsets,
                               std::span<const std::uint32_t> successors,
                               const std::vector<BoundaryEdge>& incoming,
                               const std::vector<BoundaryEdge>& outgoing,
                               const CyclicRankPeers* rank_peers)
{
  const int rank = mpi_comm.rank(), size = mpi_comm.size();
  CyclicRankPeers computed;
  if (rank_peers == nullptr)
  {
    std::vector<int> incoming_ranks, outgoing_ranks;
    detail::RunSweepSetupCollectively(
      [&]
      {
        for (const auto& edge : incoming)
          incoming_ranks.push_back(edge.remote_rank);
        for (const auto& edge : outgoing)
          outgoing_ranks.push_back(edge.remote_rank);
      },
      "CBC");
    computed = GetCyclicRankPeers(incoming_ranks, outgoing_ranks);
    rank_peers = &computed;
  }
  // A nonlocal cell cycle maps to a closed walk in a nontrivial SCC of the rank graph.
  // The local graph is a DAG. If the rank graph is acyclic, the check succeeds immediately.
  if (not rank_peers->any_cycle)
    return {};
  const auto count = global_ids.size();
  boost::unordered_flat_map<std::uint64_t, std::uint32_t> local_by_id;
  // Local predecessors of each cell in CSR form, in increasing cell order.
  std::vector<std::uint32_t> parent_offsets, local_parents;
  const auto local_successors = [&](std::size_t c)
  {
    return successors.subspan(successor_offsets[c],
                              successor_offsets[c + 1] - successor_offsets[c]);
  };
  std::vector<std::set<Node>> remote_parents, remote_children;
  std::vector<std::size_t> degree;
  std::vector<unsigned char> removed;
  std::vector<std::uint32_t> ready;
  LocationMessageMap edges;
  detail::RunSweepSetupCollectively(
    [&]
    {
      if (successor_offsets.size() != count + 1 or successor_offsets.front() != 0 or
          successor_offsets.back() != successors.size() or
          not std::ranges::is_sorted(successor_offsets))
        throw std::logic_error("The CBC cell graph dimensions differ.");
      if (count != 0 and count - 1 > std::numeric_limits<std::uint32_t>::max())
        throw std::logic_error("The CBC local graph exceeds its cell-index range.");
      parent_offsets.assign(count + 1, 0);
      for (const auto next : successors)
      {
        if (next >= count)
          throw std::logic_error("The CBC local graph has an invalid successor.");
        ++parent_offsets[next + 1];
      }
      std::partial_sum(parent_offsets.begin(), parent_offsets.end(), parent_offsets.begin());
      local_parents.resize(successors.size());
      auto next_parent = parent_offsets;
      local_by_id.reserve(count);
      remote_parents.resize(count);
      remote_children.resize(count);
      degree.resize(count);
      removed.resize(count);
      ready.reserve(count);
      for (std::size_t c = 0; c < count; ++c)
      {
        if (not local_by_id.emplace(global_ids[c], static_cast<std::uint32_t>(c)).second)
          throw std::logic_error("The CBC local graph has duplicate global cell IDs.");
        for (const auto next : local_successors(c))
          local_parents[next_parent[next]++] = static_cast<std::uint32_t>(c);
      }
      const auto collect_remote = [&](const auto& faces, const auto& peers, auto& endpoints)
      {
        for (const auto& edge : faces)
        {
          if (edge.local_cell >= count or edge.remote_rank < 0 or edge.remote_rank >= size or
              edge.remote_rank == rank)
            throw std::logic_error("The CBC boundary graph has an invalid endpoint.");
          if (not std::ranges::binary_search(rank_peers->peers, edge.remote_rank))
            continue;
          if (not std::ranges::binary_search(peers, edge.remote_rank))
            throw std::logic_error("A CBC boundary edge has no matching rank edge.");
          endpoints[edge.local_cell].emplace(edge.remote_rank, edge.remote_cell);
        }
      };
      collect_remote(incoming, rank_peers->receive_peers, remote_parents);
      collect_remote(outgoing, rank_peers->send_peers, remote_children);
      for (std::size_t c = 0; c < count; ++c)
      {
        const std::size_t num_local_parents = parent_offsets[c + 1] - parent_offsets[c];
        if (remote_parents[c].size() > std::numeric_limits<std::size_t>::max() - num_local_parents)
          throw std::logic_error("The CBC cell dependency count exceeds its index range.");
        degree[c] = num_local_parents + remote_parents[c].size();
        if (degree[c] == 0)
          ready.push_back(static_cast<std::uint32_t>(c));
        for (const auto& [peer, target] : remote_children[c])
        {
          edges[peer].push_back(global_ids[c]);
          edges[peer].push_back(target);
        }
      }
    },
    "CBC");

  // Use a private MPI context for the count and payload tags in the no-lag check.
  mpi::Communicator comm;
  detail::RunSweepCollectiveSequence([&] { comm = mpi_comm.duplicate(); },
                                     "CBC no-lag graph setup");
  const auto CheckBoundaryGraph = [&]() -> std::string
  {
    const auto exchange = [&](const LocationMessageMap& messages)
    { return Exchange(messages, rank_peers->receive_peers, rank_peers->send_peers, comm); };
    // Check that the incoming edges match the reverse of the outgoing edges.
    // The graph has at most one dependency per pair of cells.
    {
      const auto received = exchange(edges);
      detail::RunSweepSetupCollectively(
        [&]
        {
          std::vector<std::set<Node>> observed(count);
          for (const auto& [peer, values] : received)
          {
            if (values.size() % 2 != 0)
              throw std::logic_error("The CBC boundary graph has a truncated edge record.");
            for (std::size_t i = 0; i < values.size(); i += 2)
            {
              const auto target = local_by_id.find(values[i + 1]);
              if (target == local_by_id.end() or
                  not observed[target->second].emplace(peer, values[i]).second)
                throw std::logic_error(
                  "The CBC boundary graph has an invalid or duplicate destination.");
            }
          }
          if (observed != remote_parents)
            throw std::logic_error(
              "The incoming and outgoing boundary cell metadata for CBC disagree.");
        },
        "CBC",
        comm);
    }
    edges.clear();

    // Process the full local ready queue before each exchange of remote edge releases.
    const auto release = [&](std::uint32_t cell)
    {
      if (degree[cell] == 0)
        throw std::logic_error("CBC released a cell dependency twice.");
      if (--degree[cell] == 0)
        ready.push_back(cell);
    };
    LocationMessageMap received;
    for (;;)
    {
      LocationMessageMap releases;
      detail::RunSweepSetupCollectively(
        [&]
        {
          for (const auto& [peer, values] : received)
          {
            if (values.size() % 2 != 0)
              throw std::logic_error("The CBC boundary graph has a truncated release record.");
            for (std::size_t i = 0; i < values.size(); i += 2)
            {
              const auto target = local_by_id.find(values[i + 1]);
              if (target == local_by_id.end() or
                  remote_parents[target->second].erase({peer, values[i]}) != 1)
                throw std::logic_error("The CBC boundary graph release has no matching edge.");
              release(target->second);
            }
          }
          while (not ready.empty())
          {
            const auto c = ready.back();
            ready.pop_back();
            if (removed[c])
              throw std::logic_error("CBC released a cell twice.");
            removed[c] = 1;
            for (const auto next : local_successors(c))
              release(next);
            for (const auto& [peer, target] : remote_children[c])
            {
              releases[peer].push_back(global_ids[c]);
              releases[peer].push_back(target);
            }
          }
        },
        "CBC",
        comm);
      int progress = not releases.empty();
      comm.all_reduce(progress, mpi::op::max<int>());
      if (progress == 0)
        break;
      received = exchange(releases);
    }
    int candidate = size, owner = size;
    for (std::size_t c = 0; c < count; ++c)
      if (not removed[c])
      {
        candidate = rank;
        break;
      }
    comm.all_reduce(candidate, owner, mpi::op::min<int>());
    if (owner == size)
      return {};

    // Each residual cell has a residual predecessor. Follow local predecessors until a nonlocal
    // edge because the local graph is a DAG. Contract these paths only for the cycle witness.
    // Floyd's deterministic walk finds a cell cycle with O(1) replicated witness storage.
    // The seed is the smallest global ID of a residual cell on the owner.
    std::uint64_t seed = std::numeric_limits<std::uint64_t>::max();
    if (rank == owner)
      for (std::size_t c = 0; c < count; ++c)
        if (not removed[c])
          seed = std::min(seed, global_ids[c]);
    comm.broadcast(seed, owner);
    const auto Previous = [&](Node node)
    {
      std::uint64_t parent_id = 0;
      int parent_rank = 0;
      detail::RunSweepSetupCollectively(
        [&]
        {
          if (rank != node.first)
            return;
          auto c = local_by_id.at(node.second);
          std::size_t steps = 0;
          while (remote_parents[c].empty())
          {
            auto parent = count;
            for (auto i = parent_offsets[c]; i < parent_offsets[c + 1]; ++i)
              if (const auto p = local_parents[i];
                  not removed[p] and (parent == count or global_ids[p] < global_ids[parent]))
                parent = p;
            if (parent == count or ++steps > count)
              throw std::logic_error("The CBC cycle witness has no acyclic local predecessor.");
            c = static_cast<std::uint32_t>(parent);
          }
          parent_rank = remote_parents[c].begin()->first;
          parent_id = remote_parents[c].begin()->second;
        },
        "CBC",
        comm);
      comm.broadcast(parent_rank, node.first);
      comm.broadcast(parent_id, node.first);
      return Node{parent_rank, parent_id};
    };
    Node slow{owner, seed}, fast = slow;
    for (;;)
    {
      slow = Previous(slow);
      fast = Previous(Previous(fast));
      if (slow == fast)
        break;
    }
    const auto parent = Previous(slow);
    std::string witness;
    detail::RunSweepSetupCollectively(
      [&]
      {
        witness = "global cell dependency cycle (contracted local-DAG paths): rank " +
                  std::to_string(slow.first) + " cell " + std::to_string(slow.second) +
                  " <- rank " + std::to_string(parent.first) + " cell " +
                  std::to_string(parent.second) + ". Both endpoints lie on the cycle";
      },
      "CBC",
      comm);
    return witness;
  };
  try
  {
    auto witness = CheckBoundaryGraph();
    detail::RunSweepCollectiveSequence([&] { comm.free(); },
                                       "CBC no-lag graph communicator release");
    return witness;
  }
  catch (const detail::SweepSetupError&)
  {
    detail::RunSweepCollectiveSequence([&] { comm.free(); },
                                       "CBC no-lag graph communicator release");
    throw;
  }
  catch (...)
  {
    detail::RunSweepCollectiveSequence([] { throw; }, "CBC no-lag graph setup", comm);
    std::terminate();
  }
}
} // namespace opensn
