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
#include <boost/container_hash/hash.hpp>
#include <boost/graph/graph_concepts.hpp>
#include <boost/graph/graph_traits.hpp>
#include <boost/graph/topological_sort.hpp>
#include <boost/iterator/counting_iterator.hpp>
#include <boost/property_map/property_map.hpp>
#include <algorithm>
#include <cassert>
#include <cmath>
#include <cstdint>
#include <iterator>
#include <limits>
#include <ranges>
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
    throw std::length_error("CBC host task count exceeds its 32-bit storage range.");
  return count + static_cast<std::uint32_t>(increment);
}

std::uint64_t
PackDirectedEdge(const std::uint32_t upstream_id, const std::uint32_t downstream_id) noexcept
{
  return (static_cast<std::uint64_t>(upstream_id) << 32) |
         static_cast<std::uint64_t>(downstream_id);
}

// Successor order determines the DFS traversal and hence the topological order.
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

template <typename CellGraph, typename IndexMap>
void
AppendReverseTopologicalOrder(const CellGraph& graph,
                              IndexMap index,
                              std::size_t num_cells,
                              std::vector<std::uint32_t>& order)
{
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

  {
    std::vector<std::vector<std::pair<std::uint32_t, double>>> cell_successors;
    if (not allow_cycles or task_storage_ == TaskStorage::DEVICE_TASKS)
      cell_successors.resize(num_loc_cells);
    std::vector<int> location_successors;
    std::vector<int> location_dependencies;

    PopulateCellRelationships(
      omega, neighbors, location_dependencies, location_successors, cell_successors);

    location_successors_ = std::move(location_successors);
    location_dependencies_ = std::move(location_dependencies);

    Graph local_cell_graph;
    bool sort_successor_lists = not allow_cycles;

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
      throw std::logic_error("CBC_SPDS: Cyclic dependencies found in the local cell graph.\n"
                             "Set allow_cycles=True to break cycles in host CBC. GPU CBC cannot "
                             "break cycles.");
    }
    std::reverse(spls_.begin(), spls_.end());
  }

  // Cycle cuts change task dependencies but leave face orientations intact.
  const auto faces = cell_face_orientations_.GetAll();
  const auto reversed = faces | std::views::transform(ReverseFace);
  orientation_hash_ = boost::hash_range(faces.begin(), faces.end());
  reverse_orientation_hash_ = boost::hash_range(reversed.begin(), reversed.end());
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
        ++dependencies;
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
    throw std::logic_error(
      "Build the CBC sweep ordering with DEVICE_TASKS before calling GetTaskList.");
  return task_list_;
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
    host_task_graph_ = MakeHostTaskGraphFromTasks(task_list_);
  return host_task_graph_;
}

const CBC_SPDS::HostTaskGraph&
CBC_SPDS::GetHostTaskGraph() const
{
  if (host_task_graph_.successor_offsets.empty())
    throw std::logic_error("Build the CBC host task graph before calling GetHostTaskGraph.");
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

} // namespace opensn
