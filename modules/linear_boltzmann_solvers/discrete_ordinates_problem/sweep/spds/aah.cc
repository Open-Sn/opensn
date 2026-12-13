// SPDX-FileCopyrightText: 2024 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep/spds/aah.h"
#include "framework/mesh/mesh/mesh.h"
#include "framework/logging/log.h"
#include "framework/utils/timer.h"
#include "framework/runtime.h"
#include "framework/utils/error.h"
#include <boost/graph/topological_sort.hpp>
#include <algorithm>
#include <map>

namespace opensn
{

namespace
{

// Compute vertex levels from a forward topological ordering.
template <typename VertexRange>
std::pair<std::vector<int>, int>
LevelizeTopologicalOrder(const Graph& graph,
                         const VertexRange& topological_order,
                         size_t num_vertices)
{
  int max_level = 0;
  std::vector<int> levels(num_vertices, 0);
  for (const auto v : topological_order)
  {
    for (auto [edge, edge_end] = boost::in_edges(v, graph); edge != edge_end; ++edge)
      levels[v] = std::max(levels[v], levels[boost::source(*edge, graph)] + 1);
    max_level = std::max(max_level, levels[v]);
  }
  return {std::move(levels), max_level};
}

// Compute the number of vertices on the longest path from each vertex to a sink.
template <typename VertexRange>
std::vector<int>
ComputeDownstreamDepths(const Graph& graph,
                        const VertexRange& topological_order,
                        size_t num_vertices)
{
  std::vector<int> depths(num_vertices, 1);
  for (auto vertex = topological_order.rbegin(); vertex != topological_order.rend(); ++vertex)
    for (auto [edge, edge_end] = boost::out_edges(*vertex, graph); edge != edge_end; ++edge)
    {
      const auto successor = boost::target(*edge, graph);
      depths[*vertex] = std::max(depths[*vertex], depths[successor] + 1);
    }
  return depths;
}

} // namespace

AAH_SPDS::AAH_SPDS(int id,
                   const Vector3& omega,
                   const std::shared_ptr<Mesh> grid,
                   const SPDSFaceNeighborInfoVec& face_neighbor_info,
                   bool allow_cycles,
                   bool use_gpus)
  : SPDS(omega, grid), id_(id), allow_cycles_(allow_cycles)
{

  // Populate cell relationships
  size_t num_loc_cells = grid->GetLocalCellCount();
  std::vector<std::vector<std::pair<std::uint32_t, double>>> cell_successors(num_loc_cells);
  std::vector<int> location_successors;
  std::vector<int> location_dependencies;

  PopulateCellRelationships(
    omega, face_neighbor_info, location_dependencies, location_successors, cell_successors);

  location_successors_ = std::move(location_successors);
  location_dependencies_ = std::move(location_dependencies);

  // Create local cell graph
  Graph local_cell_graph(num_loc_cells);

  for (size_t c = 0; c < num_loc_cells; ++c) // NOLINT
    for (const auto& successor : cell_successors[c])
      boost::add_edge(c, successor.first, successor.second, local_cell_graph);

  // Remove cycles
  if (allow_cycles) // NOLINT
  {
    auto edges_to_remove = RemoveCyclicDependencies(local_cell_graph);
    for (auto& edge_to_remove : edges_to_remove)
      local_sweep_fas_.emplace_back(edge_to_remove.first, edge_to_remove.second);
  }

  // Generate topological ordering
  spls_.clear();
  try
  {
    boost::topological_sort(local_cell_graph, std::back_inserter(spls_)); // NOLINT
  }
  catch (const boost::not_a_dag&)
  {
    OpenSnLogicalError("AAH SPDS: The local cell graph has cyclic dependencies. Cycles must be "
                       "allowed by the calling application.");
  }
  std::reverse(spls_.begin(), spls_.end());
  OpenSnLogicalErrorIf(spls_.empty(),
                       "AAH SPDS: Cannot build a sweep ordering without local cells.");

  // Generate levelized spls
  const auto [levels, max_level] =
    LevelizeTopologicalOrder(local_cell_graph, spls_, num_vertices(local_cell_graph));
  levelized_spls_.resize(max_level + 1);
  for (auto v = 0; v < num_vertices(local_cell_graph); ++v)
    levelized_spls_[levels[v]].push_back(v);

  // Regenerate spls to match levelized spls
  spls_.clear();
  for (auto& level : levelized_spls_)
    for (auto& cell : level)
      spls_.push_back(cell);

  // Copy levelized spls data to GPU
  if (use_gpus)
    CopySPLSDataOnDevice();
}

AAH_SPDS::GlobalSweepMetadata
AAH_SPDS::BuildGlobalSweepMetadata()
{
  OpenSnInternalErrorIf(global_sweep_metadata_built_,
                        "AAH SPDS: The global sweep metadata has already been built.");
  OpenSnInternalErrorIf(not global_edges_initialized_,
                        "AAH SPDS: The global sweep edges are not initialized.");

  const int comm_size = opensn::mpi_comm.size();
  Graph global_tdg(comm_size);
  for (const auto& edge : global_edges_)
  {
    const auto dep = edge.dependency;
    const auto loc = edge.location;
    OpenSnInternalErrorIf(dep < 0 or dep >= comm_size or loc < 0 or loc >= comm_size,
                          "AAH SPDS: The global sweep graph has an edge from rank " +
                            std::to_string(dep) + " to rank " + std::to_string(loc) + " with " +
                            std::to_string(comm_size) + " ranks.");
    boost::add_edge(dep, loc, edge.weight, global_tdg);
  }
  std::vector<GlobalSweepEdge>().swap(global_edges_);

  std::vector<std::pair<Vertex, Vertex>> edges_to_remove;
  if (allow_cycles_)
    edges_to_remove = RemoveCyclicDependencies(global_tdg);

  std::vector<int> global_linear_sweep_order;
  try
  {
    boost::topological_sort(global_tdg, std::back_inserter(global_linear_sweep_order)); // NOLINT
  }
  catch (const boost::not_a_dag&)
  {
    OpenSnLogicalError("AAH_SPDS: Cyclic dependencies found in the global sweep graph.\n"
                       "Cycles need to be allowed by the calling application.");
  }
  std::reverse(global_linear_sweep_order.begin(), global_linear_sweep_order.end());

  GlobalSweepMetadata metadata;
  metadata.location_depths =
    ComputeDownstreamDepths(global_tdg, global_linear_sweep_order, static_cast<size_t>(comm_size));
  metadata.delayed_dependencies.resize(comm_size);
  metadata.delayed_successors.resize(comm_size);
  for (const auto& [dep_vertex, loc_vertex] : edges_to_remove)
  {
    OpenSnInternalErrorIf(std::cmp_greater_equal(dep_vertex, comm_size) or
                            std::cmp_greater_equal(loc_vertex, comm_size),
                          "AAH SPDS: The global sweep graph has a feedback edge from rank " +
                            std::to_string(dep_vertex) + " to rank " + std::to_string(loc_vertex) +
                            " with " + std::to_string(comm_size) + " ranks.");
    const auto dep = static_cast<int>(dep_vertex);
    const auto loc = static_cast<int>(loc_vertex);
    metadata.delayed_dependencies[loc].push_back(dep);
    metadata.delayed_successors[dep].push_back(loc);
  }

  global_sweep_metadata_built_ = true;
  return metadata;
}

void
AAH_SPDS::SetGlobalSweepMetadata(int location_depth,
                                 std::vector<int> delayed_dependencies,
                                 std::vector<int> delayed_successors)
{
  OpenSnInternalErrorIf(global_sweep_metadata_set_,
                        "AAH SPDS: The global sweep metadata has already been set.");
  OpenSnInternalErrorIf(location_depth < 1,
                        "AAH SPDS: The location depth (" + std::to_string(location_depth) +
                          ") must be at least 1.");

  for (const int dep : delayed_dependencies)
  {
    const auto it = std::find(location_dependencies_.begin(), location_dependencies_.end(), dep);
    OpenSnInternalErrorIf(it == location_dependencies_.end(),
                          "AAH SPDS: The feedback edge from rank " + std::to_string(dep) +
                            " is not a dependency of this rank.");
    location_dependencies_.erase(it);
  }
  for (const int successor : delayed_successors)
    OpenSnInternalErrorIf(std::find(location_successors_.begin(),
                                    location_successors_.end(),
                                    successor) == location_successors_.end(),
                          "AAH SPDS: The feedback edge to rank " + std::to_string(successor) +
                            " is not a successor of this rank.");

  location_depth_ = location_depth;
  delayed_location_dependencies_ = std::move(delayed_dependencies);
  delayed_location_successors_ = std::move(delayed_successors);
  global_sweep_metadata_set_ = true;
}

std::vector<std::pair<int, double>>
AAH_SPDS::ComputeLocalLocationEdgeWeights() const
{
  std::map<int, double> row;
  constexpr double tolerance = FACE_ORIENTATION_TOLERANCE;

  for (const auto& cell : grid_->GetLocalCells())
  {
    const auto& face_orientations = cell_face_orientations_[cell->local_id];
    std::size_t f = 0;
    for (const auto& face : cell->faces)
    {
      if (face.has_neighbor and not face.IsNeighborLocal(grid_.get()) and
          face_orientations[f] == FaceOrientation::OUTGOING)
      {
        const double mu = omega_.Dot(face.normal);
        if (mu > tolerance)
        {
          const auto& adj_cell = grid_->GetGlobalCell(face.neighbor_id);
          row[adj_cell.partition_id] += mu * mu * face.area;
        }
      }
      ++f;
    }
  }

  return {row.begin(), row.end()};
}

#ifndef __OPENSN_WITH_GPU__
void
AAH_SPDS::CopySPLSDataOnDevice()
{
}

void
AAH_SPDS::FreeDeviceData()
{
}
#endif

AAH_SPDS::~AAH_SPDS()
{
  FreeDeviceData();
}

} // namespace opensn
