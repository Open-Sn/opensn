// SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep/fluds/cbc_slot_planner.h"
#include <boost/concept/assert.hpp>
#include <boost/graph/boykov_kolmogorov_max_flow.hpp>
#include <boost/graph/graph_concepts.hpp>
#include <boost/graph/graph_traits.hpp>
#include <boost/iterator/counting_iterator.hpp>
#include <boost/property_map/property_map.hpp>
#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <span>
#include <numeric>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace opensn::detail
{
namespace
{

constexpr std::uint32_t INVALID_INDEX = std::numeric_limits<std::uint32_t>::max();

void
ValidateSuccessorOffsets(const std::vector<std::uint32_t>& offsets, std::size_t num_successors)
{
  if (offsets.empty())
  {
    if (num_successors != 0)
      throw std::invalid_argument("CBC slot planner requires offsets for nonempty successors.");
    return;
  }
  if (offsets.front() != 0 or offsets.back() != num_successors or
      not std::is_sorted(offsets.begin(), offsets.end()))
    throw std::invalid_argument(
      "CBC slot planner requires nondecreasing offsets from zero to the successor count.");
}

struct FlowArc
{
  std::uint32_t to = 0;
  std::uint32_t reverse = 0;
  // Residual capacity during the solve. Flow on a forward arc during the decomposition.
  std::uint32_t residual = 0;
};
static_assert(sizeof(FlowArc) == 3 * sizeof(std::uint32_t));

// Boost.Graph view of borrowed CSR offsets and residual arcs.
struct TaskNetwork
{
  using vertex_descriptor = std::uint32_t;
  using edge_descriptor = std::uint32_t;
  using directed_category = boost::directed_tag;
  using edge_parallel_category = boost::allow_parallel_edge_tag;
  struct Traversal : boost::incidence_graph_tag,
                     boost::vertex_list_graph_tag,
                     boost::edge_list_graph_tag
  {
  };
  using traversal_category = Traversal;
  using out_edge_iterator = boost::counting_iterator<std::uint32_t>;
  using vertex_iterator = boost::counting_iterator<std::uint32_t>;
  using edge_iterator = boost::counting_iterator<std::uint32_t>;
  using degree_size_type = std::size_t;
  using vertices_size_type = std::size_t;
  using edges_size_type = std::size_t;
  static vertex_descriptor null_vertex() { return INVALID_INDEX; }

  const std::uint32_t* offsets; // num_nodes + 1 entries
  FlowArc* arcs;                // offsets[num_nodes] entries
  std::uint32_t num_nodes;
};

using Edge = TaskNetwork::edge_descriptor;
using OutEdgeIterator = boost::graph_traits<TaskNetwork>::out_edge_iterator;
using VertexIterator = boost::graph_traits<TaskNetwork>::vertex_iterator;
using EdgeIterator = boost::graph_traits<TaskNetwork>::edge_iterator;

// IncidenceGraph, VertexListGraph and EdgeListGraph (found by argument-dependent lookup).
std::pair<OutEdgeIterator, OutEdgeIterator>
out_edges(std::uint32_t u, const TaskNetwork& g)
{
  return {OutEdgeIterator(g.offsets[u]), OutEdgeIterator(g.offsets[u + 1])};
}
std::size_t
out_degree(std::uint32_t u, const TaskNetwork& g)
{
  return g.offsets[u + 1] - g.offsets[u];
}
std::uint32_t
target(Edge e, const TaskNetwork& g)
{
  return g.arcs[e].to;
}
std::uint32_t
source(Edge e, const TaskNetwork& g)
{
  return g.arcs[g.arcs[e].reverse].to;
}
std::pair<VertexIterator, VertexIterator>
vertices(const TaskNetwork& g)
{
  return {VertexIterator(0), VertexIterator(g.num_nodes)};
}
std::size_t
num_vertices(const TaskNetwork& g)
{
  return g.num_nodes;
}
std::pair<EdgeIterator, EdgeIterator>
edges(const TaskNetwork& g)
{
  return {EdgeIterator(0), EdgeIterator(g.offsets[g.num_nodes])};
}
std::size_t
num_edges(const TaskNetwork& g)
{
  return g.offsets[g.num_nodes];
}

// Each task can pass the slot of a face that it reads to a face that it writes. The planner
// links min(reads, writes) faces in each task before the solve. The source and sink arcs carry
// the remaining reads and writes. Some maximum flow contains these in-place links. Let one path
// take a face that task t reads to a later task. Let another path take a face from an earlier
// task to a face that t writes. Then the two paths can exchange their ends at t.
// This view computes capacities from the inputs only.
struct CapacityMap
{
  using key_type = Edge;
  using value_type = std::uint32_t;
  using reference = value_type;
  using category = boost::readable_property_map_tag;
  const FlowArc* arcs;
  const std::uint32_t* producer_offsets;
  const std::uint32_t* incoming;
  std::uint32_t source;
  std::uint32_t sink;
  std::uint32_t num_faces;

  std::uint32_t Produced(std::uint32_t task) const
  {
    return producer_offsets[task + 1] - producer_offsets[task];
  }
  std::uint32_t InPlace(std::uint32_t task) const
  {
    return std::min(incoming[task], Produced(task));
  }
  std::uint32_t Supply(std::uint32_t task) const { return incoming[task] - InPlace(task); }
  std::uint32_t Demand(std::uint32_t task) const { return Produced(task) - InPlace(task); }

  value_type operator[](Edge e) const
  {
    const auto from = arcs[arcs[e].reverse].to;
    const auto to = arcs[e].to;
    if (from == source)
      return Supply(to);
    if (to == sink)
      return Demand(from);
    return from < to and to < source ? num_faces : 0;
  }
};
CapacityMap::reference
get(const CapacityMap& m, Edge e)
{
  return m[e];
}

struct ResidualCapacityMap
{
  using key_type = Edge;
  using value_type = std::uint32_t;
  using reference = std::uint32_t&;
  using category = boost::lvalue_property_map_tag;
  FlowArc* arcs;
  reference operator[](Edge e) const { return arcs[e].residual; }
};
ResidualCapacityMap::reference
get(const ResidualCapacityMap& m, Edge e)
{
  return m[e];
}
void
put(const ResidualCapacityMap& m, Edge e, std::uint32_t value)
{
  m[e] = value;
}

struct ReverseEdgeMap
{
  using key_type = Edge;
  using value_type = Edge;
  using reference = const Edge&;
  using category = boost::lvalue_property_map_tag;
  const FlowArc* arcs;
  reference operator[](Edge e) const { return arcs[e].reverse; }
};
ReverseEdgeMap::reference
get(const ReverseEdgeMap& m, Edge e)
{
  return m[e];
}

using VertexIndexMap = boost::typed_identity_property_map<std::uint32_t>;

BOOST_CONCEPT_ASSERT((boost::IncidenceGraphConcept<TaskNetwork>));
BOOST_CONCEPT_ASSERT((boost::VertexListGraphConcept<TaskNetwork>));
BOOST_CONCEPT_ASSERT((boost::EdgeListGraphConcept<TaskNetwork>));
BOOST_CONCEPT_ASSERT((boost::ReadablePropertyMapConcept<CapacityMap, Edge>));
BOOST_CONCEPT_ASSERT((boost::Mutable_LvaluePropertyMapConcept<ResidualCapacityMap, Edge>));
BOOST_CONCEPT_ASSERT((boost::LvaluePropertyMapConcept<ReverseEdgeMap, Edge>));
BOOST_CONCEPT_ASSERT((boost::ReadablePropertyMapConcept<VertexIndexMap, std::uint32_t>));

void
CheckFaceCount(std::size_t num_faces)
{
  if (num_faces > INVALID_INDEX)
    throw std::length_error("CBC face IDs exceed their 32-bit range.");
}

struct SlotPlannerWorkspace
{
  std::vector<std::uint32_t> offsets;
  std::vector<FlowArc> arcs;
  // Next edge indices for network assembly and flow decomposition. Predecessor edges during the
  // solve.
  std::vector<std::uint32_t> next_edge_indices;
  // During assembly, the workspace holds incoming face counts, distinct-successor CSR, and upwind
  // task indices. During the solve, marks maps downwind tasks to source arcs and unique_offsets
  // holds search-tree distances. During extraction, unique_offsets holds the in-place links that
  // remain, incoming holds the next upwind face indices and unique_ranks holds downwind cell IDs.
  // This preserves inputs that may share storage with the output.
  std::vector<std::uint32_t> incoming, unique_offsets, unique_ranks, marks;
  // Search-tree colors during the solve.
  std::vector<boost::default_color_type> colors;
};

class LocalFaceSlotPlanner
{
public:
  LocalFaceSlotPlanner(const std::vector<std::uint32_t>& successor_rank_offsets,
                       const std::vector<std::uint32_t>& successor_ranks,
                       SlotPlannerWorkspace& workspace)
    : successor_rank_offsets_(successor_rank_offsets),
      successor_ranks_(successor_ranks),
      workspace_(workspace),
      num_tasks_(static_cast<std::uint32_t>(successor_rank_offsets.size() - 1)),
      num_faces_(static_cast<std::uint32_t>(successor_ranks.size())),
      source_(num_tasks_),
      sink_(source_ + 1),
      num_nodes_(static_cast<std::size_t>(source_) + 2)
  {
    BuildNetwork();
  }

  // Extraction consumes the flow. Solve only once per network.
  // R. P. Dilworth, "A decomposition theorem for partially ordered sets", Ann. Math., 1950.
  // D. R. Fulkerson, "Note on Dilworth's decomposition theorem for partially ordered sets",
  // Proc. Amer. Math. Soc., 1956.
  // Y. Boykov and V. Kolmogorov, "An experimental comparison of min-cut/max-flow algorithms for
  // energy minimization in vision", IEEE Trans. Pattern Anal. Mach. Intell., 2004.
  std::size_t Solve(std::vector<std::uint32_t>& face_slot_ids)
  {
    const auto capacity = Capacity();
    std::size_t matching_size = 0;
    for (std::uint32_t task = 0; task < num_tasks_; ++task)
      matching_size += capacity.InPlace(task);

    {
      workspace_.next_edge_indices.assign(num_nodes_, 0);
      workspace_.unique_offsets.assign(num_nodes_, 0);
      workspace_.colors.assign(num_nodes_, boost::default_color_type{});
      TaskNetwork network{
        workspace_.offsets.data(), workspace_.arcs.data(), static_cast<std::uint32_t>(num_nodes_)};
      matching_size +=
        boost::boykov_kolmogorov_max_flow(network,
                                          capacity,
                                          ResidualCapacityMap{workspace_.arcs.data()},
                                          ReverseEdgeMap{workspace_.arcs.data()},
                                          workspace_.next_edge_indices.data(),
                                          workspace_.colors.data(),
                                          workspace_.unique_offsets.data(),
                                          VertexIndexMap{},
                                          source_,
                                          sink_);
    }
    ExtractChains(capacity, face_slot_ids);
    return ExtractSlotAssignment(matching_size, face_slot_ids);
  }

private:
  CapacityMap Capacity() const
  {
    return {workspace_.arcs.data(),
            successor_rank_offsets_.data(),
            workspace_.incoming.data(),
            source_,
            sink_,
            num_faces_};
  }

  void AddEdge(const std::uint32_t from, const std::uint32_t to, const std::uint32_t capacity)
  {
    const auto forward = workspace_.next_edge_indices[from]++;
    const auto reverse = workspace_.next_edge_indices[to]++;
    workspace_.arcs[forward] = {to, reverse, capacity};
    workspace_.arcs[reverse] = {from, forward, 0};
  }

  // One vertex per task. Each distinct dependency links the upwind task to the downwind task
  // with capacity F, the number of faces. Each unit of flow links two faces: a face that the
  // first task reads and a face that the last task writes. Source arcs carry the remaining
  // downwind face counts and sink arcs carry the remaining upwind face counts. Subtract the
  // in-place links and the flow from F to get the chain count.
  void BuildNetwork()
  {
    auto& workspace = workspace_;
    workspace.incoming.assign(num_tasks_, 0);
    workspace.marks.assign(num_tasks_, INVALID_INDEX);
    workspace.unique_offsets.assign(num_tasks_ + 1, 0);
    workspace.unique_ranks.clear();
    for (std::uint32_t task = 0; task < num_tasks_; ++task)
    {
      for (auto face = successor_rank_offsets_[task]; face < successor_rank_offsets_[task + 1];
           ++face)
      {
        const auto consumer = successor_ranks_[face];
        if (consumer <= task or consumer >= num_tasks_)
          throw std::logic_error("CBC local-face slot planner: task " + std::to_string(task) +
                                 " has non-topological successor " + std::to_string(consumer));
        ++workspace.incoming[consumer];
        if (workspace.marks[consumer] != task)
        {
          workspace.marks[consumer] = task;
          workspace.unique_ranks.push_back(consumer);
        }
      }
      workspace.unique_offsets[task + 1] =
        static_cast<std::uint32_t>(workspace.unique_ranks.size());
    }
    const auto capacity = Capacity();
    workspace.offsets.assign(num_nodes_ + 1, 0);
    std::uint64_t num_arc_pairs = 0;
    auto Count = [&](auto from, auto to)
    {
      ++workspace.offsets[from + 1];
      ++workspace.offsets[to + 1];
      ++num_arc_pairs;
    };
    for (std::uint32_t task = 0; task < num_tasks_; ++task)
    {
      if (capacity.Supply(task))
        Count(source_, task);
      if (capacity.Demand(task))
        Count(task, sink_);
      for (auto edge = workspace.unique_offsets[task]; edge < workspace.unique_offsets[task + 1];
           ++edge)
        Count(task, workspace.unique_ranks[edge]);
    }
    CheckCBCFlowNetworkSize(num_nodes_, num_arc_pairs);
    std::partial_sum(workspace.offsets.begin(), workspace.offsets.end(), workspace.offsets.begin());
    workspace.arcs.resize(workspace.offsets.back());
    workspace.next_edge_indices.assign(workspace.offsets.begin(), workspace.offsets.end() - 1);
    workspace.marks.assign(num_tasks_, INVALID_INDEX);
    for (std::uint32_t task = 0; task < num_tasks_; ++task)
      if (const auto supply = capacity.Supply(task))
      {
        workspace.marks[task] = workspace.next_edge_indices[source_];
        AddEdge(source_, task, supply);
      }
    for (std::uint32_t task = 0; task < num_tasks_; ++task)
      if (const auto demand = capacity.Demand(task))
        AddEdge(task, sink_, demand);
    for (std::uint32_t task = 0; task < num_tasks_; ++task)
      for (auto edge = workspace.unique_offsets[task]; edge < workspace.unique_offsets[task + 1];
           ++edge)
        AddEdge(task, workspace.unique_ranks[edge], num_faces_);
    // Each vertex must fill the arc range that the count gave it.
    for (std::size_t node = 0; node < num_nodes_; ++node)
      if (workspace.next_edge_indices[node] != workspace.offsets[node + 1])
        throw std::logic_error("The CBC local-face slot planner built an incomplete flow network.");
  }

  // Split the flow into paths along forward arcs. Flow conservation and task order guarantee that
  // each path reaches the sink. Skip exhausted arcs on all later paths.
  void ExtractChains(const CapacityMap& capacity, std::vector<std::uint32_t>& previous_face)
  {
    // Boost defines the flow on an arc as its capacity minus its residual capacity. Reverse arcs
    // have zero capacity. Store the flows and the in-place links while the inputs are intact.
    auto& arcs = workspace_.arcs;
    for (std::uint32_t arc = 0; arc < arcs.size(); ++arc)
    {
      const auto arc_capacity = capacity[arc];
      arcs[arc].residual = arc_capacity == 0 ? 0 : arc_capacity - arcs[arc].residual;
    }
    for (std::uint32_t task = 0; task < num_tasks_; ++task)
      workspace_.unique_offsets[task] = capacity.InPlace(task);
    // Copy both CSR inputs before writing output that can share their storage.
    workspace_.unique_ranks.assign(successor_ranks_.begin(), successor_ranks_.end());
    workspace_.incoming.assign(successor_rank_offsets_.begin(), successor_rank_offsets_.end() - 1);
    previous_face.assign(num_faces_, INVALID_INDEX);
    workspace_.next_edge_indices.assign(workspace_.offsets.begin(),
                                        workspace_.offsets.begin() + source_);
    for (std::uint32_t u_face = 0; u_face < num_faces_; ++u_face)
    {
      // Faces with the same downwind cell are interchangeable. Link the first faces in place.
      auto node = workspace_.unique_ranks[u_face];
      if (workspace_.unique_offsets[node] != 0)
        --workspace_.unique_offsets[node];
      else
      {
        const auto source_arc = workspace_.marks[node];
        if (source_arc == INVALID_INDEX or arcs[source_arc].residual == 0)
          continue;
        --arcs[source_arc].residual;
        while (true)
        {
          auto& next_edge = workspace_.next_edge_indices[node];
          const auto arc_end = workspace_.offsets[node + 1];
          while (next_edge < arc_end and
                 (arcs[next_edge].to <= node or arcs[next_edge].to == source_ or
                  arcs[next_edge].residual == 0))
            ++next_edge;
          if (next_edge == arc_end)
            throw std::logic_error(
              "The CBC local-face slot planner found no arc during flow decomposition.");

          --arcs[next_edge].residual;
          const auto to = arcs[next_edge].to;
          if (to == sink_)
            break;
          node = to;
        }
      }
      previous_face[workspace_.incoming[node]++] = u_face;
    }
  }

  std::size_t ExtractSlotAssignment(const std::size_t matching_size,
                                    std::vector<std::uint32_t>& face_slot_ids) const
  {
    // The upwind cell of the previous face comes first, so its slot ID is available.
    std::uint32_t next_slot = 0;
    for (auto& slot : face_slot_ids)
      slot = slot == INVALID_INDEX ? next_slot++ : face_slot_ids[slot];

    const auto slot_count = static_cast<std::size_t>(num_faces_) - matching_size;
    if (next_slot != slot_count)
      throw std::logic_error(
        "The chains do not match the flow in the CBC local-face slot planner.");
    return slot_count;
  }

  const std::vector<std::uint32_t>& successor_rank_offsets_;
  const std::vector<std::uint32_t>& successor_ranks_;
  SlotPlannerWorkspace& workspace_;
  std::uint32_t num_tasks_ = 0;
  std::uint32_t num_faces_ = 0;
  std::uint32_t source_ = 0;
  std::uint32_t sink_ = 0;
  std::size_t num_nodes_ = 0;
};

} // namespace

void
CheckCBCFlowNetworkSize(std::uint64_t num_vertices, std::uint64_t num_arc_pairs)
{
  // INVALID_INDEX marks a missing vertex or arc, so no index can take this value.
  if (num_vertices >= INVALID_INDEX or num_arc_pairs > INVALID_INDEX / 2)
    throw std::length_error("The CBC compact FLUDS flow network exceeds its 32-bit index range (" +
                            std::to_string(num_vertices) + " vertices and " +
                            std::to_string(num_arc_pairs) + " arc pairs).");
}

std::size_t
BuildMinimumLocalFaceSlotPlan(const std::vector<std::uint32_t>& successor_rank_offsets,
                              const std::vector<std::uint32_t>& successor_ranks,
                              std::vector<std::uint32_t>& face_slot_ids)
{
  ValidateSuccessorOffsets(successor_rank_offsets, successor_ranks.size());
  if (successor_ranks.empty())
  {
    face_slot_ids.clear();
    return 0;
  }

  CheckFaceCount(successor_ranks.size());
  CheckCBCFlowNetworkSize(std::uint64_t{successor_rank_offsets.size()} + 1, 0);
  // The workspace lives for this call only. Its storage is released before the call returns.
  SlotPlannerWorkspace workspace;
  LocalFaceSlotPlanner planner(successor_rank_offsets, successor_ranks, workspace);
  return planner.Solve(face_slot_ids);
}

CBCOrdinaryFacePlan
BuildCBCIncomingLocalFaceSlotPlan(std::uint32_t num_tasks, std::span<const CBCOrdinaryFace> faces)
{
  if (faces.size() > CBC_NO_FACE)
    throw std::length_error("CBC ordinary face IDs exceed their 32-bit range.");
  std::size_t num_local = 0;
  for (const auto& face : faces)
  {
    if (face.reader >= num_tasks or
        (face.producer != CBC_NO_FACE and face.producer >= face.reader) or face.nodes == 0)
      throw std::invalid_argument("CBC ordinary face has invalid endpoints or width.");
    num_local += face.producer != CBC_NO_FACE;
  }

  const auto first_local = static_cast<std::uint32_t>(num_local != faces.size());
  if (num_local != 0)
    CheckCBCFlowNetworkSize(std::uint64_t{num_tasks} + first_local + 2, 0);

  CBCOrdinaryFacePlan plan;
  plan.slots.resize(faces.size());
  plan.predecessors.assign(faces.size(), CBC_NO_FACE);
  plan.slot_node_offsets.push_back(0);
  if (num_local == 0)
  {
    // Every received face starts its own chain when no local face can reuse its slot.
    std::iota(plan.slots.begin(), plan.slots.end(), std::uint32_t{0});
    for (const auto& face : faces)
      plan.slot_node_offsets.push_back(plan.slot_node_offsets.back() + face.nodes);
    return plan;
  }

  // The first row holds received faces when they exist. No face reads into that row.
  const auto row = [first_local](const CBCOrdinaryFace& face)
  { return face.producer == CBC_NO_FACE ? 0U : face.producer + first_local; };
  std::vector<std::uint32_t> offsets(std::size_t{num_tasks} + first_local + 1, 0);
  for (const auto& face : faces)
    ++offsets[row(face) + 1];
  std::partial_sum(offsets.begin(), offsets.end(), offsets.begin());
  auto cursor = offsets;
  std::vector<std::uint32_t> ids(faces.size()), readers(faces.size());
  for (std::uint32_t id = 0; id < faces.size(); ++id)
  {
    const auto& face = faces[id];
    const auto position = cursor[row(face)]++;
    ids[position] = id;
    readers[position] = face.reader + first_local;
  }

  std::vector<std::uint32_t> slots;
  const auto num_slots = BuildMinimumLocalFaceSlotPlan(offsets, readers, slots);
  plan.slot_node_offsets.resize(num_slots + 1, 0);
  std::vector<std::uint32_t> last(num_slots, CBC_NO_FACE);
  for (std::size_t i = 0; i < ids.size(); ++i)
  {
    const auto id = ids[i];
    const auto slot = slots[i];
    plan.slots[id] = slot;
    plan.predecessors[id] = std::exchange(last[slot], id);
    auto& width = plan.slot_node_offsets[std::size_t{slot} + 1];
    width = std::max<std::uint64_t>(width, faces[id].nodes);
  }
  std::partial_sum(
    plan.slot_node_offsets.begin(), plan.slot_node_offsets.end(), plan.slot_node_offsets.begin());
  return plan;
}

} // namespace opensn::detail
