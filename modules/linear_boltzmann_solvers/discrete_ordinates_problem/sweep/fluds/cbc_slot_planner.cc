// SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep/fluds/cbc_slot_planner.h"
#include <boost/concept/assert.hpp>
#include <boost/graph/graph_concepts.hpp>
#include <boost/graph/graph_traits.hpp>
#include <boost/graph/push_relabel_max_flow.hpp>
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
  std::uint32_t residual = 0;
};
static_assert(sizeof(FlowArc) == 3 * sizeof(std::uint32_t));

// Boost.Graph view of borrowed CSR offsets and residual arcs.
struct SplitNetwork
{
  using vertex_descriptor = std::uint32_t;
  using edge_descriptor = std::uint32_t;
  using directed_category = boost::directed_tag;
  using edge_parallel_category = boost::allow_parallel_edge_tag;
  struct Traversal : boost::incidence_graph_tag, boost::vertex_list_graph_tag
  {
  };
  using traversal_category = Traversal;
  using out_edge_iterator = boost::counting_iterator<std::uint32_t>;
  using vertex_iterator = boost::counting_iterator<std::uint32_t>;
  // Boost uses these types for indices, n, m, and its relabel budget 6*n + m.
  using degree_size_type = std::size_t;
  using vertices_size_type = std::size_t;
  using edges_size_type = std::size_t;
  static vertex_descriptor null_vertex() { return INVALID_INDEX; }

  const std::uint32_t* offsets; // num_nodes + 1 entries
  FlowArc* arcs;                // offsets[num_nodes] entries
  std::uint32_t num_nodes;
};

using Edge = SplitNetwork::edge_descriptor;
using OutEdgeIterator = boost::graph_traits<SplitNetwork>::out_edge_iterator;
using VertexIterator = boost::graph_traits<SplitNetwork>::vertex_iterator;

// IncidenceGraph and VertexListGraph (found by argument-dependent lookup).
std::pair<OutEdgeIterator, OutEdgeIterator>
out_edges(std::uint32_t u, const SplitNetwork& g)
{
  return {OutEdgeIterator(g.offsets[u]), OutEdgeIterator(g.offsets[u + 1])};
}
std::size_t
out_degree(std::uint32_t u, const SplitNetwork& g)
{
  return g.offsets[u + 1] - g.offsets[u];
}
std::uint32_t
target(Edge e, const SplitNetwork& g)
{
  return g.arcs[e].to;
}
std::uint32_t
source(Edge e, const SplitNetwork& g)
{
  return g.arcs[g.arcs[e].reverse].to;
}
std::pair<VertexIterator, VertexIterator>
vertices(const SplitNetwork& g)
{
  return {VertexIterator(0), VertexIterator(g.num_nodes)};
}
std::size_t
num_vertices(const SplitNetwork& g)
{
  return g.num_nodes;
}

std::size_t
num_edges(const SplitNetwork& g)
{
  return g.offsets[g.num_nodes];
}

// This view computes capacities from fixed endpoints and input counts only. Boost uses it
// to initialize the network, convert the flow and check assertions.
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
  value_type operator[](Edge e) const
  {
    const auto from = arcs[arcs[e].reverse].to;
    const auto to = arcs[e].to;
    if (from == source)
      return incoming[to / 2];
    if (to == sink)
      return producer_offsets[from / 2 + 1] - producer_offsets[from / 2];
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

BOOST_CONCEPT_ASSERT((boost::IncidenceGraphConcept<SplitNetwork>));
BOOST_CONCEPT_ASSERT((boost::VertexListGraphConcept<SplitNetwork>));
BOOST_CONCEPT_ASSERT((boost::ReadablePropertyMapConcept<CapacityMap, Edge>));
BOOST_CONCEPT_ASSERT((boost::Mutable_LvaluePropertyMapConcept<ResidualCapacityMap, Edge>));
BOOST_CONCEPT_ASSERT((boost::LvaluePropertyMapConcept<ReverseEdgeMap, Edge>));
BOOST_CONCEPT_ASSERT((boost::ReadablePropertyMapConcept<VertexIndexMap, std::uint32_t>));

void
CheckFlowNetworkSize(std::size_t num_tasks, std::size_t num_faces)
{
  if (num_faces > INVALID_INDEX)
    throw std::length_error("CBC face IDs exceed their 32-bit range.");

  // The network has 2T + 2 vertices and at most 2(3F + T) residual arcs.
  if (num_tasks > (static_cast<std::size_t>(std::numeric_limits<int>::max()) - 1) / 2 or
      2 * (std::uint64_t{3} * num_faces + num_tasks) > INVALID_INDEX)
    throw std::length_error("The CBC compact FLUDS flow network exceeds its 32-bit index range (" +
                            std::to_string(num_tasks) + " tasks and " + std::to_string(num_faces) +
                            " faces).");
}

struct SlotPlannerWorkspace
{
  std::vector<std::uint32_t> offsets;
  std::vector<FlowArc> arcs;
  // Next edge indices for network assembly and flow decomposition.
  std::vector<std::uint32_t> next_edge_indices;
  // During assembly, the workspace holds incoming face counts, distinct-successor CSR, and upwind
  // task indices. During the solve, marks maps downwind tasks to source arcs.
  // During extraction, incoming holds the next upwind face indices and unique_ranks holds downwind
  // cell IDs. This preserves inputs that may share storage with the output.
  std::vector<std::uint32_t> incoming, unique_offsets, unique_ranks, marks;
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
      source_(2 * num_tasks_),
      sink_(source_ + 1),
      num_nodes_(static_cast<std::size_t>(source_) + 2)
  {
    BuildNetwork();
  }

  // Extraction consumes the flow. Solve only once per network.
  // R. P. Dilworth, "A decomposition theorem for partially ordered sets", Ann. Math., 1950.
  // D. R. Fulkerson, "Note on Dilworth's decomposition theorem for partially ordered sets",
  // Proc. Amer. Math. Soc., 1956.
  // A. V. Goldberg and R. E. Tarjan, "A new approach to the maximum-flow problem", J. ACM, 1988.
  // B. V. Cherkassky and A. V. Goldberg, "On implementing the push-relabel method for the maximum
  // flow problem", Algorithmica, 1997.
  std::size_t Solve(std::vector<std::uint32_t>& face_slot_ids)
  {
    SplitNetwork network{
      workspace_.offsets.data(), workspace_.arcs.data(), static_cast<std::uint32_t>(num_nodes_)};
    const auto matching_size =
      boost::push_relabel_max_flow(network,
                                   source_,
                                   sink_,
                                   CapacityMap{workspace_.arcs.data(),
                                               successor_rank_offsets_.data(),
                                               workspace_.incoming.data(),
                                               source_,
                                               sink_,
                                               num_faces_},
                                   ResidualCapacityMap{workspace_.arcs.data()},
                                   ReverseEdgeMap{workspace_.arcs.data()},
                                   VertexIndexMap{});
    ExtractChains(face_slot_ids);
    return ExtractSlotAssignment(matching_size, face_slot_ids);
  }

private:
  static constexpr std::uint32_t TaskEntry(const std::uint32_t task) noexcept { return 2 * task; }

  static constexpr std::uint32_t TaskExit(const std::uint32_t task) noexcept
  {
    return 2 * task + 1;
  }

  void AddEdge(const std::uint32_t from, const std::uint32_t to, const std::uint32_t capacity)
  {
    const auto forward = workspace_.next_edge_indices[from]++;
    const auto reverse = workspace_.next_edge_indices[to]++;
    workspace_.arcs[forward] = {to, reverse, capacity};
    workspace_.arcs[reverse] = {from, forward, 0};
  }

  // Split each task into an entry and an exit. Each distinct dependency links the upwind exit
  // to the downwind entry. Internal arcs have capacity F, the number of faces.
  // Source arcs carry downwind face counts. Sink arcs carry upwind face counts.
  //
  // Source arcs enter the downwind task, so that task can reuse its incoming slot.
  // Each unit of flow links two faces. Subtract the flow from F to get the chain count.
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
    workspace.offsets.assign(num_nodes_ + 1, 0);
    auto Count = [&](auto from, auto to)
    {
      ++workspace.offsets[from + 1];
      ++workspace.offsets[to + 1];
    };
    for (std::uint32_t task = 0; task < num_tasks_; ++task)
    {
      if (workspace.incoming[task])
        Count(source_, TaskEntry(task));
      if (successor_rank_offsets_[task + 1] != successor_rank_offsets_[task])
        Count(TaskEntry(task), sink_);
      Count(TaskEntry(task), TaskExit(task));
      for (auto edge = workspace.unique_offsets[task]; edge < workspace.unique_offsets[task + 1];
           ++edge)
        Count(TaskExit(task), TaskEntry(workspace.unique_ranks[edge]));
    }
    std::partial_sum(workspace.offsets.begin(), workspace.offsets.end(), workspace.offsets.begin());
    workspace.arcs.resize(workspace.offsets.back());
    workspace.next_edge_indices.assign(workspace.offsets.begin(), workspace.offsets.end() - 1);
    workspace.marks.assign(num_tasks_, INVALID_INDEX);
    for (std::uint32_t task = 0; task < num_tasks_; ++task)
      if (workspace.incoming[task])
      {
        workspace.marks[task] = workspace.next_edge_indices[source_];
        AddEdge(source_, TaskEntry(task), workspace.incoming[task]);
      }
    for (std::uint32_t task = 0; task < num_tasks_; ++task)
      if (auto num_produced = successor_rank_offsets_[task + 1] - successor_rank_offsets_[task])
        AddEdge(TaskEntry(task), sink_, num_produced);
    for (std::uint32_t task = 0; task < num_tasks_; ++task)
    {
      AddEdge(TaskEntry(task), TaskExit(task), num_faces_);
      for (auto edge = workspace.unique_offsets[task]; edge < workspace.unique_offsets[task + 1];
           ++edge)
        AddEdge(TaskExit(task), TaskEntry(workspace.unique_ranks[edge]), num_faces_);
    }
  }

  std::uint32_t FlowOnArc(const std::uint32_t arc_index) const noexcept
  {
    return workspace_.arcs[workspace_.arcs[arc_index].reverse].residual;
  }

  void ConsumeFlowUnit(const std::uint32_t arc_index) noexcept
  {
    // After the solve, decrease only the flow that extraction reads.
    --workspace_.arcs[workspace_.arcs[arc_index].reverse].residual;
  }

  // Split the flow into paths along forward arcs. Flow conservation and task order guarantee that
  // each path reaches the sink. Skip exhausted arcs on all later paths.
  void ExtractChains(std::vector<std::uint32_t>& previous_face)
  {
    // Copy both CSR inputs before writing output that can share their storage.
    // The workspace can now reuse the distinct-successor list and incoming counts.
    workspace_.unique_ranks.assign(successor_ranks_.begin(), successor_ranks_.end());
    workspace_.incoming.assign(successor_rank_offsets_.begin(), successor_rank_offsets_.end() - 1);
    previous_face.assign(num_faces_, INVALID_INDEX);
    workspace_.next_edge_indices.assign(workspace_.offsets.begin(),
                                        workspace_.offsets.begin() + source_);
    for (std::uint32_t u_face = 0; u_face < num_faces_; ++u_face)
    {
      // Use successive units of the same source arc for faces with the same downwind cell.
      const auto source_arc = workspace_.marks[workspace_.unique_ranks[u_face]];
      if (FlowOnArc(source_arc) == 0)
        continue;

      ConsumeFlowUnit(source_arc);
      auto node = workspace_.arcs[source_arc].to;
      while (true)
      {
        auto& next_edge = workspace_.next_edge_indices[node];
        const auto arc_end = workspace_.offsets[node + 1];
        while (next_edge < arc_end and
               (workspace_.arcs[next_edge].to <= node or workspace_.arcs[next_edge].to == source_ or
                FlowOnArc(next_edge) == 0))
          ++next_edge;
        if (next_edge == arc_end)
          throw std::logic_error(
            "The CBC local-face slot planner found no arc during flow decomposition.");

        const auto arc_index = next_edge;
        ConsumeFlowUnit(arc_index);
        const auto to = workspace_.arcs[arc_index].to;
        if (to == sink_)
        {
          const auto v_face = workspace_.incoming[node / 2]++;
          previous_face[v_face] = u_face;
          break;
        }
        node = to;
      }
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

  CheckFlowNetworkSize(successor_rank_offsets.size() - 1, successor_ranks.size());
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
    CheckFlowNetworkSize(std::size_t{num_tasks} + first_local, faces.size());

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
