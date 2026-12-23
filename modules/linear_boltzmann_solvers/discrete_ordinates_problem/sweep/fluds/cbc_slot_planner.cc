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
#include <functional>
#include <limits>
#include <numeric>
#include <map>
#include <span>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace opensn::detail
{
namespace
{

constexpr std::uint32_t INVALID_INDEX = std::numeric_limits<std::uint32_t>::max();

struct FlowArc
{
  std::uint32_t to = 0;
  std::uint32_t reverse = 0;
  std::uint32_t residual = 0;
};
static_assert(sizeof(FlowArc) == 3 * sizeof(std::uint32_t));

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

  std::span<const std::uint32_t> offsets;
  std::span<FlowArc> arcs;

  auto NumVertices() const { return static_cast<std::uint32_t>(offsets.size() - 1); }
};

using Edge = TaskNetwork::edge_descriptor;
using OutEdgeIterator = boost::graph_traits<TaskNetwork>::out_edge_iterator;
using VertexIterator = boost::graph_traits<TaskNetwork>::vertex_iterator;
using EdgeIterator = boost::graph_traits<TaskNetwork>::edge_iterator;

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
  return {VertexIterator(0), VertexIterator(g.NumVertices())};
}
std::size_t
num_vertices(const TaskNetwork& g)
{
  return g.NumVertices();
}
std::pair<EdgeIterator, EdgeIterator>
edges(const TaskNetwork& g)
{
  return {EdgeIterator(0), EdgeIterator(static_cast<Edge>(g.arcs.size()))};
}
std::size_t
num_edges(const TaskNetwork& g)
{
  return g.arcs.size();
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
BOOST_CONCEPT_ASSERT((boost::Mutable_LvaluePropertyMapConcept<ResidualCapacityMap, Edge>));
BOOST_CONCEPT_ASSERT((boost::LvaluePropertyMapConcept<ReverseEdgeMap, Edge>));
BOOST_CONCEPT_ASSERT((boost::ReadablePropertyMapConcept<VertexIndexMap, std::uint32_t>));

struct Groups
{
  std::vector<std::uint32_t> offsets, ids;
};

std::uint32_t
CheckFaces(std::uint32_t num_tasks, std::span<const CBCOrdinaryFace> faces)
{
  if (faces.size() > INVALID_INDEX)
    throw std::length_error("CBC face IDs exceed their 32-bit range.");
  std::uint32_t num_receives = 0;
  while (num_receives < faces.size() and faces[num_receives].producer == CBC_NO_FACE)
    ++num_receives;
  for (std::size_t id = 0; id < faces.size(); ++id)
  {
    const auto& face = faces[id];
    if (face.reader >= num_tasks or face.nodes == 0 or
        (id >= num_receives and face.producer >= face.reader))
      throw std::invalid_argument("CBC ordinary face has invalid endpoints or width.");
    if (id > num_receives and face.producer < faces[id - 1].producer)
      throw std::invalid_argument("CBC ordinary faces are outside upwind task order.");
  }
  return num_receives;
}

Groups
BuildTaskDependencies(std::uint32_t num_tasks, std::span<const CBCOrdinaryFace> local_faces)
{
  CheckCBCFlowNetworkSize(std::uint64_t{num_tasks} + 2, 0);
  Groups dependencies;
  dependencies.offsets.assign(std::size_t{num_tasks} + 1, 0);
  dependencies.ids.reserve(local_faces.size());
  std::vector<std::uint32_t> last_producer(num_tasks, INVALID_INDEX);
  for (const auto& face : local_faces)
    if (std::exchange(last_producer[face.reader], face.producer) != face.producer)
    {
      ++dependencies.offsets[face.producer + 1];
      dependencies.ids.push_back(face.reader);
    }
  std::partial_sum(
    dependencies.offsets.begin(), dependencies.offsets.end(), dependencies.offsets.begin());
  return dependencies;
}

struct FaceMatches
{
  std::vector<std::uint32_t> release_head;
  std::vector<std::uint32_t> next;
  std::vector<std::uint32_t> local_remaining;
  std::vector<std::uint32_t> receives;
  std::vector<std::uint32_t> writer_offsets;
  std::vector<std::uint32_t> next_writer;
  std::vector<std::uint32_t> predecessors;
  std::vector<std::uint32_t> vertex;

  std::uint32_t TakeRelease(std::uint32_t task)
  {
    return std::exchange(release_head[task], next[release_head[task]]);
  }
};

FaceMatches
MatchLocalReleases(const Groups& dependencies,
                   std::span<const CBCOrdinaryFace> faces,
                   std::uint32_t num_receives)
{
  const auto num_faces = static_cast<std::uint32_t>(faces.size());
  const auto num_tasks = static_cast<std::uint32_t>(dependencies.offsets.size() - 1);
  // Prepend in reverse order to keep local and then received releases in face ID order.
  FaceMatches state;
  auto& [release_head,
         next,
         local_remaining,
         receives,
         writer_offsets,
         next_writer,
         predecessors,
         vertex] = state;
  release_head.assign(num_tasks, INVALID_INDEX);
  next.resize(num_faces);
  local_remaining.resize(num_tasks);
  receives.resize(num_tasks);
  writer_offsets.resize(std::size_t{num_tasks} + 1);
  const auto Prepend = [&](std::uint32_t id, std::uint32_t reader)
  { next[id] = std::exchange(release_head[reader], id); };
  for (auto id = num_receives; id != 0;)
  {
    --id;
    Prepend(id, faces[id].reader);
    ++receives[faces[id].reader];
  }
  for (auto id = num_faces; id != num_receives;)
  {
    --id;
    const auto& face = faces[id];
    Prepend(id, face.reader);
    ++local_remaining[face.reader];
    ++writer_offsets[face.producer + 1];
  }
  std::partial_sum(writer_offsets.begin(), writer_offsets.end(), writer_offsets.begin());
  predecessors.assign(num_faces, CBC_NO_FACE);
  const auto matches = std::span(predecessors).subspan(num_receives);
  next_writer.assign(writer_offsets.begin(), writer_offsets.end() - 1);

  // Rerouting flow cannot add tasks outside paths from releases to unmatched writers.
  vertex.assign(num_tasks, INVALID_INDEX);
  for (std::uint32_t v = 0; v < num_tasks; ++v)
  {
    while (local_remaining[v] != 0 and next_writer[v] < writer_offsets[v + 1])
    {
      matches[next_writer[v]++] = state.TakeRelease(v);
      --local_remaining[v];
    }
    if (release_head[v] != INVALID_INDEX)
      vertex[v] = 0;
    if (vertex[v] != INVALID_INDEX)
      for (auto i = dependencies.offsets[v]; i < dependencies.offsets[v + 1]; ++i)
        vertex[dependencies.ids[i]] = 0;
  }

  return state;
}

struct FaceFlowNetwork
{
  std::uint32_t source = 0;
  std::vector<std::uint32_t> offsets;
  std::vector<FlowArc> arcs;
  std::vector<std::uint32_t> sink_arcs;
  std::vector<std::uint32_t> cursor;
};

FaceFlowNetwork
BuildFaceFlowNetwork(const Groups& dependencies, std::uint32_t num_faces, FaceMatches& state)
{
  using IDs = std::vector<std::uint32_t>;
  auto& vertex = state.vertex;
  const auto& release_head = state.release_head;
  const auto& writer_offsets = state.writer_offsets;
  const auto& next_writer = state.next_writer;
  const auto num_tasks = static_cast<std::uint32_t>(vertex.size());
  IDs offsets(std::size_t{num_tasks} + 3);
  std::uint32_t source_degree = 0, sink_degree = 0;
  std::uint64_t num_arc_pairs = 0;
  for (auto v = num_tasks; v != 0;)
  {
    --v;
    if (vertex[v] == INVALID_INDEX)
      continue;
    const bool has_writer = next_writer[v] != writer_offsets[v + 1];
    std::uint32_t outgoing = 0;
    for (auto i = dependencies.offsets[v]; i < dependencies.offsets[v + 1]; ++i)
      if (const auto to = dependencies.ids[i]; vertex[to] != INVALID_INDEX)
      {
        ++outgoing;
        ++offsets[to + 1];
      }
    if (not has_writer and outgoing == 0)
    {
      vertex[v] = INVALID_INDEX;
      continue;
    }
    const bool has_release = release_head[v] != INVALID_INDEX;
    const auto degree = std::uint64_t{outgoing} + has_writer + has_release;
    offsets[v + 1] += static_cast<std::uint32_t>(degree);
    num_arc_pairs += degree;
    source_degree += has_release;
    sink_degree += has_writer;
  }

  std::uint32_t source = 0;
  for (std::uint32_t v = 0; v < num_tasks; ++v)
    if (vertex[v] != INVALID_INDEX)
    {
      state.receives[source] = state.receives[v];
      vertex[v] = source++;
      offsets[source] = offsets[v + 1];
    }
  if (source == 0)
    return {};

  CheckCBCFlowNetworkSize(std::uint64_t{source} + 2, num_arc_pairs);
  const auto sink = source + 1;
  offsets.resize(std::size_t{source} + 3);
  offsets[source + 1] = source_degree;
  offsets[sink + 1] = sink_degree;

  std::partial_sum(offsets.begin(), offsets.end(), offsets.begin());
  std::vector<FlowArc> arcs(offsets.back());
  IDs cursor = offsets;
  const auto AddArc = [&](std::uint32_t from, std::uint32_t to, std::uint32_t capacity)
  {
    const auto arc = cursor[from]++;
    const auto reverse = cursor[to]++;
    arcs[arc] = {to, reverse, capacity};
    arcs[reverse] = {from, arc, 0};
    return arc;
  };
  IDs sink_arcs(source, INVALID_INDEX);
  for (std::uint32_t v = 0; v < num_tasks; ++v)
  {
    const auto u = vertex[v];
    if (u == INVALID_INDEX)
      continue;
    if (release_head[v] != INVALID_INDEX)
      AddArc(source, u, state.local_remaining[v]);
    if (next_writer[v] != writer_offsets[v + 1])
      sink_arcs[u] = AddArc(u, sink, writer_offsets[v + 1] - next_writer[v]);
    for (auto i = dependencies.offsets[v]; i < dependencies.offsets[v + 1]; ++i)
      if (const auto to = vertex[dependencies.ids[i]]; to != INVALID_INDEX)
        AddArc(u, to, num_faces);
  }

  return {source, std::move(offsets), std::move(arcs), std::move(sink_arcs), std::move(cursor)};
}

bool
SolveFaceFlow(FaceFlowNetwork& flow,
              std::span<const std::uint32_t> receives,
              bool has_receives,
              std::vector<std::uint32_t>& released)
{
  auto& [source, offsets, arcs, sink_arcs, cursor] = flow;
  const auto sink = source + 1;
  const TaskNetwork network{offsets, arcs};
  // Boost reads only the residual capacities after initialization, so the arrays can alias.
  released.resize(source);
  const auto Augment = [&]
  {
    for (auto arc = offsets[source]; arc < offsets[source + 1]; ++arc)
      released[arcs[arc].to] += arcs[arc].residual;
    const std::size_t flow = boost::boykov_kolmogorov_max_flow(network,
                                                               ResidualCapacityMap{arcs.data()},
                                                               ResidualCapacityMap{arcs.data()},
                                                               ReverseEdgeMap{arcs.data()},
                                                               VertexIndexMap{},
                                                               source,
                                                               sink);
    for (auto arc = offsets[source]; arc < offsets[source + 1]; ++arc)
      released[arcs[arc].to] -= arcs[arc].residual;
    return flow;
  };
  auto num_matches = Augment();
  if (has_receives)
  {
    // Later paths cannot reach a free writer from an unmatched local release.
    for (auto arc = offsets[source]; arc < offsets[source + 1]; ++arc)
      arcs[arc].residual = receives[arcs[arc].to];
    num_matches += Augment();
  }
  return num_matches != 0;
}

void
ExtractFaceMatches(FaceMatches& state,
                   FaceFlowNetwork& flow,
                   std::span<const std::uint32_t> released,
                   std::uint32_t num_receives)
{
  using IDs = std::vector<std::uint32_t>;
  const auto& release_head = state.release_head;
  auto& next = state.next;
  const auto& writer_offsets = state.writer_offsets;
  auto& next_writer = state.next_writer;
  const auto& vertex = state.vertex;
  auto& [source, offsets, arcs, sink_arcs, cursor] = flow;
  const auto num_tasks = static_cast<std::uint32_t>(vertex.size());
  const auto matches = std::span(state.predecessors).subspan(num_receives);
  // Read source and sink flow from forward arcs and dependency flow from reverse arcs.
  auto& first = cursor;
  first.assign(source, INVALID_INDEX);
  IDs last(source, INVALID_INDEX);
  const auto Append = [&](std::uint32_t v, std::uint32_t id)
  {
    // icpx 2026.2 miscompiles a conditional expression as the assignment target.
    if (first[v] == INVALID_INDEX)
      first[v] = id;
    else
      next[last[v]] = id;
    last[v] = id;
    next[id] = INVALID_INDEX;
  };
  for (std::uint32_t v = 0; v < num_tasks; ++v)
  {
    const auto u = vertex[v];
    if (u == INVALID_INDEX)
      continue;
    for (auto i = released[u]; i != 0 and release_head[v] != INVALID_INDEX; --i)
      Append(u, state.TakeRelease(v));
    const auto Take = [&](std::uint32_t count, const auto& give)
    {
      for (; count != 0 and first[u] != INVALID_INDEX; --count)
        give(std::exchange(first[u], next[first[u]]));
    };
    if (sink_arcs[u] != INVALID_INDEX)
    {
      const auto num_free = writer_offsets[v + 1] - next_writer[v];
      Take(num_free - std::min(num_free, arcs[sink_arcs[u]].residual),
           [&](std::uint32_t id) { matches[next_writer[v]++] = id; });
    }
    for (auto arc = offsets[u]; arc < offsets[u + 1] and first[u] != INVALID_INDEX; ++arc)
      // Only dependency arcs go to a higher task.
      if (const auto to = arcs[arc].to; to > u and to < source)
        Take(arcs[arcs[arc].reverse].residual, [&](std::uint32_t id) { Append(to, id); });
  }
}

// Minimum path cover by maximum flow (Fulkerson, Proc. Amer. Math. Soc. 7, 1956, 701–702).
std::vector<std::uint32_t>
LinkFaces(const Groups& dependencies,
          std::span<const CBCOrdinaryFace> faces,
          std::uint32_t num_receives)
{
  auto state = MatchLocalReleases(dependencies, faces, num_receives);
  auto flow = BuildFaceFlowNetwork(dependencies, static_cast<std::uint32_t>(faces.size()), state);
  std::vector<std::uint32_t> released;
  if (flow.source != 0 and SolveFaceFlow(flow, state.receives, num_receives != 0, released))
    ExtractFaceMatches(state, flow, released, num_receives);
  return std::move(state.predecessors);
}

} // namespace

void
CheckCBCFlowNetworkSize(std::uint64_t num_vertices, std::uint64_t num_arc_pairs)
{
  if (num_vertices >= INVALID_INDEX or num_arc_pairs > INVALID_INDEX / 2)
    throw std::length_error("The CBC compact FLUDS flow network exceeds its 32-bit index range (" +
                            std::to_string(num_vertices) + " vertices and " +
                            std::to_string(num_arc_pairs) + " arc pairs).");
}

std::vector<std::uint32_t>
BuildCBCFaceSlotPredecessors(std::uint32_t num_tasks, std::span<const CBCOrdinaryFace> faces)
{
  const auto num_receives = CheckFaces(num_tasks, faces);
  if (num_receives == faces.size())
    return std::vector<std::uint32_t>(faces.size(), CBC_NO_FACE);
  return LinkFaces(
    BuildTaskDependencies(num_tasks, faces.subspan(num_receives)), faces, num_receives);
}

std::vector<std::uint32_t>
BuildCBCFaceSlotPredecessorsByWidth(std::uint32_t num_tasks, std::span<const CBCOrdinaryFace> faces)
{
  const auto num_receives = CheckFaces(num_tasks, faces);
  const auto local_faces = faces.subspan(num_receives);
  std::map<std::uint16_t, std::vector<std::uint32_t>, std::greater<>> ids_by_width;
  for (auto id = num_receives; id < faces.size(); ++id)
    ids_by_width[faces[id].nodes].push_back(id);
  std::vector<std::uint32_t> predecessors(faces.size(), CBC_NO_FACE);
  if (ids_by_width.empty())
    return predecessors;

  const auto dependencies = BuildTaskDependencies(num_tasks, local_faces);
  std::vector<bool> used(num_receives, false);
  std::vector<CBCOrdinaryFace> group;
  std::vector<std::uint32_t> ids;
  for (const auto& [width, local_ids] : ids_by_width)
  {
    group.clear();
    ids.clear();
    const auto Add = [&](std::uint32_t id)
    {
      group.push_back(faces[id]);
      ids.push_back(id);
    };
    for (std::uint32_t id = 0; id < num_receives; ++id)
      if (faces[id].nodes >= width and not used[id])
        Add(id);
    const auto num_group_receives = static_cast<std::uint32_t>(ids.size());
    for (const auto id : local_ids)
      Add(id);

    const auto links = LinkFaces(dependencies, group, num_group_receives);
    for (std::size_t i = num_group_receives; i < links.size(); ++i)
      if (links[i] != CBC_NO_FACE)
      {
        const auto previous = predecessors[ids[i]] = ids[links[i]];
        if (previous < num_receives)
          used[previous] = true;
      }
  }
  return predecessors;
}

CBCOrdinaryFacePlan
BuildCBCIncomingLocalFaceSlotPlan(std::uint32_t num_tasks, std::span<const CBCOrdinaryFace> faces)
{
  CBCOrdinaryFacePlan plan;
  plan.predecessors = BuildCBCFaceSlotPredecessors(num_tasks, faces);
  plan.slots.reserve(faces.size());
  plan.slot_node_offsets.push_back(0);
  // The previous face in a chain has a lower ID, so its slot is available.
  for (std::size_t id = 0; id < faces.size(); ++id)
  {
    const auto previous = plan.predecessors[id];
    if (previous == CBC_NO_FACE)
    {
      plan.slots.push_back(static_cast<std::uint32_t>(plan.slot_node_offsets.size() - 1));
      plan.slot_node_offsets.push_back(0);
    }
    else
      plan.slots.push_back(plan.slots[previous]);
    auto& width = plan.slot_node_offsets[std::size_t{plan.slots.back()} + 1];
    width = std::max<std::uint64_t>(width, faces[id].nodes);
  }
  std::partial_sum(
    plan.slot_node_offsets.begin(), plan.slot_node_offsets.end(), plan.slot_node_offsets.begin());
  return plan;
}

} // namespace opensn::detail
