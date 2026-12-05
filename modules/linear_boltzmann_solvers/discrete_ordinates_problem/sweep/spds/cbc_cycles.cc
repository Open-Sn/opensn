// SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep/spds/cbc.h"
#include "framework/graphs/feedback_arc_set.h"
#include "framework/logging/log.h"
#include "framework/mesh/mesh/mesh.h"
#include "framework/runtime.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep/sweep_setup_error.h"
#include "framework/utils/timer.h"
#include <boost/graph/compressed_sparse_row_graph.hpp>
#include <boost/graph/strong_components.hpp>
#include <boost/container_hash/hash.hpp>
#include <algorithm>
#include <array>
#include <cstdlib>
#include <limits>
#include <map>
#include <numeric>
#include <set>
#include <stdexcept>
#include <utility>
#include <tuple>
#include <unordered_set>

namespace opensn
{
using detail::RunSweepCollectiveSequence;
using detail::RunSweepSetupCollectively;
using detail::SweepSetupError;

namespace
{

using CellEdge = CBC_SPDS::CellEdge;
using CellGraph = boost::compressed_sparse_row_graph<boost::directedS>;
using CellPair = std::pair<std::size_t, std::size_t>;

void
CheckCBCCore(const CellGraph& cells,
             const std::unordered_map<std::uint64_t, std::size_t>& vertices,
             std::span<const CellEdge> cuts)
{
  // A cut removes every face from the same upwind cell to the same downwind cell.
  std::unordered_set<CellPair, boost::hash<CellPair>> removed;
  for (const auto& edge : cuts)
    removed.emplace(vertices.at(edge.upwind), vertices.at(edge.downwind));

  std::vector<std::size_t> degree(boost::num_vertices(cells));
  const auto [first, last] = boost::edges(cells);
  for (auto edge = first; edge != last; ++edge)
  {
    const auto from = boost::source(*edge, cells), to = boost::target(*edge, cells);
    if (not removed.contains({from, to}))
      ++degree[to];
  }
  std::vector<std::size_t> ready;
  ready.reserve(degree.size());
  for (std::size_t cell = 0; cell < degree.size(); ++cell)
    if (degree[cell] == 0)
      ready.push_back(cell);
  for (std::size_t i = 0; i < ready.size(); ++i)
  {
    const auto from = ready[i];
    const auto [begin, end] = boost::out_edges(from, cells);
    for (auto edge = begin; edge != end; ++edge)
    {
      const auto to = boost::target(*edge, cells);
      if (not removed.contains({from, to}) and --degree[to] == 0)
        ready.push_back(to);
    }
  }
  if (ready.size() != degree.size())
    throw std::logic_error("The CBC residual cell graph contains a cycle after the cuts.");
}

} // namespace

std::vector<CellEdge>
CBC_SPDS::SelectRemoteCycleFaces(const std::unordered_map<std::uint64_t, int>& owners,
                                 std::span<const CellEdge> edges,
                                 int ranks)
{
  if (owners.empty())
    return {};
  std::unordered_map<std::uint64_t, std::size_t> vertices;
  vertices.reserve(owners.size());
  std::vector<std::uint64_t> ids;
  ids.reserve(owners.size());
  for (const auto& [id, rank] : owners)
  {
    if (rank < 0 or rank >= ranks)
      throw std::logic_error("CBC cycle cell has an invalid owner.");
    ids.push_back(id);
  }
  std::ranges::sort(ids);
  for (const auto id : ids)
    vertices.emplace(id, vertices.size());

  std::vector<CellPair> cell_pairs;
  cell_pairs.reserve(edges.size());
  for (const auto& edge : edges)
    if (vertices.contains(edge.upwind) and vertices.contains(edge.downwind))
      cell_pairs.emplace_back(vertices.at(edge.upwind), vertices.at(edge.downwind));

  const CellGraph cells(
    boost::edges_are_unsorted, cell_pairs.begin(), cell_pairs.end(), owners.size());
  std::vector<std::size_t> component(owners.size());
  const auto num_components = boost::strong_components(
    cells, boost::make_iterator_property_map(component.begin(), get(boost::vertex_index, cells)));

  std::vector<std::vector<const CellEdge*>> candidates(num_components);
  for (const auto& edge : edges)
  {
    const auto src = vertices.find(edge.upwind);
    const auto dst = vertices.find(edge.downwind);
    if (src != vertices.end() and dst != vertices.end() and
        component[src->second] == component[dst->second] and
        owners.at(edge.upwind) != owners.at(edge.downwind))
    {
      if (edge.face_nodes == 0)
        throw std::logic_error("CBC remote cycle face has no nodes.");
      candidates[component[src->second]].push_back(&edge);
    }
  }

  using RankPair = std::pair<int, int>;
  using RankWeights = std::map<RankPair, std::uint64_t>;
  const auto get_rank_pair = [&](const CellEdge& edge)
  { return RankPair{owners.at(edge.upwind), owners.at(edge.downwind)}; };
  const auto find_rank_cuts = [](const RankWeights& weights)
  {
    std::map<int, std::size_t> index;
    for (const auto& [pair, weight] : weights)
    {
      index.try_emplace(pair.first);
      index.try_emplace(pair.second);
    }
    std::vector<int> rank_ids;
    for (auto& [rank, offset] : index)
    {
      offset = rank_ids.size();
      rank_ids.push_back(rank);
    }
    Graph graph(index.size());
    for (const auto& [pair, weight] : weights)
      boost::add_edge(
        index.at(pair.first), index.at(pair.second), static_cast<double>(weight), graph);
    const auto cuts = RemoveCyclicDependencies(graph);
    std::set<RankPair> result;
    for (const auto& [up, down] : cuts)
      result.emplace(rank_ids[up], rank_ids[down]);
    return result;
  };

  std::set<RankPair> pooled_cuts;
  bool pooled_ready = false;
  std::vector<CellEdge> selected;
  for (const auto& faces : candidates)
  {
    if (faces.empty())
      continue;
    RankWeights weights;
    std::set<int> rank_ids;
    for (const auto* edge : faces)
    {
      const auto pair = get_rank_pair(*edge);
      weights[pair] += edge->face_nodes;
      rank_ids.insert(pair.first);
      rank_ids.insert(pair.second);
    }
    auto cuts = find_rank_cuts(weights);
    const auto* chosen = &cuts;
    if (rank_ids.size() > MAX_EXACT_FAS_SCC_SIZE)
    {
      if (not pooled_ready)
      {
        RankWeights pooled;
        for (const auto& component_faces : candidates)
          for (const auto* edge : component_faces)
            pooled[get_rank_pair(*edge)] += edge->face_nodes;
        pooled_cuts = find_rank_cuts(pooled);
        pooled_ready = true;
      }
      std::uint64_t component_cost = 0, pooled_cost = 0;
      for (const auto& [pair, weight] : weights)
      {
        if (cuts.contains(pair))
          component_cost += weight;
        if (pooled_cuts.contains(pair))
          pooled_cost += weight;
      }
      // Use the component cut when both cuts have the same cost.
      if (pooled_cost < component_cost)
        chosen = &pooled_cuts;
    }
    for (const auto* edge : faces)
      if (chosen->contains(get_rank_pair(*edge)))
        selected.push_back(*edge);
  }
  // Both peel passes retain every cycle. Only the owner needs to check this core.
  CheckCBCCore(cells, vertices, selected);
  std::ranges::sort(
    selected,
    {},
    [](const CellEdge& edge)
    { return std::tie(edge.upwind, edge.upwind_face, edge.downwind, edge.downwind_face); });
  return selected;
}

namespace
{

using Words = std::vector<std::uint64_t>;

int
MessageCount(std::size_t size)
{
  if (size > static_cast<std::size_t>(std::numeric_limits<int>::max()))
    throw std::length_error("CBC cycle setup exceeds the MPI count limit.");
  return static_cast<int>(size);
}

struct Gathered
{
  Words values;
  Words counts;
  std::vector<std::size_t> offsets;

  std::span<const std::uint64_t> From(int rank) const
  {
    return std::span<const std::uint64_t>(values).subspan(offsets[rank], counts[rank]);
  }
};

Gathered
Gather(const mpi::Communicator& comm, Words local, int owner)
{
  Gathered result;
  RunSweepSetupCollectively(
    [&]
    {
      if (comm.rank() == owner)
      {
        result.counts.resize(comm.size());
        result.offsets.resize(comm.size());
      }
      local.reserve(1);
      result.values.reserve(1);
    },
    "CBC",
    comm);
  comm.gather(static_cast<std::uint64_t>(local.size()), result.counts, owner);
  std::vector<int> narrow_counts, narrow_offsets;
  bool use_collective = false;
  RunSweepSetupCollectively(
    [&]
    {
      if (comm.rank() == owner)
      {
        std::size_t total = 0;
        for (int rank = 0; rank < comm.size(); ++rank)
        {
          result.offsets[rank] = total;
          if (result.counts[rank] > result.values.max_size() - total)
            throw std::length_error("CBC cycle gather exceeds the allocation limit.");
          total += result.counts[rank];
        }
        result.values.resize(total);
        use_collective = total <= static_cast<std::size_t>(std::numeric_limits<int>::max());
      }
    },
    "CBC",
    comm);
  comm.broadcast(use_collective, owner);
  if (use_collective)
  {
    RunSweepSetupCollectively(
      [&]
      {
        narrow_counts.resize(comm.size());
        narrow_offsets.resize(comm.size());
        if (comm.rank() == owner)
          for (int rank = 0; rank < comm.size(); ++rank)
          {
            narrow_counts[rank] = MessageCount(result.counts[rank]);
            narrow_offsets[rank] = MessageCount(result.offsets[rank]);
          }
      },
      "CBC",
      comm);
    comm.gather(local, result.values, narrow_counts, narrow_offsets, owner);
  }
  else
  {
    constexpr mpi::Tag tag{3};
    constexpr auto limit = static_cast<std::size_t>(std::numeric_limits<int>::max());
    bool valid = true;
    RunSweepCollectiveSequence(
      [&]
      {
        if (comm.rank() == owner)
        {
          for (int rank = 0; rank < comm.size(); ++rank)
          {
            auto* dest = result.values.data() + result.offsets[rank];
            if (rank == owner)
              std::ranges::copy(local, dest);
            else
              for (std::size_t offset = 0; offset < result.counts[rank];)
              {
                const auto length = std::min<std::size_t>(limit, result.counts[rank] - offset);
                mpi::Status status;
                auto request = comm.irecv(rank, tag, dest + offset, static_cast<int>(length));
                mpi::wait(request, status);
                valid &= status.count<std::uint64_t>() == static_cast<int>(length);
                offset += length;
              }
          }
        }
        else
          for (std::size_t offset = 0; offset < local.size();)
          {
            const auto length = std::min(limit, local.size() - offset);
            auto request = comm.isend(owner, tag, local.data() + offset, static_cast<int>(length));
            mpi::wait(request);
            offset += length;
          }
      },
      "CBC core gather",
      comm);
    RunSweepSetupCollectively(
      [&]
      {
        if (not valid)
          throw std::logic_error("CBC cycle gather received an invalid chunk.");
      },
      "CBC",
      comm);
  }
  return result;
}

Words
DistributeRankRecords(const mpi::Communicator& comm, std::vector<Words>& by_rank, int owner)
{
  std::vector<int> sizes;
  RunSweepSetupCollectively(
    [&]
    {
      if (comm.rank() == owner)
      {
        sizes.reserve(comm.size());
        for (const auto& records : by_rank)
          sizes.push_back(MessageCount(records.size()));
      }
    },
    "CBC",
    comm);
  int count = 0;
  comm.scatter(sizes, count, owner);

  constexpr mpi::Tag tag{2};
  Words local;
  std::vector<mpi::Request> sends;
  RunSweepSetupCollectively(
    [&]
    {
      if (comm.rank() == owner)
        sends.reserve(std::ranges::count_if(sizes, [](int size) { return size != 0; }));
      else
        local.resize(count);
    },
    "CBC",
    comm);
  RunSweepCollectiveSequence(
    [&]
    {
      if (comm.rank() == owner)
      {
        for (int rank = 0; rank < comm.size(); ++rank)
          if (rank != owner and sizes[rank] != 0)
            sends.push_back(comm.isend(rank, tag, by_rank[rank].data(), sizes[rank]));
        mpi::wait_all(sends);
        local = std::move(by_rank[owner]);
      }
      else if (count != 0)
      {
        auto receive = comm.irecv(owner, tag, local.data(), count);
        mpi::wait(receive);
      }
    },
    "CBC setup reply",
    comm);
  return local;
}

} // namespace

std::vector<Words>
CBC_SPDS::RankComponentNeighbors(const mpi::Communicator& comm,
                                 const std::vector<std::shared_ptr<CBC_SPDS>>& orderings,
                                 std::span<const int> owners)
{
  std::vector<Words> neighbors;
  RunSweepSetupCollectively([&] { neighbors.reserve(orderings.size()); }, "CBC", comm);
  for (std::size_t g = 0; g < orderings.size(); ++g)
  {
    const auto& spds = *orderings[g];
    Words local;
    RunSweepSetupCollectively(
      [&]
      {
        for (const auto peer : spds.GetLocationSuccessors())
          local.insert(local.end(), {static_cast<std::uint64_t>(peer), 1});
        for (const auto peer : spds.GetLocationDependencies())
          local.insert(local.end(), {static_cast<std::uint64_t>(peer), 0});
      },
      "CBC",
      comm);
    const int owner = owners[g];
    const auto gathered = Gather(comm, std::move(local), owner);
    std::vector<Words> by_rank;
    RunSweepSetupCollectively(
      [&]
      {
        if (comm.rank() != owner)
          return;
        RankEdges outgoing, incoming;
        for (int rank = 0; rank < comm.size(); ++rank)
        {
          const auto words = gathered.From(rank);
          if (words.size() % 2 != 0)
            throw std::logic_error("The CBC rank graph record is incomplete.");
          for (std::size_t i = 0; i < words.size(); i += 2)
          {
            const auto peer = words[i];
            const auto forward = words[i + 1];
            if (not std::cmp_less(peer, comm.size()) or std::cmp_equal(rank, peer) or forward > 1)
              throw std::logic_error("The CBC rank graph edge is invalid.");
            const auto inserted = forward ? outgoing.emplace(rank, static_cast<int>(peer)).second
                                          : incoming.emplace(static_cast<int>(peer), rank).second;
            if (not inserted)
              throw std::logic_error("CBC rank graph has a repeated edge.");
          }
        }
        const auto graph = FilterRankGraph(outgoing, incoming, comm.size());
        by_rank.resize(comm.size());
        for (int rank = 0; rank < comm.size(); ++rank)
          for (const auto& [peer, cyclic] : graph.neighbors[rank])
            if (cyclic)
              by_rank[rank].push_back(peer);
      },
      "CBC",
      comm);
    neighbors.push_back(DistributeRankRecords(comm, by_rank, owner));
  }
  return neighbors;
}

namespace
{

struct Face
{
  std::uint32_t cell;
  unsigned int index;
  std::uint64_t other_cell;
  unsigned int other_index;
  int other_rank;
  unsigned int nodes;
};

struct Ordering
{
  const CBC_SPDS* spds = nullptr;
  std::vector<Face> incoming;
  std::vector<Face> outgoing;
};

std::vector<Ordering>
BuildOrderings(const std::vector<std::shared_ptr<CBC_SPDS>>& orderings,
               const std::vector<Words>& component_neighbors,
               const SPDSFaceNeighborInfoVec& neighbors)
{
  std::vector<Ordering> result(orderings.size());
  for (std::size_t g = 0; g < orderings.size(); ++g)
  {
    const auto& peers = component_neighbors[g];
    if (peers.empty())
      continue;
    auto& ordering = result[g];
    ordering.spds = orderings[g].get();
    const auto& s = *ordering.spds;
    for (const auto& cell : s.GetGrid()->GetLocalCells())
      for (unsigned int f = 0; f < cell->faces.size(); ++f)
      {
        const auto& neighbor = neighbors[cell->local_id][f];
        if (not neighbor.has_neighbor or neighbor.neighbor_local or
            not std::ranges::binary_search(peers, neighbor.neighbor_partition_id) or
            s.IsDelayedRemoteFace(cell->local_id, f))
          continue;
        const auto direction = s.GetCellFaceOrientations()[cell->local_id][f];
        if (direction == FaceOrientation::PARALLEL)
          continue;
        auto& faces =
          direction == FaceOrientation::INCOMING ? ordering.incoming : ordering.outgoing;
        faces.push_back({static_cast<std::uint32_t>(cell->local_id),
                         f,
                         cell->faces[f].neighbor_id,
                         neighbor.neighbor_adj_face,
                         neighbor.neighbor_partition_id,
                         static_cast<unsigned int>(cell->faces[f].vertex_ids.size())});
      }
  }
  return result;
}

using FaceKey = std::array<std::uint64_t, 6>;

std::map<int, std::vector<FaceKey>>
PeerFaceKeys(std::span<const Ordering> orderings, bool outgoing)
{
  std::map<int, std::vector<FaceKey>> keys;
  for (std::size_t g = 0; g < orderings.size(); ++g)
  {
    const auto& ordering = orderings[g];
    for (const auto& face : outgoing ? ordering.outgoing : ordering.incoming)
    {
      const auto local = ordering.spds->GetGrid()->GetLocalCell(face.cell).global_id;
      if (outgoing)
        keys[face.other_rank].push_back(
          {g, local, face.index, face.other_cell, face.other_index, face.nodes});
      else
        keys[face.other_rank].push_back(
          {g, face.other_cell, face.other_index, local, face.index, face.nodes});
    }
  }
  for (auto& [peer, list] : keys)
    std::ranges::sort(list);
  return keys;
}

void
CheckPeerFaces(const mpi::Communicator& comm,
               std::span<const Ordering> orderings,
               const std::vector<Words>& cyclic_neighbors)
{
  struct Peer
  {
    Words send;
    Words receive;
    int send_count = 0;
    int expected_count = 0;
    int actual_count = 0;
    mpi::Request receive_request;
  };
  std::map<int, Peer> peers;
  std::vector<mpi::Request> requests;
  RunSweepSetupCollectively(
    [&]
    {
      const auto expected = PeerFaceKeys(orderings, false);
      const auto sent = PeerFaceKeys(orderings, true);
      for (const auto& list : cyclic_neighbors)
        for (const auto peer : list)
          peers.try_emplace(static_cast<int>(peer));
      for (const auto& [rank, keys] : sent)
      {
        auto& peer = peers.at(rank);
        for (const auto& key : keys)
          peer.send.insert(peer.send.end(), key.begin(), key.end());
        peer.send_count = MessageCount(peer.send.size());
      }
      for (const auto& [rank, keys] : expected)
      {
        auto& peer = peers.at(rank);
        for (const auto& key : keys)
          peer.receive.insert(peer.receive.end(), key.begin(), key.end());
        peer.expected_count = MessageCount(peer.receive.size());
      }
      requests.reserve(peers.size() * 2);
    },
    "CBC",
    comm);
  constexpr mpi::Tag count_tag{0};
  RunSweepCollectiveSequence(
    [&]
    {
      for (auto& [rank, peer] : peers)
        requests.push_back(comm.irecv(rank, count_tag, &peer.actual_count, 1));
      for (auto& [rank, peer] : peers)
        requests.push_back(comm.isend(rank, count_tag, &peer.send_count, 1));
      mpi::wait_all(requests);
      requests.clear();
    },
    "CBC face count exchange",
    comm);

  std::map<int, Words> expected_words;
  RunSweepSetupCollectively(
    [&]
    {
      for (auto& [rank, peer] : peers)
      {
        if (peer.actual_count != peer.expected_count)
          throw std::logic_error("CBC peer face counts differ.");
        expected_words.emplace(rank, std::exchange(peer.receive, {}));
        peer.receive.resize(peer.expected_count);
      }
    },
    "CBC",
    comm);

  constexpr mpi::Tag payload_tag{1};
  RunSweepCollectiveSequence(
    [&]
    {
      for (auto& [rank, peer] : peers)
        if (peer.expected_count != 0)
          peer.receive_request =
            comm.irecv(rank, payload_tag, peer.receive.data(), peer.expected_count);
      for (auto& [rank, peer] : peers)
        if (peer.send_count != 0)
          requests.push_back(comm.isend(rank, payload_tag, peer.send.data(), peer.send_count));
      for (auto& [rank, peer] : peers)
        if (peer.expected_count != 0)
        {
          mpi::Status status;
          mpi::wait(peer.receive_request, status);
          peer.actual_count = status.count<std::uint64_t>();
        }
      mpi::wait_all(requests);
    },
    "CBC face key exchange",
    comm);
  RunSweepSetupCollectively(
    [&]
    {
      for (const auto& [rank, peer] : peers)
        if (peer.actual_count != peer.expected_count or peer.receive != expected_words.at(rank))
          throw std::logic_error("CBC peer face keys differ.");
    },
    "CBC",
    comm);
}

/// Peel state of one ordering on this rank.
struct PeelState
{
  /// Count of unreleased dependencies of each local cell. A peeled cell has a count of zero.
  std::vector<std::uint32_t> degree;
  /// Cells with no unreleased dependencies that the pass did not process yet.
  std::vector<std::uint32_t> ready;
  /// Nonlocal faces through which a peeled cell releases a remote cell, in local cell order.
  std::vector<const Face*> faces;
  /// Reverse pass only: start of the local predecessors of each cell. The last entry is the end.
  std::vector<std::uint32_t> predecessor_offsets;
  /// Reverse pass only: local predecessors of each cell.
  std::vector<std::uint32_t> predecessors;
};

struct PeelResult
{
  /// Unpeeled local cells of each ordering with unpeeled cells on any rank. Empty otherwise.
  std::vector<std::vector<bool>> unpeeled_cells;
  /// Count of unpeeled cells of each ordering on all ranks.
  std::vector<std::uint64_t> unpeeled;
  std::size_t rounds = 0;
  std::uint64_t messages = 0;
  std::uint64_t bytes = 0;
};

PeelResult
Peel(const mpi::Communicator& comm,
     std::span<const Ordering> orderings,
     std::span<const std::uint64_t> active,
     const std::unordered_map<std::uint64_t, std::uint32_t>& local_ids,
     bool reverse)
{
  struct Peer
  {
    Words inbox;
    Words outbox;
    std::size_t remaining_out = 0;
    std::size_t remaining_in = 0;
    mpi::Request receive;
    bool posted = false;
  };
  std::map<int, Peer> peers;
  std::vector<PeelState> states;
  std::vector<mpi::Request> sends;
  const auto face_cell = [](const Face* face) { return face->cell; };
  RunSweepSetupCollectively(
    [&]
    {
      states.resize(orderings.size());
      for (std::size_t g = 0; g < orderings.size(); ++g)
      {
        const auto& graph = orderings[g];
        if (graph.spds == nullptr or (not active.empty() and active[g] == 0))
          continue;
        auto& state = states[g];
        // CBC host tasks check that the local cell count fits in std::uint32_t.
        const auto count = static_cast<std::uint32_t>(graph.spds->GetGrid()->GetLocalCellCount());
        state.degree.assign(count, 0);
        if (reverse)
        {
          // Transpose the local task graph into compressed sparse row format.
          auto& offsets = state.predecessor_offsets;
          offsets.assign(static_cast<std::size_t>(count) + 1, 0);
          for (std::uint32_t c = 0; c < count; ++c)
          {
            const auto successors = graph.spds->GetLocalSuccessors(c);
            state.degree[c] = static_cast<std::uint32_t>(successors.size());
            for (const auto child : successors)
              ++offsets[child + 1];
          }
          std::partial_sum(offsets.begin(), offsets.end(), offsets.begin());
          state.predecessors.resize(offsets.back());
          for (std::uint32_t c = 0; c < count; ++c)
            for (const auto child : graph.spds->GetLocalSuccessors(c))
              state.predecessors[offsets[child]++] = c;
          // The fill moved each start to the next start. Move the starts back.
          std::shift_right(offsets.begin(), offsets.end(), 1);
          offsets.front() = 0;
        }
        else
          for (std::uint32_t c = 0; c < count; ++c)
            for (const auto child : graph.spds->GetLocalSuccessors(c))
              ++state.degree[child];

        const auto& release_faces = reverse ? graph.incoming : graph.outgoing;
        state.faces.reserve(release_faces.size());
        for (const auto& face : release_faces)
        {
          ++peers[face.other_rank].remaining_out;
          state.faces.push_back(&face);
        }
        // Keep the face order of each cell so that the messages do not change.
        std::ranges::stable_sort(state.faces, {}, face_cell);
        for (const auto& face : reverse ? graph.outgoing : graph.incoming)
        {
          ++peers[face.other_rank].remaining_in;
          ++state.degree[face.cell];
        }
        for (std::uint32_t c = 0; c < count; ++c)
          if (state.degree[c] == 0)
            state.ready.push_back(c);
      }
      for (auto& [rank, peer] : peers)
      {
        const auto in = MessageCount(2 * peer.remaining_in);
        const auto out = MessageCount(2 * peer.remaining_out);
        peer.inbox.resize(in);
        peer.outbox.reserve(std::max(1, out));
      }

      sends.reserve(peers.size());
    },
    "CBC",
    comm);

  const auto release = [](PeelState& state, std::uint32_t cell)
  {
    if (--state.degree[cell] == 0)
      state.ready.push_back(cell);
  };

  PeelResult result;
  for (;;)
  {
    ++result.rounds;
    for (auto& [rank, peer] : peers)
      peer.outbox.clear();
    for (std::size_t g = 0; g < states.size(); ++g)
    {
      auto& state = states[g];
      while (not state.ready.empty())
      {
        const auto c = state.ready.back();
        state.ready.pop_back();
        const auto adjacent =
          reverse ? std::span<const std::uint32_t>(state.predecessors)
                      .subspan(state.predecessor_offsets[c],
                               state.predecessor_offsets[c + 1] - state.predecessor_offsets[c])
                  : orderings[g].spds->GetLocalSuccessors(c);
        for (const auto d : adjacent)
          release(state, d);
        for (const auto* face : std::ranges::equal_range(state.faces, c, {}, face_cell))
        {
          auto& words = peers.at(face->other_rank).outbox;
          words.push_back(g);
          words.push_back(face->other_cell);
        }
      }
    }

    std::array<std::uint64_t, 2> local{};
    RunSweepCollectiveSequence(
      [&]
      {
        std::size_t pending_receives = 0;
        constexpr mpi::Tag tag{1};
        for (auto& [rank, peer] : peers)
          if (peer.remaining_in != 0)
          {
            peer.receive =
              comm.irecv(rank, tag, peer.inbox.data(), static_cast<int>(peer.inbox.size()));
            peer.posted = true;
            ++pending_receives;
          }
        for (auto& [rank, peer] : peers)
          if (peer.remaining_out != 0)
          {
            const auto count = peer.outbox.size() / 2;
            if (count > peer.remaining_out)
            {
              local[1] = 1;
              peer.outbox.clear();
            }
            sends.push_back(
              comm.isend(rank, tag, peer.outbox.data(), static_cast<int>(peer.outbox.size())));
            const auto sent = peer.outbox.size() / 2;
            peer.remaining_out -= sent;
            local[0] += sent;
            ++result.messages;
            result.bytes += sizeof(std::uint64_t) * peer.outbox.size();
          }
        while (pending_receives != 0)
          for (auto& [rank, peer] : peers)
          {
            mpi::Status status;
            if (not peer.posted or not mpi::test(peer.receive, status))
              continue;
            const auto n = status.count<std::uint64_t>();
            const bool valid =
              n >= 0 and n % 2 == 0 and not std::cmp_greater(n / 2, peer.remaining_in);
            if (not valid)
              local[1] = 1;
            for (int i = 0; valid and i < n; i += 2)
            {
              const auto g = peer.inbox[i];
              const auto cell = local_ids.find(peer.inbox[i + 1]);
              if (g >= states.size() or cell == local_ids.end() or
                  cell->second >= states[g].degree.size() or states[g].degree[cell->second] == 0)
                local[1] = 1;
              else
                release(states[g], cell->second);
            }
            if (valid)
              peer.remaining_in -= n / 2;
            peer.posted = false;
            --pending_receives;
          }
        mpi::wait_all(sends);
        sends.clear();
      },
      "CBC peel exchange",
      comm);
    std::array<std::uint64_t, 2> global{};
    comm.all_reduce(local.data(), 2, global.data(), mpi::op::sum<std::uint64_t>());
    if (global[1] != 0)
      throw SweepSetupError("CBC peel received an invalid face release.");
    if (global[0] == 0)
      break;
  }

  std::vector<std::uint64_t> local;
  RunSweepSetupCollectively(
    [&]
    {
      local.resize(states.size());
      for (std::size_t g = 0; g < states.size(); ++g)
        local[g] = std::ranges::count_if(states[g].degree, [](auto degree) { return degree != 0; });
      result.unpeeled.resize(states.size());
    },
    "CBC",
    comm);
  comm.all_reduce(local, result.unpeeled, mpi::op::sum<std::uint64_t>());
  RunSweepSetupCollectively(
    [&]
    {
      // Keep one bit per cell, and only for the orderings that keep unpeeled cells.
      result.unpeeled_cells.resize(states.size());
      for (std::size_t g = 0; g < states.size(); ++g)
        if (result.unpeeled[g] != 0 and not states[g].degree.empty())
        {
          auto& cells = result.unpeeled_cells[g];
          cells.reserve(states[g].degree.size());
          for (const auto degree : states[g].degree)
            cells.push_back(degree != 0);
        }
    },
    "CBC",
    comm);
  return result;
}

Words
PackCore(const Ordering& ordering,
         const std::vector<bool>& forward,
         const std::vector<bool>& reverse)
{
  Words result{0};
  if (ordering.spds == nullptr)
    return result;
  const auto& grid = *ordering.spds->GetGrid();
  const auto in_core = [&](const std::size_t cell) { return forward[cell] and reverse[cell]; };
  const auto count = grid.GetLocalCellCount();

  for (std::size_t c = 0; c < count; ++c)
    if (in_core(c))
      result.push_back(grid.GetLocalCell(c).global_id);
  result[0] = result.size() - 1;
  for (std::size_t c = 0; c < count; ++c)
    if (in_core(c))
      for (const auto target : ordering.spds->GetLocalSuccessors(c))
        if (in_core(target))
          result.insert(
            result.end(),
            {grid.GetLocalCell(c).global_id, grid.GetLocalCell(target).global_id, 0, 0});
  for (const auto& face : ordering.outgoing)
    if (in_core(face.cell))
      result.insert(result.end(),
                    {grid.GetLocalCell(face.cell).global_id,
                     face.other_cell,
                     (std::uint64_t{face.index} << 32) | face.other_index,
                     face.nodes});
  return result;
}

std::vector<Words>
FindCoreCuts(const Gathered& gathered, int ranks)
{
  std::unordered_map<std::uint64_t, int> owners;
  std::vector<CellEdge> edges;
  for (int peer = 0; peer < ranks; ++peer)
  {
    const auto words = gathered.From(peer);
    if (words.empty() or words.front() >= words.size() or
        (words.size() - words.front() - 1) % 4 != 0)
      throw std::logic_error("The CBC cycle core record is invalid.");
    for (const auto cell : words.subspan(1, words[0]))
      if (not owners.emplace(cell, peer).second)
        throw std::logic_error("A CBC core cell has multiple owners.");
    for (auto i = static_cast<std::size_t>(words[0]) + 1; i < words.size(); i += 4)
      edges.push_back({words[i],
                       words[i + 1],
                       static_cast<unsigned int>(words[i + 2] >> 32),
                       static_cast<unsigned int>(words[i + 2]),
                       static_cast<unsigned int>(words[i + 3])});
  }
  std::vector<Words> by_rank(ranks);
  for (const auto& edge : CBC_SPDS::SelectRemoteCycleFaces(owners, edges, ranks))
  {
    auto& from = by_rank[owners.at(edge.upwind)];
    auto& to = by_rank[owners.at(edge.downwind)];
    from.insert(from.end(), {edge.upwind, edge.upwind_face});
    to.insert(to.end(), {edge.downwind, edge.downwind_face});
  }
  return by_rank;
}

void
LogPeel(const mpi::Communicator& comm, const PeelResult& result, const char* label)
{
  const std::array<std::uint64_t, 2> local{result.messages, result.bytes};
  std::array<std::uint64_t, 2> global{};
  comm.all_reduce(local.data(), 2, global.data(), mpi::op::sum<std::uint64_t>());
  if (comm.rank() == 0)
    log.Log0Verbose1() << "CBC " << label << ". Rounds " << result.rounds << ". Messages "
                       << global[0] << ". Payload bytes " << global[1] << ".";
}

} // namespace

void
CBC_SPDS::BreakCycles(const std::vector<std::shared_ptr<CBC_SPDS>>& orderings,
                      const SPDSFaceNeighborInfoVec& neighbors,
                      std::span<const int> owners)
{
  if (orderings.empty() or mpi_comm.size() == 1)
    return;

  auto comm = mpi_comm.duplicate();
  try
  {
    Timer timer;
    const auto component_neighbors = RankComponentNeighbors(comm, orderings, owners);
    const bool local_cycle = std::ranges::any_of(
      component_neighbors, [](const Words& peers) { return not peers.empty(); });
    bool any_cycle = false;
    comm.all_reduce(local_cycle, any_cycle, mpi::op::logical_or<bool>());
    if (any_cycle)
    {
      std::unordered_map<std::uint64_t, std::uint32_t> local_ids;
      std::vector<Ordering> inputs;
      RunSweepSetupCollectively(
        [&]
        {
          const auto& grid = *orderings.front()->GetGrid();
          for (const auto& cell : grid.GetLocalCells())
            if (not local_ids.emplace(cell->global_id, cell->local_id).second)
              throw std::logic_error("CBC has a repeated local cell ID.");
          inputs = BuildOrderings(orderings, component_neighbors, neighbors);
        },
        "CBC",
        comm);
      CheckPeerFaces(comm, inputs, component_neighbors);
      auto forward = Peel(comm, inputs, {}, local_ids, false);
      LogPeel(comm, forward, "forward peel");
      if (std::ranges::any_of(forward.unpeeled, [](auto cells) { return cells != 0; }))
      {
        auto reverse = Peel(comm, inputs, forward.unpeeled, local_ids, true);
        LogPeel(comm, reverse, "reverse peel");
        for (std::size_t g = 0; g < inputs.size(); ++g)
        {
          if (forward.unpeeled[g] == 0)
            continue;
          const int owner = owners[g];
          Words core;
          RunSweepSetupCollectively(
            [&]
            { core = PackCore(inputs[g], forward.unpeeled_cells[g], reverse.unpeeled_cells[g]); },
            "CBC",
            comm);
          const auto gathered = Gather(comm, std::move(core), owner);
          std::vector<Words> cuts;
          RunSweepSetupCollectively(
            [&]
            {
              if (comm.rank() == owner)
                cuts = FindCoreCuts(gathered, comm.size());
            },
            "CBC",
            comm);
          const auto local_cuts = DistributeRankRecords(comm, cuts, owner);
          RunSweepSetupCollectively(
            [&]
            {
              if (local_cuts.size() % 2 != 0)
                throw std::logic_error("CBC received an incomplete cut face key.");
              std::vector<std::uint32_t> face_offsets;
              const auto& cells = orderings[g]->GetCellFaceOffsets();
              for (std::size_t i = 0; i < local_cuts.size(); i += 2)
              {
                const auto cell = local_ids.at(local_cuts[i]);
                if (local_cuts[i + 1] >= cells[cell + 1] - cells[cell])
                  throw std::logic_error("CBC cut has an invalid face index.");
                face_offsets.push_back(cells[cell] + static_cast<unsigned int>(local_cuts[i + 1]));
              }
              // Keep the cuts from an earlier call. BuildOrderings skips these faces, so the new
              // cuts do not include them.
              const auto earlier_cuts = orderings[g]->GetRemoteCycleFaces();
              face_offsets.insert(face_offsets.end(), earlier_cuts.begin(), earlier_cuts.end());
              orderings[g]->ApplyRemoteCycleFaces(std::move(face_offsets));
            },
            "CBC",
            comm);
        }
        // Define OPENSN_CBC_CHECK_DISTRIBUTED_PEEL to check the cut graph on its unpeeled cells.
#ifdef OPENSN_CBC_CHECK_DISTRIBUTED_PEEL
        RunSweepSetupCollectively(
          [&] { inputs = BuildOrderings(orderings, component_neighbors, neighbors); }, "CBC", comm);
        const auto checked = Peel(comm, inputs, forward.unpeeled, local_ids, false);
        LogPeel(comm, checked, "check peel");
        if (std::ranges::any_of(checked.unpeeled, [](auto cells) { return cells != 0; }))
          throw SweepSetupError("CBC cut graph contains a cycle.");
#endif
      }
      log.Log0Verbose1() << "CBC cycle setup milliseconds " << timer.GetTime();
    }
  }
  catch (const SweepSetupError&)
  {
    // The setup checks report the same failure to all ranks.
    comm.free();
    throw;
  }
  catch (...)
  {
    // Abort because an MPI operation may still be active in this communicator.
    comm.abort(EXIT_FAILURE);
    std::terminate();
  }
  comm.free();
}

} // namespace opensn
