// SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep/spds/cbc.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep/spds/cbc_cycle_gather.h"
#include "framework/graphs/feedback_arc_set.h"
#include "framework/mesh/mesh/mesh.h"
#include "framework/runtime.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep/sweep_setup_error.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep/sweep_parallel_for.h"
#include <boost/graph/adjacency_list.hpp>
#include <boost/graph/compressed_sparse_row_graph.hpp>
#include <boost/graph/strong_components.hpp>
#include <boost/container_hash/hash.hpp>
#include <algorithm>
#include <array>
#include <cstdlib>
#include <iterator>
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
using detail::GatherCBCCycleWords;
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
      if (pooled_cost < component_cost)
        chosen = &pooled_cuts;
    }
    for (const auto* edge : faces)
      if (chosen->contains(get_rank_pair(*edge)))
        selected.push_back(*edge);
  }
  // Both peel passes preserve all cycles.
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

} // namespace

detail::GatheredCBCCycleWords
detail::GatherCBCCycleWords(const mpi::Communicator& comm, Words local, int owner)
{
  GatheredCBCCycleWords result;
  RunSweepSetupCollectively(
    [&]
    {
      if (comm.rank() == owner)
      {
        result.counts.resize(comm.size());
        result.offsets.resize(comm.size());
      }
    },
    "CBC",
    comm);
  comm.gather(static_cast<std::uint64_t>(local.size()), result.counts, owner);
  std::vector<int> narrow_counts, narrow_offsets;
  RunSweepSetupCollectively(
    [&]
    {
      // mpicpp-lite requires counts and offsets on every rank.
      narrow_counts.resize(comm.size());
      narrow_offsets.resize(comm.size());
      if (comm.rank() != owner)
        return;
      std::size_t total = 0;
      for (int rank = 0; rank < comm.size(); ++rank)
      {
        result.offsets[rank] = total;
        narrow_offsets[rank] = MessageCount(total);
        narrow_counts[rank] = MessageCount(result.counts[rank]);
        if (result.counts[rank] > result.values.max_size() - total)
          throw std::length_error("CBC cycle gather exceeds the allocation limit.");
        total += narrow_counts[rank];
      }
      MessageCount(total);
      result.values.resize(total);
    },
    "CBC",
    comm);
  comm.gather(local, result.values, narrow_counts, narrow_offsets, owner);
  return result;
}

namespace
{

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

// Both totals must fit the int counts used by mpicpp-lite all_to_all.
detail::GatheredCBCCycleWords
ExchangeRankRecords(const mpi::Communicator& comm, const std::vector<Words>& records)
{
  const int size = comm.size();
  std::vector<int> send_counts, send_offsets, receive_counts, receive_offsets;
  Words send;
  detail::GatheredCBCCycleWords result;
  RunSweepSetupCollectively(
    [&]
    {
      send.reserve(1);
      result.values.reserve(1);
      receive_counts.resize(size);
      for (const auto& row : records)
      {
        send_offsets.push_back(MessageCount(send.size()));
        const auto count = MessageCount(row.size());
        if (count > std::numeric_limits<int>::max() - send_offsets.back())
          throw std::length_error("CBC rank graph send buffer exceeds the MPI count limit.");
        send_counts.push_back(count);
        send.insert(send.end(), row.begin(), row.end());
      }
    },
    "CBC",
    comm);
  comm.all_to_all(send_counts, receive_counts);
  RunSweepSetupCollectively(
    [&]
    {
      int total = 0;
      for (const int count : receive_counts)
      {
        if (count < 0 or count > std::numeric_limits<int>::max() - total)
          throw std::length_error("CBC rank graph receive buffer exceeds the MPI count limit.");
        receive_offsets.push_back(total);
        total += count;
      }
      result.offsets.assign(receive_offsets.begin(), receive_offsets.end());
      result.counts.assign(receive_counts.begin(), receive_counts.end());
      result.values.resize(total);
    },
    "CBC",
    comm);
  comm.all_to_all(send, send_counts, send_offsets, result.values, receive_counts, receive_offsets);
  return result;
}

// A packed face pair stores two 32-bit indices in one uint64_t.
constexpr auto cycle_core_face_index_bits = std::numeric_limits<std::uint32_t>::digits;

using RankEdges = std::set<std::pair<int, int>>;

std::map<int, std::set<int>>
FindCyclicRankNeighbors(const RankEdges& outgoing, const RankEdges& incoming)
{
  if (outgoing != incoming)
    throw std::logic_error("The incoming and outgoing rank graph metadata for CBC disagree.");
  std::map<int, std::size_t> vertices;
  for (const auto& [from, to] : outgoing)
  {
    vertices.try_emplace(from);
    vertices.try_emplace(to);
  }
  std::size_t index = 0;
  for (auto& [rank, vertex] : vertices)
    vertex = index++;

  boost::adjacency_list<boost::vecS, boost::vecS, boost::directedS> graph(vertices.size());
  for (const auto& [from, to] : outgoing)
    boost::add_edge(vertices.at(from), vertices.at(to), graph);
  std::vector<std::size_t> component(vertices.size());
  boost::strong_components(
    graph, boost::make_iterator_property_map(component.begin(), get(boost::vertex_index, graph)));

  std::map<int, std::set<int>> neighbors;
  for (const auto& [from, to] : outgoing)
    if (component[vertices.at(from)] == component[vertices.at(to)])
    {
      neighbors[from].insert(to);
      neighbors[to].insert(from);
    }
  return neighbors;
}

std::vector<Words>
RankComponentNeighbors(const mpi::Communicator& comm,
                       std::span<const std::shared_ptr<CBC_SPDS>> orderings,
                       std::span<const int> owners)
{
  const int size = comm.size(), owner = comm.rank();
  // Basis: three words per endpoint record for ordering, direction and peer.
  constexpr std::size_t endpoint_record_words = 3;
  constexpr auto limit =
    static_cast<std::size_t>(std::numeric_limits<int>::max()) / endpoint_record_words;
  auto width = orderings.size();
  for (const auto& ordering : orderings)
  {
    const auto endpoints =
      ordering->GetLocationDependencies().size() + ordering->GetLocationSuccessors().size();
    if (endpoints != 0)
      width = std::min(width, limit / size / endpoints);
  }
  width = std::max<std::size_t>(width, 1);
  comm.all_reduce(width, mpi::op::min<std::size_t>());
  if (width < orderings.size())
  {
    std::vector<Words> neighbors;
    for (std::size_t first = 0; first < orderings.size(); first += width)
    {
      const auto count = std::min(width, orderings.size() - first);
      auto batch =
        RankComponentNeighbors(comm, orderings.subspan(first, count), owners.subspan(first, count));
      RunSweepSetupCollectively(
        [&] { std::ranges::move(batch, std::back_inserter(neighbors)); }, "CBC", comm);
    }
    return neighbors;
  }
  std::vector<Words> records;
  RunSweepSetupCollectively(
    [&]
    {
      records.resize(size);
      for (std::size_t g = 0; g < orderings.size(); ++g)
      {
        auto& row = records.at(owners[g]);
        for (const auto peer : orderings[g]->GetLocationSuccessors())
          row.insert(row.end(), {g, static_cast<std::uint64_t>(peer), 1});
        for (const auto peer : orderings[g]->GetLocationDependencies())
          row.insert(row.end(), {g, static_cast<std::uint64_t>(peer), 0});
      }
    },
    "CBC",
    comm);
  const auto gathered = ExchangeRankRecords(comm, records);
  RunSweepSetupCollectively(
    [&]
    {
      for (auto& row : records)
        row.clear();
      struct Edges
      {
        RankEdges outgoing, incoming;
      };
      std::map<std::size_t, Edges> graphs;
      for (int rank = 0; rank < size; ++rank)
      {
        const auto words = gathered.From(rank);
        if (words.size() % 3 != 0)
          throw std::logic_error("The CBC rank graph record is incomplete.");
        for (std::size_t i = 0; i < words.size(); i += 3)
        {
          const auto g = words[i], peer = words[i + 1], forward = words[i + 2];
          if (g >= orderings.size() or owners[g] != owner or std::cmp_greater_equal(peer, size) or
              std::cmp_equal(rank, peer) or forward > 1)
            throw std::logic_error("The CBC rank graph edge is invalid.");
          auto& graph = graphs[g];
          const auto inserted = forward
                                  ? graph.outgoing.emplace(rank, static_cast<int>(peer)).second
                                  : graph.incoming.emplace(static_cast<int>(peer), rank).second;
          if (not inserted)
            throw std::logic_error("CBC rank graph has a repeated edge.");
        }
      }
      // A cross-rank cell cycle projects to a closed walk in one rank SCC.
      for (const auto& [g, edges] : graphs)
      {
        for (const auto& [rank, peers] : FindCyclicRankNeighbors(edges.outgoing, edges.incoming))
          for (const int peer : peers)
            records[rank].insert(records[rank].end(), {g, static_cast<std::uint64_t>(peer)});
      }
    },
    "CBC",
    comm);
  const auto replies = ExchangeRankRecords(comm, records);
  std::vector<Words> neighbors;
  RunSweepSetupCollectively(
    [&]
    {
      neighbors.resize(orderings.size());
      for (int rank = 0; rank < size; ++rank)
      {
        const auto words = replies.From(rank);
        if (words.size() % 2 != 0)
          throw std::logic_error("The CBC rank graph reply is incomplete.");
        for (std::size_t i = 0; i < words.size(); i += 2)
        {
          const auto g = words[i], peer = words[i + 1];
          if (g >= orderings.size() or owners[g] != rank or std::cmp_greater_equal(peer, size))
            throw std::logic_error("The CBC rank graph reply is invalid.");
          neighbors[g].push_back(peer);
        }
      }
    },
    "CBC",
    comm);
  return neighbors;
}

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

template <typename Function>
void
ForEachOrdering(std::size_t count, std::size_t max_threads, const Function& apply)
{
  const auto workers = SetupThreadCount(max_threads, count);
  if (workers > 1)
    ParallelFor(count, workers, apply);
  else
    for (std::size_t g = 0; g < count; ++g)
      apply(g);
}

std::vector<Ordering>
BuildOrderings(std::span<const std::shared_ptr<CBC_SPDS>> orderings,
               const std::vector<Words>& component_neighbors,
               const SPDSFaceNeighborInfoVec& neighbors,
               std::size_t max_threads,
               bool check_only)
{
  std::vector<Face> boundary;
  const auto& grid = *orderings.front()->GetGrid();
  if (std::cmp_greater(grid.GetLocalCellCount(), std::numeric_limits<std::uint32_t>::max()))
    throw std::length_error("The CBC local graph exceeds its cell-index range.");
  for (const auto& cell : grid.GetLocalCells())
    for (unsigned int f = 0; f < cell->faces.size(); ++f)
    {
      const auto& neighbor = neighbors[cell->local_id][f];
      if (neighbor.has_neighbor and not neighbor.neighbor_local)
        boundary.push_back({static_cast<std::uint32_t>(cell->local_id),
                            f,
                            cell->faces[f].neighbor_id,
                            neighbor.neighbor_adj_face,
                            neighbor.neighbor_partition_id,
                            static_cast<unsigned int>(cell->faces[f].vertex_ids.size())});
    }

  // Both peers sort by the same unordered pair of global cell IDs.
  if (check_only)
    std::ranges::sort(boundary,
                      {},
                      [&](const Face& face)
                      {
                        const auto local = grid.GetLocalCell(face.cell).global_id;
                        const auto [low, high] = std::minmax(local, face.other_cell);
                        return std::tuple{face.other_rank, low, high};
                      });

  std::vector<Ordering> result(orderings.size());
  const auto build = [&](std::size_t g)
  {
    const auto& peers = component_neighbors[g];
    if (peers.empty())
      return;
    auto& ordering = result[g];
    ordering.spds = orderings[g].get();
    const auto& s = *ordering.spds;
    for (const auto& face : boundary)
    {
      if (not std::ranges::binary_search(peers, face.other_rank) or
          s.IsDelayedRemoteFace(face.cell, face.index))
        continue;
      const auto direction = s.GetCellFaceOrientations()[face.cell][face.index];
      if (direction == FaceOrientation::PARALLEL)
        continue;
      auto& faces = direction == FaceOrientation::INCOMING ? ordering.incoming : ordering.outgoing;
      // The no-lag check uses one dependency per directed remote cell pair.
      if (check_only and not faces.empty() and faces.back().cell == face.cell and
          faces.back().other_cell == face.other_cell and faces.back().other_rank == face.other_rank)
        continue;
      faces.push_back(face);
    }
  };
  ForEachOrdering(orderings.size(), max_threads, build);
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
    if (not ordering.spds)
      continue;
    const auto& grid = *ordering.spds->GetGrid();
    for (const auto& face : outgoing ? ordering.outgoing : ordering.incoming)
    {
      const auto local = grid.GetLocalCell(face.cell).global_id;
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
               const std::vector<Words>& cyclic_neighbors,
               bool check_only)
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
      for (const auto& list : cyclic_neighbors)
        for (const auto peer : list)
          peers.try_emplace(static_cast<int>(peer));
      if (check_only)
      {
        for (std::size_t g = 0; g < orderings.size(); ++g)
        {
          const auto& ordering = orderings[g];
          if (not ordering.spds)
            continue;
          const auto& grid = *ordering.spds->GetGrid();
          for (const auto& face : ordering.outgoing)
          {
            auto& words = peers.at(face.other_rank).send;
            words.insert(words.end(), {g, grid.GetLocalCell(face.cell).global_id, face.other_cell});
          }
          for (const auto& face : ordering.incoming)
          {
            auto& words = peers.at(face.other_rank).receive;
            words.insert(words.end(), {g, face.other_cell, grid.GetLocalCell(face.cell).global_id});
          }
        }
      }
      else
        for (const bool outgoing : {true, false})
          for (const auto& [rank, keys] : PeerFaceKeys(orderings, outgoing))
          {
            auto& peer = peers.at(rank);
            auto& words = outgoing ? peer.send : peer.receive;
            for (const auto& key : keys)
              words.insert(words.end(), key.begin(), key.end());
          }
      for (auto& [rank, peer] : peers)
      {
        peer.send_count = MessageCount(peer.send.size());
        peer.expected_count = MessageCount(peer.receive.size());
      }
      // Two requests per peer, one send and one receive.
      constexpr std::size_t requests_per_peer = 2;
      if (peers.size() >
          static_cast<std::size_t>(std::numeric_limits<int>::max()) / requests_per_peer)
        throw std::length_error("CBC peer requests exceed the MPI count limit.");
      requests.reserve(peers.size() * requests_per_peer);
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

struct PeelState
{
  std::vector<std::uint32_t> degree;
  std::vector<std::uint32_t> ready;
  std::vector<const Face*> faces;
  // Each worker stages releases privately until the caller packs the peer messages.
  std::vector<const Face*> released;
  std::vector<bool> has_remote;
  std::vector<std::uint32_t> predecessor_offsets;
  std::vector<std::uint32_t> predecessors;
};

struct PeelResult
{
  std::vector<std::vector<bool>> unpeeled_cells;
  std::vector<std::uint64_t> unpeeled;
  std::optional<CBC_SPDS::CyclicOrdering> first_cycle;
};

PeelResult
Peel(const mpi::Communicator& comm,
     std::span<const Ordering> orderings,
     std::span<const std::uint64_t> active,
     const std::unordered_map<std::uint64_t, std::uint32_t>& local_ids,
     bool reverse,
     std::size_t max_threads,
     bool check_only)
{
  // One ordering ID and one downwind cell ID per face release record.
  constexpr int release_record_words = 2;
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
      const auto initialize = [&](std::size_t g)
      {
        const auto& graph = orderings[g];
        if (graph.spds == nullptr or (not active.empty() and active[g] == 0))
          return;
        auto& state = states[g];
        const auto count = static_cast<std::uint32_t>(graph.spds->GetGrid()->GetLocalCellCount());
        state.degree.assign(count, 0);
        // Each cell becomes ready at most once. Receiving releases must not allocate.
        state.ready.reserve(count);
        if (reverse)
        {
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
            {
              if (child >= count)
                throw std::logic_error("The CBC local graph has an invalid successor.");
              ++state.degree[child];
            }

        const auto& release_faces = reverse ? graph.incoming : graph.outgoing;
        state.has_remote.resize(count);
        state.faces.reserve(release_faces.size());
        for (const auto& face : release_faces)
        {
          state.has_remote[face.cell] = true;
          state.faces.push_back(&face);
        }
        std::ranges::stable_sort(state.faces, {}, face_cell);
        for (const auto& face : reverse ? graph.outgoing : graph.incoming)
          ++state.degree[face.cell];
        for (std::uint32_t c = 0; c < count; ++c)
          if (state.degree[c] == 0)
            state.ready.push_back(c);
      };
      ForEachOrdering(orderings.size(), max_threads, initialize);
      for (std::size_t g = 0; g < states.size(); ++g)
      {
        if (states[g].degree.empty())
          continue;
        const auto& graph = orderings[g];
        for (const auto& face : reverse ? graph.incoming : graph.outgoing)
          ++peers[face.other_rank].remaining_out;
        for (const auto& face : reverse ? graph.outgoing : graph.incoming)
          ++peers[face.other_rank].remaining_in;
      }
      for (auto& [rank, peer] : peers)
      {
        if (std::max(peer.remaining_in, peer.remaining_out) >
            static_cast<std::size_t>(std::numeric_limits<int>::max()) / release_record_words)
          throw std::length_error("CBC face releases exceed the MPI count limit.");
        const auto in = MessageCount(release_record_words * peer.remaining_in);
        const auto out = MessageCount(release_record_words * peer.remaining_out);
        peer.inbox.resize(in);
        peer.outbox.reserve(std::max(1, out));
      }

      sends.reserve(peers.size());
    },
    "CBC",
    comm);

  const auto release = [](PeelState& state, std::uint32_t cell)
  {
    if (state.degree[cell] == 0)
      throw std::logic_error("CBC released a cell dependency twice.");
    if (--state.degree[cell] == 0)
      state.ready.push_back(cell);
  };

  PeelResult result;
  // No releases imply quiescence only after all peer requests have completed.
  std::vector<std::size_t> work;
  const auto peel_local = [&]()
  {
    work.clear();
    for (std::size_t g = 0; g < states.size(); ++g)
      if (not states[g].ready.empty())
        work.push_back(g);
    ForEachOrdering(
      work.size(),
      max_threads,
      [&](std::size_t i)
      {
        const auto g = work[i];
        auto& state = states[g];
        state.released.clear();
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
          if (state.has_remote[c])
            for (const auto* face : std::ranges::equal_range(state.faces, c, {}, face_cell))
              state.released.push_back(face);
        }
      });
  };
  const auto pack_releases = [&]()
  {
    for (auto& [rank, peer] : peers)
      peer.outbox.clear();
    for (const auto g : work)
      for (const auto* face : states[g].released)
      {
        auto& words = peers.at(face->other_rank).outbox;
        words.push_back(g);
        words.push_back(face->other_cell);
      }
  };
  const auto apply_releases = [&](Peer& peer, int n)
  {
    if (n < 0 or n % release_record_words != 0 or
        std::cmp_greater(n / release_record_words, peer.remaining_in))
      throw SweepSetupError("CBC peel received an invalid number of face releases.");
    for (int i = 0; i < n; i += release_record_words)
    {
      const auto g = peer.inbox[i];
      const auto cell = local_ids.find(peer.inbox[i + 1]);
      if (g >= states.size() or cell == local_ids.end() or
          cell->second >= states[g].degree.size() or states[g].degree[cell->second] == 0)
        throw SweepSetupError("CBC peel received an invalid face release.");
      release(states[g], cell->second);
    }
    peer.remaining_in -= n / release_record_words;
  };
  const auto exchange_releases = [&]()
  {
    bool released_remote_face = false;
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
        const auto count = peer.outbox.size() / release_record_words;
        if (count > peer.remaining_out)
          throw SweepSetupError("CBC peel produced too many face releases for a peer.");
        sends.push_back(
          comm.isend(rank, tag, peer.outbox.data(), static_cast<int>(peer.outbox.size())));
        const auto sent = peer.outbox.size() / release_record_words;
        peer.remaining_out -= sent;
        released_remote_face |= sent != 0;
      }
    while (pending_receives != 0)
      for (auto& [rank, peer] : peers)
      {
        mpi::Status status;
        if (not peer.posted or not mpi::test(peer.receive, status))
          continue;
        apply_releases(peer, status.count<std::uint64_t>());
        peer.posted = false;
        --pending_receives;
      }
    mpi::wait_all(sends);
    sends.clear();
    return released_remote_face;
  };
  const auto should_continue = [&](bool released_remote_face)
  {
    comm.all_reduce(released_remote_face, mpi::op::logical_or<bool>());
    return released_remote_face;
  };

  // Once a peer can post its next receive, a local failure in any round must abort the phase.
  RunSweepCollectiveSequence(
    [&]
    {
      while (true)
      {
        peel_local();
        pack_releases();
        if (not should_continue(exchange_releases()))
          break;
      }
    },
    "CBC distributed peel",
    comm);

  std::vector<std::uint64_t> local;
  RunSweepSetupCollectively(
    [&]
    {
      local.resize(states.size());
      ForEachOrdering(states.size(),
                      max_threads,
                      [&](std::size_t g)
                      {
                        local[g] = std::ranges::count_if(states[g].degree,
                                                         [](auto degree) { return degree != 0; });
                      });
      MessageCount(local.size());
      result.unpeeled.resize(states.size());
    },
    "CBC",
    comm);
  comm.all_reduce(local, result.unpeeled, mpi::op::sum<std::uint64_t>());
  if (check_only)
  {
    const auto residual =
      std::ranges::find_if(result.unpeeled, [](auto count) { return count != 0; });
    if (residual == result.unpeeled.end())
      return result;

    const auto index = static_cast<std::size_t>(residual - result.unpeeled.begin());
    auto lowest_cell = std::numeric_limits<std::uint64_t>::max();
    if (const auto* spds = orderings[index].spds)
      for (const auto& cell : spds->GetGrid()->GetLocalCells())
        if (states[index].degree[cell->local_id] != 0)
          lowest_cell = std::min(lowest_cell, cell->global_id);
    comm.all_reduce(lowest_cell, mpi::op::min<std::uint64_t>());
    result.first_cycle = CBC_SPDS::CyclicOrdering{index, lowest_cell};
    return result;
  }
  RunSweepSetupCollectively(
    [&]
    {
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
                     (std::uint64_t{face.index} << cycle_core_face_index_bits) | face.other_index,
                     face.nodes});
  return result;
}

std::vector<Words>
FindCoreCuts(const detail::GatheredCBCCycleWords& gathered, int ranks)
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
                       static_cast<unsigned int>(words[i + 2] >> cycle_core_face_index_bits),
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

} // namespace

void
CBC_SPDS::BreakCycles(const std::vector<std::shared_ptr<CBC_SPDS>>& orderings,
                      const SPDSFaceNeighborInfoVec& neighbors,
                      std::span<const int> owners)
{
  ProcessCellGraphs(orderings, neighbors, owners, 1, false);
}

std::optional<CBC_SPDS::CyclicOrdering>
CBC_SPDS::FindFirstCyclicOrdering(std::span<const std::shared_ptr<CBC_SPDS>> orderings,
                                  std::span<const int> owners,
                                  std::size_t max_threads)
{
  if (orderings.empty() or mpi_comm.size() == 1)
    return std::nullopt;

  // Each rank must use the same batch size within the MPI count limit.
  // Basis: three words per pair record for ordering and two endpoint cell IDs.
  constexpr std::size_t boundary_pair_words = 3;
  constexpr auto limit =
    static_cast<std::size_t>(std::numeric_limits<int>::max()) / boundary_pair_words;
  std::size_t width = orderings.size();
  RunSweepSetupCollectively(
    [&]
    {
      if (owners.size() != orderings.size())
        throw std::invalid_argument("CBC requires one owner for each sweep ordering.");
      const auto grid = orderings.front() ? orderings.front()->GetGrid() : nullptr;
      for (const auto& ordering : orderings)
      {
        if (not ordering or ordering->AllowCycles() or
            not ordering->GetRemoteCycleFaces().empty() or ordering->GetGrid() != grid)
          throw std::invalid_argument("CBC no-lag validation requires one grid and no cuts.");
        const auto faces = ordering->GetCellFaceOffsets().back();
        if (faces != 0)
          width = std::min(width, limit / faces);
      }
    },
    "CBC");
  mpi_comm.all_reduce(width, mpi::op::min<std::size_t>());
  width = std::max(width, std::size_t{1});
  for (std::size_t first = 0; first < orderings.size();)
  {
    const auto n = std::min(width, orderings.size() - first);
    auto failed = ProcessCellGraphs(orderings.subspan(first, n),
                                    orderings.front()->GetFaceNeighborInfo(),
                                    owners.subspan(first, n),
                                    max_threads,
                                    true);
    if (failed)
    {
      failed->index += first;
      return failed;
    }
    first += n;
  }
  return std::nullopt;
}

std::optional<CBC_SPDS::CyclicOrdering>
CBC_SPDS::ProcessCellGraphs(std::span<const std::shared_ptr<CBC_SPDS>> orderings,
                            const SPDSFaceNeighborInfoVec& neighbors,
                            std::span<const int> owners,
                            std::size_t max_threads,
                            bool check_only)
{
  std::optional<CyclicOrdering> first_cycle;
  if (orderings.empty() or mpi_comm.size() == 1)
    return first_cycle;

  mpi::Communicator comm;
  RunSweepCollectiveSequence([&] { comm = mpi_comm.duplicate(); }, "CBC graph setup");
  const auto comm_size = comm.size();
  try
  {
    RunSweepSetupCollectively(
      [&]
      {
        MessageCount(orderings.size());
        const auto grid = orderings.front() ? orderings.front()->GetGrid() : nullptr;
        for (const auto& ordering : orderings)
          if (not ordering or ordering->GetGrid() != grid or
              &ordering->GetFaceNeighborInfo() != &neighbors)
            throw std::invalid_argument(
              "CBC orderings must share one grid and its face-neighbor cache.");
        if (owners.size() != orderings.size())
          throw std::invalid_argument("CBC requires one owner for each sweep ordering.");
        if (std::ranges::any_of(owners,
                                [comm_size](int owner) { return owner < 0 or owner >= comm_size; }))
          throw std::invalid_argument("A CBC sweep ordering owner is outside the communicator.");
      },
      "CBC",
      comm);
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
          if (not local_cycle)
          {
            inputs.resize(orderings.size());
            return;
          }
          const auto& grid = *orderings.front()->GetGrid();
          local_ids.reserve(grid.GetLocalCellCount());
          for (const auto& cell : grid.GetLocalCells())
            if (not local_ids.emplace(cell->global_id, cell->local_id).second)
              throw std::logic_error("CBC has a repeated local cell ID.");
          inputs =
            BuildOrderings(orderings, component_neighbors, neighbors, max_threads, check_only);
        },
        "CBC",
        comm);
      CheckPeerFaces(comm, inputs, component_neighbors, check_only);
      auto forward = Peel(comm, inputs, {}, local_ids, false, max_threads, check_only);
      first_cycle = forward.first_cycle;
      if (not check_only and
          std::ranges::any_of(forward.unpeeled, [](auto cells) { return cells != 0; }))
      {
        auto reverse = Peel(comm, inputs, forward.unpeeled, local_ids, true, max_threads, false);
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
          const auto gathered = GatherCBCCycleWords(comm, std::move(core), owner);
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
          PendingCuts pending;
          const bool update = not local_cuts.empty();
          RunSweepSetupCollectively(
            [&]
            {
              if (not update)
                return;
              // Basis: two words per cut record for its cell ID and cell-local face index.
              constexpr std::size_t cut_record_words = 2;
              if (local_cuts.size() % cut_record_words != 0)
                throw std::logic_error("CBC received an incomplete cut face key.");
              std::vector<std::uint32_t> face_offsets;
              const auto& cells = orderings[g]->GetCellFaceOffsets();
              for (std::size_t i = 0; i < local_cuts.size(); i += cut_record_words)
              {
                const auto cell = local_ids.at(local_cuts[i]);
                if (local_cuts[i + 1] >= cells[cell + 1] - cells[cell])
                  throw std::logic_error("CBC cut has an invalid face index.");
                face_offsets.push_back(cells[cell] + static_cast<unsigned int>(local_cuts[i + 1]));
              }
              // BuildOrderings excludes earlier cuts, which still belong to the final cut set.
              const auto earlier_cuts = orderings[g]->GetRemoteCycleFaces();
              face_offsets.insert(face_offsets.end(), earlier_cuts.begin(), earlier_cuts.end());
              pending = orderings[g]->StageRemoteCycleFaces(std::move(face_offsets));
            },
            "CBC",
            comm);
          if (update)
            orderings[g]->PublishRemoteCycleFaces(std::move(pending));
        }
      }
    }
  }
  catch (const SweepSetupError&)
  {
    comm.free();
    throw;
  }
  catch (...)
  {
    // An MPI operation may still be active on this communicator.
    comm.abort(EXIT_FAILURE);
    std::terminate();
  }
  comm.free();
  return first_cycle;
}

} // namespace opensn
