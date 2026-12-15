// SPDX-FileCopyrightText: 2024 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep/fluds/cbc_lagged_layout.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep/fluds/fluds_common_data.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep/spds/cbc.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep/layout_hash.h"
#include "framework/mesh/mesh/mesh.h"
#include <algorithm>
#include <limits>
#include <stdexcept>
#include <tuple>
#include <unordered_map>
#include <utility>

namespace opensn::detail
{

namespace
{

void
AddNodes(std::size_t& count, const std::size_t nodes)
{
  if (nodes > std::numeric_limits<std::size_t>::max() - count)
    throw std::length_error("CBC lagged layout exceeds the node count limit.");
  count += nodes;
}

void
SetPeerOffsets(std::vector<CBCLaggedFace>& faces, std::vector<CBCLaggedPeer>& peers)
{
  std::ranges::sort(faces,
                    {},
                    [](const auto& face)
                    { return std::tie(face.peer, face.consumer, face.consumer_face); });
  for (auto& face : faces)
  {
    if (peers.empty() or peers.back().rank != face.peer)
      peers.push_back({face.peer, 0});
    face.peer_index = peers.size() - 1;
    face.node_offset = peers.back().nodes;
    AddNodes(peers.back().nodes, face.nodes);
  }
}

} // namespace

CBCLaggedLayout
BuildCBCLaggedLayout(const CBC_SPDS& spds, const FLUDSCommonData& common)
{
  CBCLaggedLayout layout;
  if (spds.GetLocalSweepFAS().empty() and spds.GetRemoteCycleFaces().empty())
    return layout;
  const auto& grid = *spds.GetGrid();
  const auto& orientations = spds.GetCellFaceOrientations();
  const auto& face_neighbors = spds.GetFaceNeighborInfo();
  for (const auto& cell : grid.GetLocalCells())
  {
    for (unsigned int f = 0; f < cell->faces.size(); ++f)
    {
      const auto& face = cell->faces[f];
      const auto& neighbor_info = face_neighbors[cell->local_id][f];
      const auto orientation = orientations[cell->local_id][f];
      if (not neighbor_info.has_neighbor or orientation == FaceOrientation::PARALLEL)
        continue;
      const bool outgoing = orientation == FaceOrientation::OUTGOING;
      const bool local = neighbor_info.neighbor_local;
      if (local)
      {
        if (outgoing or
            not spds.IsDelayedLocalDependency(neighbor_info.neighbor_local_id, cell->local_id))
          continue;
      }
      else if (not spds.IsDelayedRemoteFace(cell->local_id, f))
        continue;
      const auto& neighbor = grid.GetGlobalCell(face.neighbor_id);

      const auto& mapping = common.GetFaceNodalMapping(cell->local_id, f);
      if (mapping.associated_face_ < 0 or
          static_cast<std::size_t>(mapping.associated_face_) >= neighbor.faces.size())
        throw std::logic_error("CBC lagged face has an invalid neighbor face.");
      const auto other_face = static_cast<unsigned int>(mapping.associated_face_);
      const auto& other_vertices = neighbor.faces[other_face].vertex_ids;
      const auto nodes = mapping.face_node_mapping_.size();
      if (nodes == 0 or nodes != other_vertices.size() or nodes != face.vertex_ids.size())
        throw std::logic_error("CBC lagged face node counts differ.");
      for (std::size_t n = 0; n < nodes; ++n)
      {
        const auto mapped = mapping.face_node_mapping_[n];
        const auto node = static_cast<std::size_t>(mapped);
        if (mapped < 0 or node >= nodes or other_vertices[node] != face.vertex_ids[n])
          throw std::logic_error("CBC lagged face vertex IDs differ.");
      }
      auto& bank = local ? layout.local : outgoing ? layout.outgoing : layout.incoming;
      bank.push_back({outgoing ? cell->global_id : neighbor.global_id,
                      outgoing ? neighbor.global_id : cell->global_id,
                      outgoing ? f : other_face,
                      outgoing ? other_face : f,
                      static_cast<std::uint32_t>(cell->local_id),
                      f,
                      neighbor.partition_id,
                      nodes});
    }
  }
  std::ranges::sort(
    layout.local, {}, [](const auto& face) { return std::tie(face.consumer, face.consumer_face); });
  for (auto& face : layout.local)
  {
    face.node_offset = layout.local_nodes;
    AddNodes(layout.local_nodes, face.nodes);
  }
  SetPeerOffsets(layout.incoming, layout.sources);
  SetPeerOffsets(layout.outgoing, layout.destinations);
  return layout;
}

std::uint64_t
HashCBCLaggedLayout(const CBC_SPDS& spds,
                    const CBCLaggedLayout& layout,
                    const std::size_t angles,
                    const std::size_t groups)
{
  LayoutHash hash;
  hash.Add(1); // CBC layout version.
  hash.Add(angles);
  hash.Add(groups);
  const auto& grid = *spds.GetGrid();
  std::size_t logical_offset = 0;
  const auto AddFaces = [&](const std::vector<CBCLaggedFace>& faces, bool local)
  {
    hash.Add(faces.size());
    for (const auto& face : faces)
    {
      hash.Add(face.producer);
      hash.Add(face.producer_face);
      hash.Add(face.consumer);
      hash.Add(face.consumer_face);
      hash.Add(face.nodes);
      const auto& cell = grid.GetGlobalCell(local ? face.producer : face.consumer);
      const auto& vertices = cell.faces[local ? face.producer_face : face.consumer_face].vertex_ids;
      for (const auto vertex : vertices)
      {
        hash.Add(vertex);
        hash.Add(logical_offset);
        logical_offset += angles * groups;
      }
    }
  };
  AddFaces(layout.local, true);
  AddFaces(layout.incoming, false);
  return hash.Get();
}

std::vector<std::size_t>
FindCBCReversedOrderings(std::span<const CBC_SPDS* const> orderings)
{
  std::vector<std::size_t> leaders(orderings.size());
  std::unordered_multimap<std::size_t, std::size_t> by_orientations;
  for (std::size_t i = 0; i < orderings.size(); ++i)
  {
    leaders[i] = i;
    const auto faces = orderings[i]->GetCellFaceOrientations().GetAll();
    const auto [first, last] =
      by_orientations.equal_range(orderings[i]->GetReverseOrientationHash());
    const auto match = std::find_if(
      first,
      last,
      [&](const auto& entry)
      {
        const auto other = orderings[entry.second];
        return other->GetGrid() == orderings[i]->GetGrid() and
               std::ranges::equal(
                 faces, other->GetCellFaceOrientations().GetAll(), {}, CBC_SPDS::ReverseFace);
      });
    if (match != last)
      leaders[i] = match->second;
    else
      by_orientations.emplace(orderings[i]->GetOrientationHash(), i);
  }
  return leaders;
}

} // namespace opensn::detail
