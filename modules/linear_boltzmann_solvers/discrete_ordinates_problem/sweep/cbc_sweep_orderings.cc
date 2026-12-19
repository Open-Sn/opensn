// SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep/cbc_sweep_orderings.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep/sweep_parallel_for.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep/sweep_setup_error.h"
#include "framework/mesh/mesh/mesh.h"
#include <boost/container_hash/hash.hpp>
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <limits>
#include <numeric>
#include <stdexcept>
#include <utility>
#include <vector>

namespace opensn::detail
{

namespace
{

template <typename Predicate>
bool
AllSweepNormals(const Mesh& mesh, const SPDSFaceNeighborInfoVec& neighbors, const Predicate& check)
{
  for (const auto& cell : mesh.GetLocalCells())
    for (std::size_t f = 0; f < cell->faces.size(); ++f)
    {
      const auto& face = cell->faces[f];
      if (not check(face.normal))
        return false;
      const auto& neighbor = neighbors[cell->local_id][f];
      if (neighbor.has_neighbor and not neighbor.owns_face and not neighbor.neighbor_local)
      {
        const auto& other = mesh.GetGlobalCell(face.neighbor_id).faces[neighbor.neighbor_adj_face];
        if (not check(other.normal))
          return false;
      }
    }
  return true;
}

} // namespace

UniqueSOGroupings
GroupByRepresentative(std::span<const std::size_t> representatives)
{
  UniqueSOGroupings groups;
  std::vector<std::size_t> group_of(representatives.size());
  for (std::size_t i = 0; i < representatives.size(); ++i)
  {
    if (representatives[i] == i)
    {
      group_of[i] = groups.size();
      groups.emplace_back();
    }
    groups[group_of[representatives[i]]].push_back(i);
  }
  return groups;
}

UniqueSOGroupings
GroupCBCDirectionsByFaceOrientations(const Mesh& mesh,
                                     const SPDSFaceNeighborInfoVec& neighbors,
                                     std::span<const Vector3> directions,
                                     std::size_t num_setup_threads)
{
  if (directions.empty())
    return {};

  std::array<const Vector3*, 6> axis_normals{};
  bool only_axis_normals = false;
  const auto CheckNormals = [&](const auto& check)
  {
    if (only_axis_normals)
      return std::ranges::all_of(
        axis_normals, [&](const Vector3* normal) { return normal == nullptr or check(*normal); });
    return AllSweepNormals(mesh, neighbors, check);
  };
  const auto ForEachDirection = [&](std::size_t count, const auto& apply)
  {
    const auto workers = SetupThreadCount(num_setup_threads, count);
    if (only_axis_normals or workers == 1)
      for (std::size_t i = 0; i < count; ++i)
        apply(i);
    else
      ParallelFor(count, workers, apply);
  };

  std::vector<std::uint64_t> hashes;
  std::vector<std::size_t> pending, representatives;
  std::vector<int> mismatches;
  RunSweepSetupCollectively(
    [&]
    {
      if (std::cmp_greater(directions.size(), std::numeric_limits<int>::max()))
        throw std::length_error("The CBC direction count exceeds the MPI count limit.");
      hashes.resize(directions.size());
      pending.resize(directions.size());
      representatives.resize(directions.size());
      mismatches.resize(directions.size());
      only_axis_normals =
        AllSweepNormals(mesh,
                        neighbors,
                        [&](const Vector3& normal)
                        {
                          const std::array components{normal.x, normal.y, normal.z};
                          const auto Nonzero = [](double value) { return value != 0.0; };
                          const auto* const axis = std::ranges::find_if(components, Nonzero);
                          if (axis == components.end() or std::abs(*axis) != 1.0 or
                              std::any_of(axis + 1, components.end(), Nonzero))
                            return false;
                          axis_normals[2 * (axis - components.begin()) + (*axis > 0.0)] = &normal;
                          return true;
                        });
      ForEachDirection(directions.size(),
                       [&](std::size_t direction)
                       {
                         std::size_t hash = 0;
                         CheckNormals(
                           [&](const Vector3& normal)
                           {
                             boost::hash_combine(
                               hash, ClassifyFaceOrientation(directions[direction].Dot(normal)));
                             return true;
                           });
                         hashes[direction] = hash;
                       });
    },
    "CBC");

  const auto count = static_cast<int>(directions.size());
  mpi_comm.all_reduce(count, hashes.data(), mpi::op::sum<std::uint64_t>());
  std::iota(pending.begin(), pending.end(), std::size_t{0});
  std::ranges::sort(pending, {}, [&](std::size_t d) { return std::pair{hashes[d], d}; });

  // A hash match still requires equal orientations on every rank.
  while (not pending.empty())
  {
    auto representative = pending.front();
    bool needs_comparison = false;
    for (const auto direction : pending)
    {
      if (hashes[direction] != hashes[representative])
        representative = direction;
      representatives[direction] = representative;
      needs_comparison |= direction != representative;
    }
    if (not needs_comparison)
      break;
    RunSweepSetupCollectively(
      [&]
      {
        ForEachDirection(pending.size(),
                         [&](std::size_t i)
                         {
                           const auto direction = pending[i];
                           const auto reference = representatives[direction];
                           mismatches[direction] =
                             direction != reference and
                             not CheckNormals(
                               [&](const Vector3& normal)
                               {
                                 return ClassifyFaceOrientation(
                                          directions[direction].Dot(normal)) ==
                                        ClassifyFaceOrientation(directions[reference].Dot(normal));
                               });
                         });
      },
      "CBC");
    mpi_comm.all_reduce(count, mismatches.data(), mpi::op::max<int>());
    std::erase_if(pending, [&](std::size_t direction) { return mismatches[direction] == 0; });
  }

  UniqueSOGroupings groupings;
  RunSweepSetupCollectively([&] { groupings = GroupByRepresentative(representatives); }, "CBC");
  return groupings;
}

} // namespace opensn::detail
