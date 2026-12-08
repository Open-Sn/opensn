// SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep/sweep_runtime_builder.h"

#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep/fluds/aahd_fluds_common_data.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep/fluds/cbcd_fluds_common_data.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep/fluds/cbc_fluds_common_data.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep/fluds/cbcd_face_slot_plan.h"
#include "framework/math/spatial_discretization/spatial_discretization.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep/sweep_parallel_for.h"
#include "framework/logging/log.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep/spds/cbc.h"
#include <algorithm>
#include <boost/container_hash/hash.hpp>
#include <unordered_map>

namespace opensn::detail
{

namespace
{

template <typename T>
void
BuildGPUFludsCommonData(SweepRuntime& runtime,
                        const SpatialDiscretization& discretization,
                        const std::vector<CellFaceNodalMapping>& grid_nodal_mappings,
                        std::size_t max_threads)
{
  struct WorkItem
  {
    std::shared_ptr<AngularQuadrature> quadrature;
    std::shared_ptr<SPDS> spds;
  };
  std::vector<WorkItem> work;
  for (const auto& quadrature : runtime.quadrature_order)
  {
    const auto& spds_list = runtime.quadrature_spds_map.at(quadrature);
    for (const auto& spds : spds_list)
      work.push_back({quadrature, spds});
  }
  if (work.empty())
    return;

  const auto nthreads = SetupThreadCount(max_threads, work.size());
  log.Log() << "FLUDS construction: " << work.size() << " angles (" << nthreads << " thread(s))";
  std::vector<std::unique_ptr<T>> result(work.size());
  const auto construct = [&](std::size_t i)
  { result[i] = std::make_unique<T>(*work[i].spds, grid_nodal_mappings, discretization); };
  ParallelFor(work.size(), nthreads, construct);
  for (std::size_t i = 0; i < work.size(); ++i)
    runtime.quadrature_fluds_commondata_map[work[i].quadrature].push_back(std::move(result[i]));
  log.Log() << "FLUDS construction done";
}

} // namespace

void
BuildAAHGPUFludsCommonData(SweepRuntime& runtime,
                           const SpatialDiscretization& discretization,
                           const std::vector<CellFaceNodalMapping>& grid_nodal_mappings,
                           std::size_t num_setup_threads)
{
  BuildGPUFludsCommonData<AAHD_FLUDSCommonData>(
    runtime, discretization, grid_nodal_mappings, num_setup_threads);
}

void
BuildCBCGPUFludsCommonData(SweepRuntime& runtime,
                           const SpatialDiscretization& discretization,
                           const std::vector<CellFaceNodalMapping>& grid_nodal_mappings,
                           const SPDSFaceNeighborInfoVec& neighbors,
                           std::size_t num_setup_threads)
{
  ValidateCBCDFaceSlotTopology(*discretization.GetGrid(), grid_nodal_mappings, neighbors);

  struct WorkItem
  {
    std::shared_ptr<AngularQuadrature> quadrature;
    std::shared_ptr<SPDS> spds;
  };
  std::vector<WorkItem> work;
  for (const auto& quadrature : runtime.quadrature_order)
    for (const auto& spds : runtime.quadrature_spds_map.at(quadrature))
      work.push_back({quadrature, spds});
  if (work.empty())
    return;

  std::vector<std::unique_ptr<CBCD_FLUDSCommonData>> result(work.size());
  std::vector<std::size_t> owners;
  std::vector<std::size_t> representative;
  {
    // The grid and nodal mappings are common to this runtime. Orderings with identical
    // face orientations, local task order and cycle cuts produce the same node and bank indices.
    // Compare the complete orientation sequences for entries with the same hash.
    std::unordered_multimap<std::size_t, std::size_t> by_faces;
    representative.resize(work.size());
    for (std::size_t i = 0; i < work.size(); ++i)
    {
      const auto& graph = dynamic_cast<const CBC_SPDS&>(*work[i].spds);
      representative[i] = i;
      const auto faces = graph.GetCellFaceOrientations().GetAll();
      const auto key = boost::hash_range(faces.begin(), faces.end());
      const auto [first, last] = by_faces.equal_range(key);
      const auto match = std::find_if(
        first,
        last,
        [&](const auto& entry)
        {
          const auto& other = dynamic_cast<const CBC_SPDS&>(*work[entry.second].spds);
          return std::ranges::equal(faces, other.GetCellFaceOrientations().GetAll()) and
                 graph.GetLocalSubgrid() == other.GetLocalSubgrid() and
                 graph.GetLocalSweepFAS() == other.GetLocalSweepFAS() and
                 std::ranges::equal(graph.GetRemoteCycleFaces(), other.GetRemoteCycleFaces());
        });
      if (match != last)
      {
        representative[i] = match->second;
        continue;
      }
      by_faces.emplace(key, i);
      owners.push_back(i);
    }
  }
  // Build each ordering with its opposite ordering on one thread. The second ordering can use
  // the local slots of the first. The pairs do not depend on the thread count.
  std::vector<const CBC_SPDS*> orderings;
  orderings.reserve(owners.size());
  for (const auto i : owners)
    orderings.push_back(&dynamic_cast<const CBC_SPDS&>(*work[i].spds));
  const auto leaders = CBC_FLUDSCommonData::FindReversedOrderings(orderings);
  std::vector<std::vector<std::size_t>> groups;
  std::vector<std::size_t> group_of(owners.size());
  for (std::size_t j = 0; j < owners.size(); ++j)
  {
    if (leaders[j] == j)
    {
      group_of[j] = groups.size();
      groups.emplace_back();
    }
    groups[group_of[leaders[j]]].push_back(owners[j]);
  }
  const auto nthreads = SetupThreadCount(num_setup_threads, groups.size());
  log.Log() << "FLUDS construction: " << work.size() << " angles (" << nthreads << " thread(s))";
  ParallelFor(groups.size(),
              nthreads,
              [&](std::size_t g)
              {
                CBCD_FLUDSCommonData::LocalFaceSlots local_slots;
                for (const auto i : groups[g])
                  result[i] = std::make_unique<CBCD_FLUDSCommonData>(
                    *work[i].spds, grid_nodal_mappings, discretization, neighbors, &local_slots);
              });
  for (std::size_t i = 0; i < work.size(); ++i)
    if (representative[i] != i)
      result[i] = std::make_unique<CBCD_FLUDSCommonData>(
        *work[i].spds, grid_nodal_mappings, *result[representative[i]]);
  for (std::size_t i = 0; i < work.size(); ++i)
    runtime.quadrature_fluds_commondata_map[work[i].quadrature].push_back(std::move(result[i]));
  log.Log() << "FLUDS construction done";
}

} // namespace opensn::detail
