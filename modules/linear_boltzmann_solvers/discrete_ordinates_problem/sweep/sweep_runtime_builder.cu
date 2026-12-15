// SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep/sweep_runtime_builder.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep/cbc_sweep_orderings.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep/fluds/aahd_fluds_common_data.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep/fluds/cbcd_fluds_common_data.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep/fluds/cbc_fluds_common_data.h"
#include "framework/math/spatial_discretization/spatial_discretization.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep/sweep_parallel_for.h"
#include "framework/logging/log.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep/spds/cbc.h"
#include <algorithm>
#include <unordered_map>

namespace opensn::detail
{

void
BuildAAHGPUFludsCommonData(SweepRuntime& runtime,
                           const SpatialDiscretization& discretization,
                           const std::vector<CellFaceNodalMapping>& grid_nodal_mappings,
                           std::size_t num_setup_threads)
{
  const auto work = CollectFludsWork(runtime);
  if (work.empty())
    return;

  const auto nthreads = SetupThreadCount(num_setup_threads, work.size());
  log.Log() << "FLUDS construction: " << work.size() << " angles (" << nthreads << " thread(s))";
  // Every sweep ordering numbers the face nodes of the same mesh alike.
  const auto layout =
    std::make_shared<const AAHD_FaceNodeLayout>(*work.front().spds->GetGrid(), discretization);
  std::vector<std::unique_ptr<AAHD_FLUDSCommonData>> result(work.size());
  ParallelFor(work.size(),
              nthreads,
              [&](std::size_t i)
              {
                result[i] = std::make_unique<AAHD_FLUDSCommonData>(
                  *work[i].spds, grid_nodal_mappings, discretization, layout);
              });
  for (std::size_t i = 0; i < work.size(); ++i)
    runtime.quadrature_fluds_commondata_map[work[i].quadrature].push_back(std::move(result[i]));
  log.Log() << "FLUDS construction done";
}

void
BuildCBCGPUFludsCommonData(SweepRuntime& runtime,
                           const SpatialDiscretization& discretization,
                           const std::vector<CellFaceNodalMapping>& grid_nodal_mappings,
                           const SPDSFaceNeighborInfoVec& neighbors,
                           std::size_t num_setup_threads)
{
  const auto work = CollectFludsWork(runtime);
  if (work.empty())
    return;

  std::vector<std::unique_ptr<CBCD_FLUDSCommonData>> result(work.size());
  std::vector<std::size_t> owners;
  std::vector<std::size_t> representative;
  {
    // Slot reuse requires matching face orientations, local task order and cycle cuts.
    std::unordered_multimap<std::size_t, std::size_t> by_faces;
    representative.resize(work.size());
    for (std::size_t i = 0; i < work.size(); ++i)
    {
      const auto& graph = dynamic_cast<const CBC_SPDS&>(*work[i].spds);
      representative[i] = i;
      const auto faces = graph.GetCellFaceOrientations().GetAll();
      const auto key = graph.GetOrientationHash();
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
  // Build opposite orderings on the same thread to reuse the first ordering's local slots.
  std::vector<const CBC_SPDS*> orderings;
  orderings.reserve(owners.size());
  for (const auto i : owners)
    orderings.push_back(&dynamic_cast<const CBC_SPDS&>(*work[i].spds));
  const auto mesh_layout = std::make_shared<const CBCD_FaceNodeLayout>(
    *orderings.front(), grid_nodal_mappings, discretization);
  const auto leaders = detail::FindCBCReversedOrderings(orderings);
  const auto groups = GroupByRepresentative(leaders);
  const auto nthreads = SetupThreadCount(num_setup_threads, groups.size());
  log.Log() << "FLUDS construction: " << work.size() << " angles (" << nthreads << " thread(s))";
  ParallelFor(
    groups.size(),
    nthreads,
    [&](std::size_t g)
    {
      CBCD_FLUDSCommonData::LocalFaceSlots local_slots;
      for (const auto j : groups[g])
      {
        const auto i = owners[j];
        result[i] = std::make_unique<CBCD_FLUDSCommonData>(
          *work[i].spds, grid_nodal_mappings, discretization, neighbors, &local_slots, mesh_layout);
      }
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
