// SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep/sweep_runtime_builder.h"

#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep/fluds/aahd_fluds_common_data.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep/fluds/cbcd_fluds_common_data.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep/sweep_parallel_for.h"
#include "framework/logging/log.h"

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
  // Every sweep ordering numbers the face nodes of the same mesh alike.
  const auto layout =
    std::make_shared<const AAHD_FaceNodeLayout>(*work.front().spds->GetGrid(), discretization);
  std::vector<std::unique_ptr<T>> result(work.size());
  ParallelFor(work.size(),
              nthreads,
              [&](std::size_t i)
              {
                result[i] =
                  std::make_unique<T>(*work[i].spds, grid_nodal_mappings, discretization, layout);
              });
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
                           const std::vector<CellFaceNodalMapping>& grid_nodal_mappings)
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

  constexpr size_t nthreads = 1;
  log.Log() << "FLUDS construction: " << work.size() << " angles (" << nthreads << " threads(s))";
  std::vector<std::unique_ptr<CBCD_FLUDSCommonData>> result(work.size());
  for (size_t i = 0; i < work.size(); ++i)
    result[i] =
      std::make_unique<CBCD_FLUDSCommonData>(*work[i].spds, grid_nodal_mappings, discretization);
  for (size_t i = 0; i < work.size(); ++i)
    runtime.quadrature_fluds_commondata_map[work[i].quadrature].push_back(std::move(result[i]));
  log.Log() << "FLUDS construction done";
}

} // namespace opensn::detail
