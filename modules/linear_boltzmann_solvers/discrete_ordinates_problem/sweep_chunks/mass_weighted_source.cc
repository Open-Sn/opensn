// SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep_chunks/mass_weighted_source.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep/sweep_parallel_for.h"
#include "modules/linear_boltzmann_solvers/lbs_problem/lbs_view.h"
#include "framework/math/spatial_discretization/finite_element/unit_cell_matrices.h"
#include "framework/utils/error.h"
#include <algorithm>

namespace opensn
{

void
ComputeMassWeightedSource(const std::vector<UnitCellMatrices>& unit_cell_matrices,
                          const std::vector<CellLBSView>& cell_transport_views,
                          std::span<const double> source_moments,
                          const unsigned int num_moments,
                          const unsigned int first_group,
                          const std::size_t num_groups,
                          std::span<double> weighted_source,
                          const std::size_t num_threads)
{
  const std::size_t num_cells = cell_transport_views.size();
  OpenSnLogicalErrorIf(unit_cell_matrices.size() != num_cells,
                       "The unit cell matrices and the transport views differ in size.");
  const std::size_t node_stride = std::size_t{num_moments} * num_groups;
  OpenSnLogicalErrorIf(node_stride == 0, "The groupset has no moments or no groups.");

  const auto threads = SetupThreadCount(num_threads, num_cells);
  std::size_t num_values = 0;
  double products = 0.0;
  for (const auto& view : cell_transport_views)
  {
    const auto nodes = static_cast<std::size_t>(view.GetNumNodes());
    num_values =
      std::max(num_values, (static_cast<std::size_t>(view.GetFirstNode()) + nodes) * node_stride);
    if (threads > 1)
      products += static_cast<double>(nodes) * static_cast<double>(nodes);
  }
  OpenSnLogicalErrorIf(weighted_source.size() < num_values,
                       "The mass-weighted source storage is too small for the local nodes.");

  const auto ComputeCells = [&](const std::size_t first_cell, const std::size_t last_cell)
  {
    for (std::size_t c = first_cell; c < last_cell; ++c)
    {
      const auto& view = cell_transport_views[c];
      const auto& mass = unit_cell_matrices[c].intV_shapeI_shapeJ;
      const auto num_nodes = static_cast<std::size_t>(view.GetNumNodes());
      double* cell_values =
        weighted_source.data() + static_cast<std::size_t>(view.GetFirstNode()) * node_stride;
      for (std::size_t i = 0; i < num_nodes; ++i)
        for (unsigned int m = 0; m < num_moments; ++m)
        {
          double* __restrict values = cell_values + i * node_stride + m * num_groups;
          std::fill_n(values, num_groups, 0.0);
          for (std::size_t j = 0; j < num_nodes; ++j)
          {
            const double weight = mass(i, j);
            const double* __restrict source = &source_moments[view.MapBlockDOF(j, m, first_group)];
            for (std::size_t g = 0; g < num_groups; ++g)
              values[g] += weight * source[g];
          }
        }
    }
  };

  constexpr double min_products_per_thread = 262144.0;
  if (threads <= 1 or products * static_cast<double>(node_stride) <
                        min_products_per_thread * static_cast<double>(threads))
  {
    ComputeCells(0, num_cells);
    return;
  }
  ParallelFor(threads,
              threads,
              [&](const std::size_t t)
              { ComputeCells(t * num_cells / threads, (t + 1) * num_cells / threads); });
}

std::span<double>
MassWeightedSourceStorage::Acquire(const void* holder, const std::size_t size)
{
  OpenSnLogicalErrorIf(holder == nullptr, "A holder is required.");
  OpenSnLogicalErrorIf(holder_ != nullptr and holder_ != holder,
                       "Two sweeps use the mass-weighted source storage at the same time.");
  if (values_.size() < size)
    values_.resize(size);
  holder_ = holder;
  return {values_.data(), size};
}

void
MassWeightedSourceStorage::Release(const void* holder)
{
  if (holder_ == holder)
    holder_ = nullptr;
}

void
MassWeightedSourceStorage::Free()
{
  OpenSnLogicalErrorIf(holder_ != nullptr, "A sweep uses the mass-weighted source storage.");
  SimdVector<double>().swap(values_);
}

} // namespace opensn
