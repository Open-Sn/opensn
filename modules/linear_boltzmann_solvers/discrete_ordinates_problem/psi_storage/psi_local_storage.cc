// SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/psi_storage/psi_local_storage.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/psi_storage/cpu_psi_local_storage.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep/angle_aggregation/angle_aggregation.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep/angle_set/angle_set.h"
#include "modules/linear_boltzmann_solvers/lbs_problem/groupset/lbs_groupset.h"
#include "framework/math/quadratures/angular/angular_quadrature.h"
#include "framework/math/spatial_discretization/spatial_discretization.h"
#include "framework/mesh/mesh/mesh.h"
#include "framework/utils/error.h"
#include <algorithm>
#include <cstring>
#include <limits>
#include <map>
#include <numeric>
#include <stdexcept>
#include <string>

namespace opensn
{

void
PsiLocalStorage::Configure(const Mesh& grid,
                           const SpatialDiscretization& discretization,
                           const std::vector<LBSGroupset>& groupsets)
{
  std::vector<GroupsetLayout> layouts;
  layouts.reserve(groupsets.size());
  for (const auto& groupset : groupsets)
  {
    OpenSnLogicalErrorIf(not groupset.angle_agg,
                         "PsiLocalStorage: groupset " + std::to_string(groupset.id) +
                           " has no angle aggregation.");
    auto& layout = layouts.emplace_back();
    layout.num_groups = groupset.GetNumGroups();
    for (const auto& angle_set : *groupset.angle_agg)
      layout.angle_sets.push_back(angle_set->GetAngleIndices());
    OpenSnLogicalErrorIf(
      groupset.quadrature and static_cast<std::size_t>(groupset.quadrature->GetNumAngles()) !=
                                std::accumulate(layout.angle_sets.begin(),
                                                layout.angle_sets.end(),
                                                std::size_t{0},
                                                [](std::size_t n, const auto& angle_set)
                                                { return n + angle_set.size(); }),
      "PsiLocalStorage: the angle sets of groupset " + std::to_string(groupset.id) +
        " do not hold every direction of its quadrature.");
  }
  Configure(grid, discretization, layouts);
}

void
PsiLocalStorage::Configure(const Mesh& grid,
                           const SpatialDiscretization& discretization,
                           const std::vector<GroupsetLayout>& layouts)
{
  // Node offsets by local ID. They must match the discretization's local node numbering, which
  // the nodal order of GetNodalVector follows.
  const auto num_cells = grid.GetLocalCellCount();
  std::vector<std::uint64_t> cell_offsets(num_cells + 1, 0);
  for (const auto& cell : grid.GetLocalCells())
    cell_offsets[cell->local_id + 1] = discretization.GetCellMapping(*cell).GetNumNodes();
  for (std::size_t c = 0; c < num_cells; ++c)
    cell_offsets[c + 1] += cell_offsets[c];
  for (const auto& cell : grid.GetLocalCells())
    OpenSnLogicalErrorIf(discretization.MapDOFLocal(*cell, 0) != cell_offsets[cell->local_id],
                         "PsiLocalStorage: the local nodes of cell " +
                           std::to_string(cell->local_id) + " are not numbered in local-ID order.");

  // Angle offsets, validating that the angle sets of each groupset hold every direction once.
  std::vector<std::vector<std::uint64_t>> angle_offsets(layouts.size());
  std::vector<std::size_t> strides(layouts.size(), 0);
  for (std::size_t gs = 0; gs < layouts.size(); ++gs)
  {
    const auto& layout = layouts[gs];
    std::size_t num_directions = 0;
    for (const auto& angle_set : layout.angle_sets)
      num_directions += angle_set.size();
    constexpr auto max_values = std::numeric_limits<std::size_t>::max() / sizeof(double);
    const auto num_nodes = cell_offsets.back();
    if (layout.num_groups != 0 and num_directions > max_values / layout.num_groups)
      throw std::length_error("PsiLocalStorage: the groupset stride exceeds the allocation limit.");
    strides[gs] = num_directions * layout.num_groups;
    if (strides[gs] != 0 and num_nodes > max_values / strides[gs])
      throw std::length_error("PsiLocalStorage: angular flux exceeds the allocation limit.");
    auto& offsets = angle_offsets[gs];
    offsets.assign(num_directions, std::numeric_limits<std::uint64_t>::max());
    std::uint64_t position = 0;
    for (const auto& angle_set : layout.angle_sets)
      for (const auto direction : angle_set)
      {
        OpenSnLogicalErrorIf(direction >= num_directions or
                               offsets[direction] != std::numeric_limits<std::uint64_t>::max(),
                             "PsiLocalStorage: the angle sets of groupset " + std::to_string(gs) +
                               " do not hold each of their directions exactly once.");
        offsets[direction] = position++ * layout.num_groups;
      }
  }

  // Keep the values of allocated groupsets whose layout changes, in nodal order.
  std::map<std::size_t, std::vector<double>> saved;
  const bool cells_changed = cell_offsets != cell_offsets_;
  for (std::size_t gs = 0; gs < layouts_.size(); ++gs)
  {
    if (not IsAllocated(gs))
      continue;
    if (gs < layouts.size() and not cells_changed and layouts[gs] == layouts_[gs])
      continue;
    if (gs < layouts.size())
      saved[gs] = GetNodalVector(gs);
    Release(gs);
  }

  ResizeGroupsets(layouts.size());
  cell_offsets_ = std::move(cell_offsets);
  num_local_nodes_ = cell_offsets_.back();
  angle_offsets_ = std::move(angle_offsets);
  groupset_strides_ = std::move(strides);
  layouts_ = layouts;
  BuildDerivedMaps();

  for (const auto& [gs, values] : saved)
    if (values.size() == Size(gs))
      SetNodalVector(gs, values);
}

void
PsiLocalStorage::CopyFrom(const PsiLocalStorage& other, std::size_t groupset_id)
{
  if (&other == this)
    return;
  if (not other.IsAllocated(groupset_id))
  {
    Release(groupset_id);
    return;
  }
  OpenSnLogicalErrorIf(other.Size(groupset_id) != Size(groupset_id) or
                         other.layouts_.at(groupset_id) != layouts_.at(groupset_id) or
                         other.cell_offsets_ != cell_offsets_,
                       "PsiLocalStorage: the storages to copy between have different layouts.");
  Allocate(groupset_id);
  if (HasSameLayoutAs(other))
  {
    const auto size = Size(groupset_id);
    if (size > 0)
      std::memcpy(
        HostDataForOverwrite(groupset_id), other.HostData(groupset_id), size * sizeof(double));
    HostValuesChanged(groupset_id);
  }
  else
    SetNodalVector(groupset_id, other.GetNodalVector(groupset_id));
}

bool
PsiLocalStorage::HasSameUnknownsAs(const PsiLocalStorage& other) const
{
  if (cell_offsets_ != other.cell_offsets_ or layouts_.size() != other.layouts_.size())
    return false;
  for (std::size_t gs = 0; gs < layouts_.size(); ++gs)
    if (IsAllocated(gs) != other.IsAllocated(gs) or
        layouts_[gs].num_groups != other.layouts_[gs].num_groups or
        angle_offsets_[gs].size() != other.angle_offsets_[gs].size())
      return false;
  return true;
}

void
PsiLocalStorage::FormBDF2StartingState(PsiLocalStorage& history,
                                       std::size_t groupset_id,
                                       double weight)
{
  if (not IsAllocated(groupset_id) or Size(groupset_id) == 0)
    return;
  OpenSnInvalidArgumentIf(&history == this or not HasSameUnknownsAs(history),
                          "BDF2 history of groupset " + std::to_string(groupset_id) +
                            " must be a separate store with the same unknowns.");
  if (FormBDF2StartingStateOnDevice(history, groupset_id, weight))
    return;

  const auto num_groups = layouts_[groupset_id].num_groups;
  const auto num_directions = angle_offsets_[groupset_id].size();
  double* current_values = HostData(groupset_id);
  double* history_values = history.HostData(groupset_id);
  for (std::uint32_t c = 0; c + 1 < cell_offsets_.size(); ++c)
    for (std::uint32_t i = 0; i < GetCellNumNodes(c); ++i)
      for (std::uint32_t d = 0; d < num_directions; ++d)
        for (unsigned int g = 0; g < num_groups; ++g)
        {
          auto& current = current_values[Index(c, d, groupset_id, g, i)];
          auto& previous = history_values[history.Index(c, d, groupset_id, g, i)];
          const double former = current;
          if (weight != 0.0)
            current = (1.0 + weight) * former - weight * previous;
          previous = former;
        }
  if (weight != 0.0)
    HostValuesChanged(groupset_id);
  history.HostValuesChanged(groupset_id);
}

std::vector<double>
PsiLocalStorage::GetNodalVector(std::size_t groupset_id) const
{
  if (not IsAllocated(groupset_id))
    return {};
  const auto& layout = layouts_.at(groupset_id);
  const auto num_groups = layout.num_groups;
  const auto num_directions = angle_offsets_[groupset_id].size();
  const double* data = HostData(groupset_id);
  std::vector<double> values(Size(groupset_id));
  std::size_t n = 0;
  for (std::uint32_t c = 0; c + 1 < cell_offsets_.size(); ++c)
    for (std::uint32_t i = 0; i < GetCellNumNodes(c); ++i)
      for (std::uint32_t d = 0; d < num_directions; ++d)
        for (unsigned int g = 0; g < num_groups; ++g)
          values[n++] = data[Index(c, d, groupset_id, g, i)];
  return values;
}

void
PsiLocalStorage::SetNodalVector(std::size_t groupset_id, const std::vector<double>& values)
{
  // An empty vector releases the groupset, unless the groupset holds no values on this rank.
  if (values.empty() and Size(groupset_id) != 0)
  {
    Release(groupset_id);
    return;
  }
  OpenSnInvalidArgumentIf(values.size() != Size(groupset_id),
                          "PsiLocalStorage: groupset " + std::to_string(groupset_id) + " holds " +
                            std::to_string(Size(groupset_id)) + " angular-flux values, not " +
                            std::to_string(values.size()) + ".");
  Allocate(groupset_id);
  const auto& layout = layouts_.at(groupset_id);
  const auto num_groups = layout.num_groups;
  const auto num_directions = angle_offsets_[groupset_id].size();
  double* data = HostDataForOverwrite(groupset_id);
  std::size_t n = 0;
  for (std::uint32_t c = 0; c + 1 < cell_offsets_.size(); ++c)
    for (std::uint32_t i = 0; i < GetCellNumNodes(c); ++i)
      for (std::uint32_t d = 0; d < num_directions; ++d)
        for (unsigned int g = 0; g < num_groups; ++g)
          data[Index(c, d, groupset_id, g, i)] = values[n++];
  HostValuesChanged(groupset_id);
}

bool
PsiLocalStorage::HasSameLayoutAs(const PsiLocalStorage& other) const
{
  return false;
}

#ifndef __OPENSN_WITH_GPU__
std::unique_ptr<PsiLocalStorage>
MakePsiLocalStorage(bool use_gpus)
{
  OpenSnLogicalErrorIf(use_gpus,
                       "GPU angular-flux storage requires OpenSn built with a GPU backend.");
  return std::make_unique<CpuPsiLocalStorage>();
}
#endif

} // namespace opensn
