// SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/acceleration/coarse_mesh_prolongation.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/acceleration/coarse_mesh.h"
#include "framework/mesh/mesh/mesh.h"
#include "framework/mpi/mpi_utils.h"
#include "framework/runtime.h"
#include "framework/utils/error.h"
#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <set>
#include <stdexcept>
#include <utility>

namespace opensn
{
namespace
{

std::vector<int>
Displacements(const std::vector<int>& counts)
{
  std::vector<int> displacements(counts.size(), 0);
  for (std::size_t i = 1; i < counts.size(); ++i)
    displacements[i] = displacements[i - 1] + counts[i - 1];
  return displacements;
}

double
Component(const Vector3& v, const int axis)
{
  return axis == 0 ? v.x : (axis == 1 ? v.y : v.z);
}

/// Bounding box that contains no point, {max, max, max, -max, -max, -max}.
std::array<double, 6>
EmptyBox()
{
  const double max = std::numeric_limits<double>::max();
  return {max, max, max, -max, -max, -max};
}

/**
 * Gathers variable-length vectors from all ranks. Collective. Every rank gathers every size at
 * full width, so all ranks reject together a total that MPI's int counts and displacements cannot
 * describe.
 */
template <typename T>
std::vector<T>
AllGatherVector(const std::vector<T>& local)
{
  std::vector<std::uint64_t> sizes;
  opensn::mpi_comm.all_gather(static_cast<std::uint64_t>(local.size()), sizes);
  const auto limit = static_cast<std::uint64_t>(std::numeric_limits<int>::max());
  std::vector<int> counts;
  counts.reserve(sizes.size());
  std::uint64_t total = 0;
  for (const auto size : sizes)
  {
    // The total bounds every displacement and the size of the gathered vector.
    OpenSnInvalidArgumentIf(size > limit - total,
                            "Coarse prolongation: gathered data exceeds the MPI count limit.");
    total += size;
    counts.push_back(static_cast<int>(size));
  }
  std::vector<T> global;
  opensn::mpi_comm.all_gather(local, global, counts, Displacements(counts));
  return global;
}

} // namespace

std::vector<std::array<double, 6>>
ComputeCoarseCellBoxes(const Mesh& grid, const CoarseMesh& coarse_mesh)
{
  // The fine cells of a coarse cell can be on several ranks, so each rank sends the box of its fine
  // cells in each coarse cell to the coarse cell's owner. One box per coarse cell, rather than one
  // per fine cell, bounds the exchange by the number of coarse cells.
  std::map<std::uint64_t, std::pair<int, std::array<double, 6>>> fragment_boxes;
  for (const auto& membership : coarse_mesh.LocalFineCellMemberships())
  {
    auto& box =
      fragment_boxes
        .try_emplace(membership.coarse_cell_id, membership.coarse_cell_partition_id, EmptyBox())
        .first->second.second;
    const auto& cell = grid.GetGlobalCell(membership.fine_cell_id);
    for (const auto vid : cell.vertex_ids)
    {
      const auto& v = grid.GlobalVertex(vid);
      for (int a = 0; a < 3; ++a)
      {
        box[a] = std::min(box[a], Component(v, a));
        box[3 + a] = std::max(box[3 + a], Component(v, a));
      }
    }
  }
  std::map<int, std::vector<std::uint64_t>> pid_keys;
  std::map<int, std::vector<double>> pid_boxes;
  for (const auto& [coarse_id, fragment] : fragment_boxes)
  {
    const auto& [owner, box] = fragment;
    pid_keys[owner].push_back(coarse_id);
    auto& boxes = pid_boxes[owner];
    boxes.insert(boxes.end(), box.begin(), box.end());
  }
  const auto received_keys = MapAllToAll(pid_keys);
  const auto received_boxes = MapAllToAll(pid_boxes);
  std::vector<std::array<double, 6>> local_boxes(coarse_mesh.NumLocalCells(), EmptyBox());
  for (const auto& [pid, keys] : received_keys)
  {
    const auto& boxes = received_boxes.at(pid);
    OpenSnLogicalErrorIf(boxes.size() != 6 * keys.size(),
                         "Coarse prolongation: invalid bounding-box buffer.");
    for (std::size_t i = 0; i < keys.size(); ++i)
    {
      auto& box = local_boxes[coarse_mesh.LocalCellFromGlobalID(keys[i]).local_id];
      for (int a = 0; a < 3; ++a)
      {
        box[a] = std::min(box[a], boxes[6 * i + a]);
        box[3 + a] = std::max(box[3 + a], boxes[6 * i + 3 + a]);
      }
    }
  }

  return local_boxes;
}

CoarseMeshProlongation::CoarseMeshProlongation(
  const Mesh& grid,
  const CoarseMesh& coarse_mesh,
  const unsigned int num_groups,
  const std::vector<std::vector<CoarseProlongationSite>>& local_sites,
  const double radius_factor)
  : grid_(grid), coarse_mesh_(coarse_mesh), num_groups_(num_groups)
{
  // The input is checked on every rank before the first collective, so that all ranks throw. The
  // same reduction finds the largest and the smallest group count. They must agree because every
  // rank decodes the gathered records with its own count.
  std::int64_t local_error = 0;
  if (num_groups == 0)
    local_error = 4;
  else if (not(radius_factor > 0.0) or not std::isfinite(radius_factor))
    local_error = 1;
  else if (local_sites.size() != coarse_mesh.NumLocalCells())
    local_error = 2;
  else
    for (const auto& sites : local_sites)
      for (const auto& site : sites)
        if (not site.factors.empty() and site.factors.size() != num_groups)
          local_error = 3;
  const std::vector<std::int64_t> local_check = {
    local_error, static_cast<std::int64_t>(num_groups), -static_cast<std::int64_t>(num_groups)};
  std::vector<std::int64_t> check(local_check.size(), 0);
  opensn::mpi_comm.all_reduce(local_check, check, mpi::op::max<std::int64_t>());
  const auto error = check[0];
  OpenSnInvalidArgumentIf(error == 1,
                          "Coarse prolongation: the kernel radius factor must be positive.");
  OpenSnInvalidArgumentIf(error == 2,
                          "Coarse prolongation: one site list per local coarse cell is required.");
  OpenSnInvalidArgumentIf(error == 3,
                          "Coarse prolongation: a site needs no factors or one per group.");
  OpenSnInvalidArgumentIf(error == 4, "Coarse prolongation: at least one group is required.");
  OpenSnInvalidArgumentIf(check[1] != -check[2],
                          "Coarse prolongation: every rank needs the same number of groups.");
  const int rank = opensn::mpi_comm.rank();

  const auto local_boxes = ComputeCoarseCellBoxes(grid, coarse_mesh);

  // Gather every coarse cell's record: (id, owner, number of sites) and (centroid, box, sites).
  std::vector<std::uint64_t> local_keys;
  std::vector<double> local_values;
  for (const auto& coarse_cell : coarse_mesh.LocalCells())
  {
    const auto& sites = local_sites[coarse_cell.local_id];
    local_keys.push_back(coarse_cell.global_id);
    local_keys.push_back(static_cast<std::uint64_t>(coarse_cell.partition_id));
    local_keys.push_back(sites.size());
    local_values.push_back(coarse_cell.centroid.x);
    local_values.push_back(coarse_cell.centroid.y);
    local_values.push_back(coarse_cell.centroid.z);
    const auto& box = local_boxes[coarse_cell.local_id];
    local_values.insert(local_values.end(), box.begin(), box.end());
    for (const auto& site : sites)
    {
      local_values.push_back(site.position.x);
      local_values.push_back(site.position.y);
      local_values.push_back(site.position.z);
      for (unsigned int g = 0; g < num_groups; ++g)
        local_values.push_back(site.factors.empty() ? 1.0 : site.factors[g]);
    }
  }
  const auto global_keys = AllGatherVector(local_keys);
  const auto global_values = AllGatherVector(local_values);

  // Build every site, with its coarse cell's box for the candidate search.
  struct GlobalSite
  {
    Vector3 position;
    Vector3 radius;
    std::uint64_t coarse_id = 0;
    int owner = 0;
    std::ptrdiff_t factor_offset = -1;
  };
  std::vector<GlobalSite> all_sites;
  std::vector<double> all_factors;
  std::map<std::uint64_t, std::array<double, 6>> boxes_by_id;
  {
    std::size_t k = 0;
    std::size_t v = 0;
    while (k < global_keys.size())
    {
      const auto coarse_id = global_keys[k];
      const auto owner = static_cast<int>(global_keys[k + 1]);
      const auto num_sites = static_cast<std::size_t>(global_keys[k + 2]);
      k += 3;
      const Vector3 centroid(global_values[v], global_values[v + 1], global_values[v + 2]);
      std::array<double, 6> box{};
      std::copy(global_values.begin() + static_cast<std::ptrdiff_t>(v + 3),
                global_values.begin() + static_cast<std::ptrdiff_t>(v + 9),
                box.begin());
      v += 9;
      boxes_by_id[coarse_id] = box;
      all_sites.push_back({centroid, Vector3(), coarse_id, owner, -1});
      for (std::size_t s = 0; s < num_sites; ++s)
      {
        const Vector3 position(global_values[v], global_values[v + 1], global_values[v + 2]);
        v += 3;
        bool unit = true;
        for (unsigned int g = 0; g < num_groups; ++g)
          unit = unit and global_values[v + g] == 1.0;
        std::ptrdiff_t offset = -1;
        if (not unit)
        {
          offset = static_cast<std::ptrdiff_t>(all_factors.size());
          all_factors.insert(all_factors.end(),
                             global_values.begin() + static_cast<std::ptrdiff_t>(v),
                             global_values.begin() + static_cast<std::ptrdiff_t>(v + num_groups));
        }
        v += num_groups;
        all_sites.push_back({position, Vector3(), coarse_id, owner, offset});
      }
    }
    OpenSnLogicalErrorIf(v != global_values.size(),
                         "Coarse prolongation: invalid gathered coarse-cell records.");
  }

  // The mesh dimension sets the axes of the kernels: z in 1D, where slabs lie along z, x and y in
  // 2D, and all three in 3D. Every kernel ignores the other axes and has a positive radius along
  // these, so that the kernels and the candidate search below select the same sites. Every rank
  // decides this from the same gathered records, so all ranks throw together.
  const auto dimension = grid.GetDimension();
  const std::array<bool, 3> mesh_axes = {dimension >= 2, dimension >= 2, dimension != 2};
  Vector3 max_radius(0.0, 0.0, 0.0);
  for (auto& site : all_sites)
  {
    const auto& box = boxes_by_id.at(site.coarse_id);
    for (int a = 0; a < 3; ++a)
    {
      if (not mesh_axes[a])
        continue;
      const double extent = box[3 + a] - box[a];
      OpenSnLogicalErrorIf(not(extent > 0.0),
                           "Coarse prolongation: a coarse cell has no extent along a mesh axis.");
      (a == 0 ? site.radius.x : (a == 1 ? site.radius.y : site.radius.z)) = radius_factor * extent;
    }
    max_radius = Vector3(std::max(max_radius.x, site.radius.x),
                         std::max(max_radius.y, site.radius.y),
                         std::max(max_radius.z, site.radius.z));
  }

  // Bin the sites by position, with bins as wide as the largest kernel radius, so that the sites
  // whose kernels reach a box are found in the bins next to it.
  const std::array<double, 3> bin_width = {max_radius.x, max_radius.y, max_radius.z};
  const auto Bin = [&bin_width](const double value, const int axis) -> std::int64_t
  {
    return bin_width[axis] > 0.0 ? static_cast<std::int64_t>(std::floor(value / bin_width[axis]))
                                 : 0;
  };
  std::map<std::array<std::int64_t, 3>, std::vector<std::size_t>> bins;
  for (std::size_t s = 0; s < all_sites.size(); ++s)
  {
    const auto& p = all_sites[s].position;
    bins[{Bin(p.x, 0), Bin(p.y, 1), Bin(p.z, 2)}].push_back(s);
  }

  // Candidates of each coarse cell that owns a local transport cell: the sites whose kernel box
  // overlaps the coarse cell's bounding box.
  std::set<std::uint64_t> seeds;
  for (const auto& membership : coarse_mesh.LocalFineCellMemberships())
    seeds.insert(membership.coarse_cell_id);
  std::map<std::size_t, std::size_t> site_index;
  for (const auto seed : seeds)
  {
    const auto& box = boxes_by_id.at(seed);
    std::array<std::int64_t, 3> lo{};
    std::array<std::int64_t, 3> hi{};
    for (int a = 0; a < 3; ++a)
    {
      lo[a] = Bin(box[a] - bin_width[a], a);
      hi[a] = Bin(box[3 + a] + bin_width[a], a);
    }
    auto& candidates = candidates_[seed];
    for (auto i = lo[0]; i <= hi[0]; ++i)
      for (auto j = lo[1]; j <= hi[1]; ++j)
        for (auto l = lo[2]; l <= hi[2]; ++l)
        {
          const auto bin = bins.find({i, j, l});
          if (bin == bins.end())
            continue;
          for (const auto s : bin->second)
          {
            const auto& site = all_sites[s];
            bool overlaps = true;
            for (int a = 0; a < 3 and overlaps; ++a)
            {
              const double r = Component(site.radius, a);
              const double p = Component(site.position, a);
              if (r > 0.0)
                overlaps = p + r > box[a] and p - r < box[3 + a];
            }
            if (not overlaps)
              continue;
            auto [it, inserted] = site_index.emplace(s, sites_.size());
            if (inserted)
            {
              auto slot = slots_.emplace(site.coarse_id, slots_.size()).first->second;
              std::ptrdiff_t offset = -1;
              if (site.factor_offset >= 0)
              {
                offset = static_cast<std::ptrdiff_t>(factors_.size());
                factors_.insert(factors_.end(),
                                all_factors.begin() + site.factor_offset,
                                all_factors.begin() + site.factor_offset + num_groups);
              }
              sites_.push_back({site.position, site.radius, slot, offset});
            }
            candidates.push_back(it->second);
          }
        }
    // The coarse cell's own value is the fallback where no kernel reaches.
    slots_.emplace(seed, slots_.size());
  }

  // Exchange plan for the values of the coarse cells owned by other ranks.
  std::map<std::uint64_t, int> owner_of;
  for (const auto& site : all_sites)
    owner_of[site.coarse_id] = site.owner;
  std::map<int, std::vector<std::uint64_t>> requests;
  for (const auto& [coarse_id, slot] : slots_)
  {
    const int owner = owner_of.at(coarse_id);
    if (owner == rank)
      continue;
    requests[owner].push_back(coarse_id);
    receive_slots_[owner].push_back(slot);
  }
  const auto received_requests = MapAllToAll(requests);
  for (const auto& [pid, ids] : received_requests)
  {
    auto& local_ids = send_local_ids_[pid];
    for (const auto id : ids)
      local_ids.push_back(coarse_mesh.LocalCellFromGlobalID(id).local_id);
  }
}

double
CoarseMeshProlongation::Kernel(const Site& site, const Vector3& x)
{
  double r2 = 0.0;
  for (int a = 0; a < 3; ++a)
  {
    const double radius = Component(site.radius, a);
    if (radius > 0.0)
    {
      const double d = (Component(x, a) - Component(site.position, a)) / radius;
      r2 += d * d;
    }
  }
  if (r2 >= 1.0)
    return 0.0;
  const double r = std::sqrt(r2);
  const double one_minus_r = 1.0 - r;
  return one_minus_r * one_minus_r * one_minus_r * one_minus_r * (4.0 * r + 1.0);
}

std::size_t
CoarseMeshProlongation::Prolong(
  const std::vector<double>& coarse_values,
  const std::function<std::vector<Vector3>(const Cell&)>& points,
  const std::function<void(std::uint32_t, std::size_t, unsigned int, double)>& add) const
{
  const auto G = static_cast<std::size_t>(num_groups_);
  const int local_error = coarse_values.size() != coarse_mesh_.NumLocalCells() * G ? 1 : 0;
  int error = 0;
  opensn::mpi_comm.all_reduce(local_error, error, mpi::op::max<int>());
  OpenSnInvalidArgumentIf(error != 0, "Coarse prolongation: coarse value vector size mismatch.");

  // Gather the values of every coarse cell whose kernel reaches a local transport cell.
  std::vector<double> slot_values(slots_.size() * G, 0.0);
  for (const auto& [coarse_id, slot] : slots_)
    if (coarse_mesh_.HasLocalCoarseCell(coarse_id))
    {
      const auto local_id = coarse_mesh_.LocalCellFromGlobalID(coarse_id).local_id;
      std::copy_n(coarse_values.begin() + static_cast<std::ptrdiff_t>(local_id * G),
                  G,
                  slot_values.begin() + static_cast<std::ptrdiff_t>(slot * G));
    }
  std::map<int, std::vector<double>> pid_values;
  for (const auto& [pid, local_ids] : send_local_ids_)
  {
    auto& values = pid_values[pid];
    values.reserve(local_ids.size() * G);
    for (const auto local_id : local_ids)
      values.insert(values.end(),
                    coarse_values.begin() + static_cast<std::ptrdiff_t>(local_id * G),
                    coarse_values.begin() + static_cast<std::ptrdiff_t>((local_id + 1) * G));
  }
  const auto received = MapAllToAll(pid_values);
  for (const auto& [pid, slots] : receive_slots_)
  {
    const auto it = received.find(pid);
    OpenSnLogicalErrorIf(it == received.end() or it->second.size() != slots.size() * G,
                         "Coarse prolongation: invalid coarse-value buffer.");
    for (std::size_t i = 0; i < slots.size(); ++i)
      std::copy_n(it->second.begin() + static_cast<std::ptrdiff_t>(i * G),
                  G,
                  slot_values.begin() + static_cast<std::ptrdiff_t>(slots[i] * G));
  }

  std::size_t uncovered = 0;
  std::vector<double> sum(G);
  for (const auto& membership : coarse_mesh_.LocalFineCellMemberships())
  {
    const auto& cell = grid_.GetGlobalCell(membership.fine_cell_id);
    const auto& candidates = candidates_.at(membership.coarse_cell_id);
    const auto cell_points = points(cell);
    for (std::size_t i = 0; i < cell_points.size(); ++i)
    {
      std::fill(sum.begin(), sum.end(), 0.0);
      double weight_sum = 0.0;
      for (const auto s : candidates)
      {
        const auto& site = sites_[s];
        const double w = Kernel(site, cell_points[i]);
        if (w == 0.0)
          continue;
        weight_sum += w;
        const double* value = &slot_values[site.slot * G];
        if (site.factor_offset < 0)
          for (std::size_t g = 0; g < G; ++g)
            sum[g] += w * value[g];
        else
        {
          const double* factor = &factors_[static_cast<std::size_t>(site.factor_offset)];
          for (std::size_t g = 0; g < G; ++g)
            sum[g] += w * factor[g] * value[g];
        }
      }
      if (weight_sum > 0.0)
        for (std::size_t g = 0; g < G; ++g)
          add(cell.local_id, i, static_cast<unsigned int>(g), sum[g] / weight_sum);
      else
      {
        ++uncovered;
        const double* value = &slot_values[slots_.at(membership.coarse_cell_id) * G];
        for (std::size_t g = 0; g < G; ++g)
          add(cell.local_id, i, static_cast<unsigned int>(g), value[g]);
      }
    }
  }
  return uncovered;
}

} // namespace opensn
