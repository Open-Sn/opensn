// SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/acceleration/coarse_mesh_tools.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/acceleration/coarse_mesh.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/acceleration/coarse_mesh_prolongation.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/discrete_ordinates_problem.h"
#include "modules/linear_boltzmann_solvers/lbs_problem/compute/lbs_compute.h"
#include "framework/logging/log.h"
#include "framework/materials/multi_group_xs/multi_group_xs.h"
#include "framework/math/spatial_discretization/finite_element/unit_cell_matrices.h"
#include "framework/mesh/mesh/mesh.h"
#include "framework/mpi/mpi_utils.h"
#include "framework/runtime.h"
#include "framework/utils/error.h"
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <limits>
#include <map>
#include <numeric>
#include <set>
#include <tuple>

namespace opensn
{
namespace
{

/// Cap of the coarse diffusion coefficient in units of V / S of the coarse cell, for voids. The
/// iteration is insensitive to it from about 30 to 1e5 on a 2D core with void channels.
constexpr double void_diffusion_factor = 1.0e3;
/// Most merge passes of coarse cells that are slivers of their neighbors.
constexpr int max_sliver_merge_passes = 4;
/// Most intervals a thick coarse cell is split into along one axis.
constexpr uint64_t max_intervals_per_axis = 128;

unsigned int
NumCoarseGroups(const unsigned int num_groups, const unsigned int group_aggregation_size)
{
  return (num_groups + group_aggregation_size - 1) / group_aggregation_size;
}

unsigned int
CoarseGroupBegin(const unsigned int coarse_group, const unsigned int group_aggregation_size)
{
  return coarse_group * group_aggregation_size;
}

unsigned int
CoarseGroupEnd(const unsigned int coarse_group,
               const unsigned int num_groups,
               const unsigned int group_aggregation_size)
{
  return std::min(num_groups, (coarse_group + 1) * group_aggregation_size);
}

} // namespace

std::vector<double>
RestrictScalarFluxToCoarseMesh(const DiscreteOrdinatesProblem& do_problem,
                               const unsigned int first_group,
                               const unsigned int num_groups,
                               const CoarseMesh& coarse_mesh,
                               const std::vector<double>& phi)
{
  return RestrictScalarFluxToCoarseMesh(do_problem, first_group, num_groups, 1, coarse_mesh, phi);
}

std::vector<double>
RestrictScalarFluxToCoarseMesh(const DiscreteOrdinatesProblem& do_problem,
                               const unsigned int first_group,
                               const unsigned int num_groups,
                               const unsigned int group_aggregation_size,
                               const CoarseMesh& coarse_mesh,
                               const std::vector<double>& phi)
{
  const auto& transport_views = do_problem.GetCellTransportViews();
  const auto& unit_cell_matrices = do_problem.GetUnitCellMatrices();

  // The input is checked on every rank before the first collective, so that all ranks throw.
  const auto num_problem_groups = do_problem.GetNumGroups();
  int local_error = 0;
  if (group_aggregation_size == 0)
    local_error = 1;
  else if (first_group > num_problem_groups or num_groups > num_problem_groups - first_group)
    local_error = 2;
  else if (phi.size() != do_problem.GetPhiNewLocal().size())
    local_error = 3;
  int error = 0;
  opensn::mpi_comm.all_reduce(local_error, error, mpi::op::max<int>());
  OpenSnInvalidArgumentIf(error == 1, "Coarse group aggregation size must be greater than zero.");
  OpenSnInvalidArgumentIf(error == 2,
                          "Coarse-mesh restriction group range exceeds the problem's groups.");
  OpenSnInvalidArgumentIf(
    error == 3, "Input scalar flux vector size does not match the transport problem on some rank.");

  const unsigned int num_coarse_groups = NumCoarseGroups(num_groups, group_aggregation_size);
  std::vector<double> coarse_phi(coarse_mesh.NumLocalCells() * num_coarse_groups, 0.0);

  std::map<int, std::vector<uint64_t>> pid_keys;
  std::map<int, std::vector<double>> pid_values;

  for (const auto& membership : coarse_mesh.LocalFineCellMemberships())
  {
    std::vector<double> group_integrals(num_coarse_groups, 0.0);
    const auto& fine_cell = do_problem.GetGrid()->GetGlobalCell(membership.fine_cell_id);
    OpenSnInvalidArgumentIf(fine_cell.partition_id != opensn::mpi_comm.rank(),
                            "Coarse-mesh restriction fine-cell membership is not locally owned.");

    const auto& transport_view = transport_views[fine_cell.local_id];
    const auto& cell_matrices = unit_cell_matrices[fine_cell.local_id];

    for (int i = 0; i < transport_view.GetNumNodes(); ++i)
    {
      const auto node_volume = cell_matrices.intV_shapeI(i);
      for (unsigned int cg = 0; cg < num_coarse_groups; ++cg)
        for (unsigned int gsg = CoarseGroupBegin(cg, group_aggregation_size);
             gsg < CoarseGroupEnd(cg, num_groups, group_aggregation_size);
             ++gsg)
          group_integrals[cg] += phi[transport_view.MapDOF(i, 0, first_group + gsg)] * node_volume;
    }

    auto& keys = pid_keys[membership.coarse_cell_partition_id];
    auto& values = pid_values[membership.coarse_cell_partition_id];
    keys.push_back(membership.coarse_cell_id);
    values.push_back(fine_cell.volume);
    values.insert(values.end(), group_integrals.begin(), group_integrals.end());
  }

  const auto received_keys = MapAllToAll(pid_keys);
  const auto received_values = MapAllToAll(pid_values);

  std::vector<double> volumes(coarse_mesh.NumLocalCells(), 0.0);
  for (const auto& [pid, keys] : received_keys)
  {
    const auto values_it = received_values.find(pid);
    OpenSnLogicalErrorIf(values_it == received_values.end(),
                         "Missing restriction contribution values.");
    const auto& values = values_it->second;
    const auto record_size = static_cast<std::size_t>(num_coarse_groups) + 1;
    OpenSnLogicalErrorIf(values.size() != keys.size() * record_size,
                         "Invalid restriction contribution size.");

    for (std::size_t i = 0; i < keys.size(); ++i)
    {
      const auto& coarse_cell = coarse_mesh.LocalCellFromGlobalID(keys[i]);
      volumes[coarse_cell.local_id] += values[i * record_size];
      const auto coarse_offset = coarse_cell.local_id * num_coarse_groups;
      for (unsigned int cg = 0; cg < num_coarse_groups; ++cg)
        coarse_phi[coarse_offset + cg] += values[i * record_size + 1 + cg];
    }
  }

  for (const auto& coarse_cell : coarse_mesh.LocalCells())
  {
    const auto volume = volumes[coarse_cell.local_id];
    OpenSnLogicalErrorIf(volume <= 0.0, "Coarse cell has non-positive volume.");
    const auto coarse_offset = coarse_cell.local_id * num_coarse_groups;
    for (unsigned int cg = 0; cg < num_coarse_groups; ++cg)
      coarse_phi[coarse_offset + cg] /= volume;
  }

  return coarse_phi;
}

double
CoarseMeshMeasureWeight(const DiscreteOrdinatesProblem& do_problem, const Vector3& point)
{
  return do_problem.GetGeometryType() == GeometryType::TWOD_CYLINDRICAL ? point.x : 1.0;
}

CoarseMeshXS
HomogenizeCoarseMeshXS(const DiscreteOrdinatesProblem& do_problem, const CoarseMesh& coarse_mesh)
{
  const auto& grid = *do_problem.GetGrid();
  const auto& unit_cell_matrices = do_problem.GetUnitCellMatrices();
  const auto& xs_map = do_problem.GetBlockID2XSMap();
  const bool adjoint = do_problem.GetOptions().adjoint;
  const auto G = static_cast<std::size_t>(do_problem.GetNumGroups());

  // The volume of each material block in each coarse cell, summed on the coarse cell's owner.
  std::map<std::tuple<int, uint64_t, unsigned int>, double> record_volumes;
  for (const auto& membership : coarse_mesh.LocalFineCellMemberships())
  {
    const auto& cell = grid.GetGlobalCell(membership.fine_cell_id);
    const auto& intV_shapeI = unit_cell_matrices[cell.local_id].intV_shapeI;
    const double volume = std::accumulate(intV_shapeI.begin(), intV_shapeI.end(), 0.0);
    record_volumes[{
      membership.coarse_cell_partition_id, membership.coarse_cell_id, cell.block_id}] += volume;
  }
  std::map<int, std::vector<uint64_t>> pid_keys;
  std::map<int, std::vector<double>> pid_volumes;
  for (const auto& [key, volume] : record_volumes)
  {
    const auto pid = std::get<0>(key);
    pid_keys[pid].push_back(std::get<1>(key));
    pid_keys[pid].push_back(std::get<2>(key));
    pid_volumes[pid].push_back(volume);
  }
  const auto received_keys = MapAllToAll(pid_keys);
  const auto received_volumes = MapAllToAll(pid_volumes);
  std::vector<std::map<unsigned int, double>> block_volumes(coarse_mesh.NumLocalCells());
  for (const auto& [pid, keys] : received_keys)
  {
    const auto& volumes = received_volumes.at(pid);
    OpenSnLogicalErrorIf(keys.size() != 2 * volumes.size(),
                         "Coarse mesh: invalid homogenization buffer.");
    for (std::size_t r = 0; r < volumes.size(); ++r)
      block_volumes[coarse_mesh.LocalCellFromGlobalID(keys[2 * r]).local_id]
                   [static_cast<unsigned int>(keys[2 * r + 1])] += volumes[r];
  }

  const bool delayed = UseDelayedNeutronProduction(do_problem);
  CoarseMeshXS result;
  result.num_groups = do_problem.GetNumGroups();
  result.cells.assign(coarse_mesh.NumLocalCells(), {});
  result.volumes.assign(coarse_mesh.NumLocalCells(), 0.0);
  for (const auto& coarse_cell : coarse_mesh.LocalCells())
  {
    auto& xs = result.cells[coarse_cell.local_id];
    xs.diffusion.assign(G, 0.0);
    xs.removal.assign(G, 0.0);
    xs.scattering.assign(G * G, 0.0);
    xs.production.assign(G * G, 0.0);
    const auto& blocks = block_volumes[coarse_cell.local_id];
    double volume = 0.0;
    for (const auto& [block_id, block_volume] : blocks)
      volume += block_volume;
    OpenSnLogicalErrorIf(not(volume > 0.0), "Coarse mesh: a coarse cell has no volume.");
    result.volumes[coarse_cell.local_id] = volume;
    std::vector<double> sigma_tr(G, 0.0);
    for (const auto& [block_id, block_volume] : blocks)
    {
      const double w = block_volume / volume;
      const auto& block_xs = *xs_map.at(block_id);
      const auto& sigma_t = block_xs.GetSigmaTotal();
      const auto& transport = block_xs.GetSigmaTransport(adjoint);
      const auto& transfer = block_xs.GetTransferMatrix(0, adjoint);
      for (std::size_t g = 0; g < G; ++g)
      {
        sigma_tr[g] += w * transport[g];
        xs.removal[g] += w * sigma_t[g];
        for (const auto& [_, gp, sigma_s] : transfer.Row(g))
        {
          if (gp == g)
            xs.removal[g] -= w * sigma_s;
          else
            xs.scattering[g * G + gp] += w * sigma_s;
        }
      }
      if (block_xs.IsFissionable())
      {
        // In adjoint mode the production matrix is transposed, and so is the delayed production.
        const auto& production = block_xs.GetProductionMatrix(adjoint);
        for (std::size_t g = 0; g < G; ++g)
          for (std::size_t gp = 0; gp < G; ++gp)
          {
            double value = production[g][gp];
            if (delayed)
              value += adjoint ? ComputeDelayedFissionProduction(block_xs, gp, g)
                               : ComputeDelayedFissionProduction(block_xs, g, gp);
            xs.production[g * G + gp] += w * value;
          }
      }
    }
    // Transport carries the error across a void unchanged, as an infinite diffusion coefficient
    // would. The coefficient is capped at void_diffusion_factor V / S, with S the area of the
    // cell's faces other than reflecting boundaries (V / S is about a quarter of the mean chord
    // length). The cap applies only to cells thinner than about 1 / (3 void_diffusion_factor) mean
    // free paths. Without it, the coupling of two void cells is up to 1e11 times that of other
    // cells and the bordered coarse matrix cannot be solved to the Newton tolerance. A cap near V /
    // S is too weak a coupling, and the iteration then diverges on voids.
    double exposed_area = 0.0;
    for (const auto& face : coarse_cell.faces)
    {
      if (not face.has_neighbor)
      {
        const auto bc = do_problem.GetBoundaryDefinitions().find(face.neighbor_id);
        if (bc != do_problem.GetBoundaryDefinitions().end() and
            bc->second.type == LBSBoundaryType::REFLECTING)
          continue;
      }
      exposed_area += face.area * CoarseMeshMeasureWeight(do_problem, face.centroid);
    }
    const double cap = exposed_area > 0.0 ? void_diffusion_factor * volume / exposed_area
                                          : MultiGroupXS::MAX_DIFFUSION_COEFFICIENT;
    xs.transport = sigma_tr;
    for (std::size_t g = 0; g < G; ++g)
      xs.diffusion[g] = sigma_tr[g] >= MultiGroupXS::TRANSPORT_XS_TOLERANCE
                          ? std::min(1.0 / (3.0 * sigma_tr[g]), cap)
                          : cap;
  }
  return result;
}

std::vector<double>
FlatFluxFissionSource(const CoarseMeshXS& xs)
{
  // The fission source of the whole problem from a flat flux: s_g = sum_C V_C sum_gp F[g, gp].
  const auto G = static_cast<std::size_t>(xs.num_groups);
  std::vector<double> local_source(G, 0.0);
  for (std::size_t c = 0; c < xs.cells.size(); ++c)
    for (std::size_t g = 0; g < G; ++g)
      for (std::size_t gp = 0; gp < G; ++gp)
        local_source[g] += xs.volumes[c] * xs.cells[c].production[g * G + gp];
  std::vector<double> source(G, 0.0);
  opensn::mpi_comm.all_reduce(local_source, source, mpi::op::sum<double>());
  return source;
}

std::vector<double>
InfiniteMediumSpectrum(const CoarseCellXS& xs, const std::vector<double>& source)
{
  // Solve (T - S) xi = s by Gaussian elimination with partial pivoting. T - S is the cell's
  // removal minus its transfers between groups, an M-matrix when every group absorbs, so that xi
  // is positive.
  const auto G = xs.removal.size();
  std::vector<double> a(G * G, 0.0);
  for (std::size_t g = 0; g < G; ++g)
    for (std::size_t gp = 0; gp < G; ++gp)
      a[g * G + gp] = g == gp ? xs.removal[g] : -xs.scattering[g * G + gp];
  std::vector<double> b = source;
  for (std::size_t c = 0; c < G; ++c)
  {
    std::size_t pivot = c;
    for (std::size_t r = c + 1; r < G; ++r)
      if (std::fabs(a[r * G + c]) > std::fabs(a[pivot * G + c]))
        pivot = r;
    if (a[pivot * G + c] == 0.0)
      return {};
    if (pivot != c)
    {
      for (std::size_t k = 0; k < G; ++k)
        std::swap(a[c * G + k], a[pivot * G + k]);
      std::swap(b[c], b[pivot]);
    }
    for (std::size_t r = c + 1; r < G; ++r)
    {
      const double factor = a[r * G + c] / a[c * G + c];
      for (std::size_t k = c; k < G; ++k)
        a[r * G + k] -= factor * a[c * G + k];
      b[r] -= factor * b[c];
    }
  }
  std::vector<double> xi(G, 0.0);
  for (std::size_t c = G; c-- > 0;)
  {
    double sum = b[c];
    for (std::size_t k = c + 1; k < G; ++k)
      sum -= a[c * G + k] * xi[k];
    xi[c] = sum / a[c * G + c];
  }
  return xi;
}

CollapsedCoarseMeshXS
CollapseCoarseMeshXS(const CoarseMeshXS& xs,
                     const unsigned int group_aggregation_size,
                     const std::string& name)
{
  OpenSnInvalidArgumentIf(group_aggregation_size == 0,
                          name + ": the coarse group size must be positive.");
  // The fission source is a collective sum, so every rank computes it.
  const auto source = FlatFluxFissionSource(xs);
  const auto G = source.size();
  const auto Gc = (G + group_aggregation_size - 1) / group_aggregation_size;
  const auto Coarse = [group_aggregation_size](const std::size_t g)
  { return g / group_aggregation_size; };
  CollapsedCoarseMeshXS result;
  result.spectra.assign(xs.cells.size(), std::vector<double>(G, 1.0));
  if (group_aggregation_size == 1)
  {
    result.cells = xs.cells;
    return result;
  }

  std::size_t local_fallbacks = 0;
  result.cells.assign(xs.cells.size(), {});
  for (std::size_t c = 0; c < xs.cells.size(); ++c)
  {
    const auto& cell_xs = xs.cells[c];
    auto& xi = result.spectra[c];

    const auto raw = InfiniteMediumSpectrum(cell_xs, source);
    const bool singular = raw.empty();
    if (not singular)
      xi = raw;

    // Normalize within each coarse group. A coarse group whose spectrum is not positive, which a
    // material without absorption can give, gets a flat spectrum.
    for (std::size_t cg = 0; cg < Gc; ++cg)
    {
      const auto begin = cg * group_aggregation_size;
      const auto end = std::min(G, begin + group_aggregation_size);
      double sum = 0.0;
      bool positive = not singular;
      for (auto g = begin; g < end; ++g)
      {
        positive = positive and std::isfinite(xi[g]) and xi[g] > 0.0;
        sum += xi[g];
      }
      if (not positive)
        ++local_fallbacks;
      for (auto g = begin; g < end; ++g)
        xi[g] = positive ? xi[g] / sum : 1.0 / static_cast<double>(end - begin);
    }

    // Galerkin collapse: the restriction sums the groups of a coarse group and the prolongation
    // multiplies by xi.
    auto& cx = result.cells[c];
    cx.diffusion.assign(Gc, 0.0);
    cx.removal.assign(Gc, 0.0);
    cx.scattering.assign(Gc * Gc, 0.0);
    cx.production.assign(Gc * Gc, 0.0);
    for (std::size_t g = 0; g < G; ++g)
    {
      cx.diffusion[Coarse(g)] += xi[g] * cell_xs.diffusion[g];
      cx.removal[Coarse(g)] += xi[g] * cell_xs.removal[g];
      for (std::size_t gp = 0; gp < G; ++gp)
      {
        const double transfer = cell_xs.scattering[g * G + gp] * xi[gp];
        if (Coarse(g) == Coarse(gp))
          cx.removal[Coarse(g)] -= transfer;
        else
          cx.scattering[Coarse(g) * Gc + Coarse(gp)] += transfer;
        cx.production[Coarse(g) * Gc + Coarse(gp)] += cell_xs.production[g * G + gp] * xi[gp];
      }
    }
  }
  std::size_t fallbacks = 0;
  opensn::mpi_comm.all_reduce(local_fallbacks, fallbacks, mpi::op::sum<std::size_t>());
  if (fallbacks > 0)
    log.Log0Warning() << name << ": " << fallbacks
                      << " coarse-cell energy groups have no positive infinite-medium spectrum "
                         "and use a flat one";
  return result;
}

bool
MergeSliverCoarseCells(const Mesh& grid, CoarseMesh& coarse_mesh, const std::string& name)
{
  // A coarse cell much smaller than each of its neighbors comes from an overlay plane that cuts
  // a thin layer of fine cells off a region, or from a fragment that the fine cells' centroids
  // cut off. Its centroid lies next to its faces, so its two-point couplings are far larger than
  // its neighbors', and its prolongation kernels are tiny. On the CASL 2Q lattice, whose spacer
  // grid straps lie on the lattice planes, 40 such cells tripled the sweeps. A sliver is merged
  // into the larger neighbor with which it shares the most face area. A chain of slivers needs
  // several passes.
  const int rank = opensn::mpi_comm.rank();
  bool merged_any = false;
  std::size_t total_merged = 0;
  const auto num_before = coarse_mesh.NumGlobalCells();
  for (int pass = 0; pass < max_sliver_merge_passes; ++pass)
  {
    // The volumes of the neighbors owned by other ranks.
    std::map<int, std::set<uint64_t>> request_sets;
    for (const auto& coarse_cell : coarse_mesh.LocalCells())
      for (const auto& face : coarse_cell.faces)
        if (face.has_neighbor and face.neighbor_partition_id != rank)
          request_sets[face.neighbor_partition_id].insert(face.neighbor_id);
    std::map<int, std::vector<uint64_t>> requests;
    for (const auto& [pid, ids] : request_sets)
      requests[pid] = {ids.begin(), ids.end()};
    const auto received_requests = MapAllToAll(requests);
    std::map<int, std::vector<double>> responses;
    for (const auto& [pid, ids] : received_requests)
      for (const auto id : ids)
        responses[pid].push_back(coarse_mesh.LocalCellFromGlobalID(id).volume);
    const auto received = MapAllToAll(responses);
    std::map<uint64_t, double> neighbor_volumes;
    for (const auto& [pid, ids] : requests)
    {
      const auto& values = received.at(pid);
      OpenSnLogicalErrorIf(values.size() != ids.size(), name + ": invalid sliver exchange buffer.");
      for (std::size_t i = 0; i < ids.size(); ++i)
        neighbor_volumes[ids[i]] = values[i];
    }
    const auto Volume = [&](const uint64_t id)
    {
      return coarse_mesh.HasLocalCoarseCell(id) ? coarse_mesh.LocalCellFromGlobalID(id).volume
                                                : neighbor_volumes.at(id);
    };

    // Each sliver and the neighbor it merges into.
    std::vector<uint64_t> local_pairs;
    for (const auto& coarse_cell : coarse_mesh.LocalCells())
    {
      std::map<uint64_t, double> shared_area;
      double smallest_neighbor = std::numeric_limits<double>::infinity();
      for (const auto& face : coarse_cell.faces)
        if (face.has_neighbor)
        {
          shared_area[face.neighbor_id] += face.area;
          smallest_neighbor = std::min(smallest_neighbor, Volume(face.neighbor_id));
        }
      if (shared_area.empty() or
          not(coarse_cell.volume < CoarseMesh::overlay_sliver_fraction * smallest_neighbor))
        continue;
      uint64_t target = 0;
      double best_area = -1.0;
      for (const auto& [id, area] : shared_area)
        if (Volume(id) > coarse_cell.volume and area > best_area)
        {
          best_area = area;
          target = id;
        }
      if (best_area > 0.0)
        local_pairs.insert(local_pairs.end(), {coarse_cell.global_id, target});
    }
    std::uint64_t local_count = local_pairs.size();
    std::vector<std::uint64_t> counts(opensn::mpi_comm.size(), 0);
    opensn::mpi_comm.all_gather(local_count, counts);
    std::vector<int> int_counts(counts.size());
    std::vector<int> displacements(counts.size(), 0);
    for (std::size_t r = 0; r < counts.size(); ++r)
    {
      int_counts[r] = static_cast<int>(counts[r]);
      if (r > 0)
        displacements[r] = displacements[r - 1] + int_counts[r - 1];
    }
    std::vector<uint64_t> all_pairs;
    opensn::mpi_comm.all_gather(local_pairs, all_pairs, int_counts, displacements);
    if (all_pairs.empty())
      break;
    std::map<uint64_t, uint64_t> merge_into;
    for (std::size_t i = 0; i + 1 < all_pairs.size(); i += 2)
      merge_into[all_pairs[i]] = all_pairs[i + 1];
    total_merged += merge_into.size();

    std::map<uint64_t, uint64_t> fine_keys;
    for (const auto& membership : coarse_mesh.LocalFineCellMemberships())
    {
      const auto it = merge_into.find(membership.coarse_cell_id);
      fine_keys[membership.fine_cell_id] =
        it == merge_into.end() ? membership.coarse_cell_id : it->second;
    }
    coarse_mesh = CoarseMesh::BuildFromRegionKeys(grid, fine_keys);
    merged_any = true;
  }
  if (merged_any)
    log.Log0() << name << ": merged " << total_merged << " coarse cells smaller than "
               << CoarseMesh::overlay_sliver_fraction << " of each neighbor into a neighbor, "
               << num_before << " -> " << coarse_mesh.NumGlobalCells() << " coarse cells";
  return merged_any;
}

bool
SplitThickCoarseCells(const Mesh& grid,
                      CoarseMesh& coarse_mesh,
                      const CoarseMeshXS& xs,
                      const double max_mfp,
                      const std::string& name)
{
  if (max_mfp <= 0.0)
    return false;
  const auto source = FlatFluxFissionSource(xs);
  const auto G = source.size();
  const auto boxes = ComputeCoarseCellBoxes(grid, coarse_mesh);

  // The number of equal intervals of each local coarse cell along each axis, from its transport
  // cross section weighted by its infinite-medium spectrum. The void cap of the diffusion
  // coefficient conditions the coarse matrix and does not change the thickness.
  std::vector<std::array<int, 3>> intervals(coarse_mesh.NumLocalCells(), {1, 1, 1});
  std::size_t local_split = 0;
  for (const auto& coarse_cell : coarse_mesh.LocalCells())
  {
    const auto& cell_xs = xs.cells[coarse_cell.local_id];
    const auto xi = InfiniteMediumSpectrum(cell_xs, source);
    double weight = 0.0;
    double weighted_sigma_tr = 0.0;
    for (std::size_t g = 0; g < G; ++g)
    {
      const double w = (not xi.empty() and xi[g] > 0.0 and std::isfinite(xi[g])) ? xi[g] : 0.0;
      weight += w;
      weighted_sigma_tr += w * cell_xs.transport[g];
    }
    // A cell without a positive spectrum, such as a pure scatterer whose removal is zero, weights
    // its groups equally, as the energy collapse does.
    if (not(weight > 0.0))
    {
      weight = static_cast<double>(G);
      weighted_sigma_tr = std::accumulate(cell_xs.transport.begin(), cell_xs.transport.end(), 0.0);
    }
    if (not(weight > 0.0))
      continue;
    const double sigma_tr = weighted_sigma_tr / weight;
    const auto& box = boxes[coarse_cell.local_id];
    auto& n = intervals[coarse_cell.local_id];
    for (int a = 0; a < 3; ++a)
    {
      const double tau = sigma_tr * (box[3 + a] - box[a]);
      if (std::isfinite(tau) and tau > max_mfp)
        n[a] = static_cast<int>(std::min<double>(max_intervals_per_axis, std::ceil(tau / max_mfp)));
    }
    if (n[0] * n[1] * n[2] > 1)
      ++local_split;
  }
  std::size_t split = 0;
  opensn::mpi_comm.all_reduce(local_split, split, mpi::op::sum<std::size_t>());
  if (split == 0)
    return false;

  // Each rank sends the centroids of its fine cells to the owners of their coarse cells, which
  // return the key of the interval box that holds each centroid.
  std::map<int, std::vector<uint64_t>> query_ids;
  std::map<int, std::vector<double>> query_points;
  for (const auto& membership : coarse_mesh.LocalFineCellMemberships())
  {
    const auto& cell = grid.GetGlobalCell(membership.fine_cell_id);
    query_ids[membership.coarse_cell_partition_id].push_back(membership.coarse_cell_id);
    auto& points = query_points[membership.coarse_cell_partition_id];
    points.insert(points.end(), {cell.centroid.x, cell.centroid.y, cell.centroid.z});
  }
  const auto received_ids = MapAllToAll(query_ids);
  const auto received_points = MapAllToAll(query_points);
  std::map<int, std::vector<uint64_t>> replies;
  for (const auto& [pid, ids] : received_ids)
  {
    const auto& points = received_points.at(pid);
    OpenSnLogicalErrorIf(points.size() != 3 * ids.size(),
                         name + ": invalid coarse-cell subdivision buffer.");
    auto& keys = replies[pid];
    for (std::size_t q = 0; q < ids.size(); ++q)
    {
      const auto local_id = coarse_mesh.LocalCellFromGlobalID(ids[q]).local_id;
      const auto& box = boxes[local_id];
      const auto& n = intervals[local_id];
      uint64_t sub = 0;
      for (int a = 2; a >= 0; --a)
      {
        const double extent = box[3 + a] - box[a];
        int index = 0;
        if (n[a] > 1 and extent > 0.0)
          index =
            std::clamp(static_cast<int>(std::floor((points[3 * q + a] - box[a]) / extent * n[a])),
                       0,
                       n[a] - 1);
        sub = sub * max_intervals_per_axis + static_cast<uint64_t>(index);
      }
      keys.push_back(
        ids[q] * max_intervals_per_axis * max_intervals_per_axis * max_intervals_per_axis + sub);
    }
  }
  const auto received_keys = MapAllToAll(replies);
  std::map<int, std::size_t> next;
  std::map<uint64_t, uint64_t> fine_keys;
  for (const auto& membership : coarse_mesh.LocalFineCellMemberships())
  {
    const auto pid = membership.coarse_cell_partition_id;
    fine_keys[membership.fine_cell_id] = received_keys.at(pid).at(next[pid]++);
  }

  const auto num_before = coarse_mesh.NumGlobalCells();
  coarse_mesh = CoarseMesh::BuildFromRegionKeys(grid, fine_keys);
  log.Log0() << name << ": split " << split << " of " << num_before << " coarse cells thicker than "
             << max_mfp << " transport mean free paths, giving " << coarse_mesh.NumGlobalCells()
             << " coarse cells";
  return true;
}

} // namespace opensn
