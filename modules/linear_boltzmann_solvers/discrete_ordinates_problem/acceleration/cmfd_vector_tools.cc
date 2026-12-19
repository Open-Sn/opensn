// SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/acceleration/cmfd_vector_tools.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/acceleration/cmfd_coarse_mesh.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/discrete_ordinates_problem.h"
#include "framework/math/spatial_discretization/finite_element/unit_cell_matrices.h"
#include "framework/mesh/mesh/mesh.h"
#include "framework/mpi/mpi_utils.h"
#include "framework/runtime.h"
#include "framework/utils/error.h"
#include <petscvec.h>
#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <map>
#include <set>
#include <utility>

namespace opensn
{
namespace
{

// Prolongation leaves the fine flux of a zero coarse value unchanged, since it has no ratio.
// The accelerator checks positivity separately before calling the prolongation tools.
bool
IsZeroCoarseFlux(const double coarse_phi)
{
  return coarse_phi == 0.0;
}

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

CMFDCoarseRowSizes
CMFDCountCoarseRowEntries(const CMFDCoarseMesh& coarse_mesh,
                          const unsigned int num_groups,
                          const std::span<const unsigned int> num_coupled_groups)
{
  const auto num_local = coarse_mesh.NumLocalCells();
  const auto num_rows = num_local * num_groups;
  OpenSnInvalidArgumentIf(num_coupled_groups.size() != num_rows,
                          "CMFD needs one number of coupled groups for each coarse unknown.");
  const auto extents = BuildLocationExtents(num_local, opensn::mpi_comm);
  // The rank that stores the rows of a coarse cell, which is not always the owner of the cell.
  const auto row_rank = [&extents](const uint64_t global_id)
  { return std::upper_bound(extents.begin(), extents.end(), global_id) - extents.begin() - 1; };

  // Entries in the columns of the rank that stores the row and in those of the other ranks.
  std::array<Vec, 2> counts{};
  for (auto& count : counts)
    OpenSnPETScCall(VecCreateMPI(opensn::mpi_comm,
                                 static_cast<PetscInt>(num_rows),
                                 static_cast<PetscInt>(coarse_mesh.NumGlobalCells() * num_groups),
                                 &count));
  for (const auto& coarse_cell : coarse_mesh.LocalCells())
  {
    // Faces with different normals can have the same neighbor. The cell itself is not counted as a
    // neighbor, because num_coupled_groups includes the group of the row.
    std::set<uint64_t> neighbors;
    for (const auto& face : coarse_cell.faces)
      if (face.has_neighbor and face.neighbor_id != coarse_cell.global_id)
        neighbors.insert(face.neighbor_id);
    const auto rank = row_rank(coarse_cell.global_id);
    const auto num_near = std::count_if(
      neighbors.begin(), neighbors.end(), [&](const uint64_t id) { return row_rank(id) == rank; });
    const auto num_far = static_cast<std::ptrdiff_t>(neighbors.size()) - num_near;
    for (unsigned int g = 0; g < num_groups; ++g)
    {
      const auto row = static_cast<PetscInt>(coarse_cell.global_id * num_groups + g);
      // The groups of the cell itself are always on the rank of its rows.
      const auto num_own = num_coupled_groups[coarse_cell.local_id * num_groups + g];
      OpenSnPETScCall(
        VecSetValue(counts[0], row, static_cast<PetscScalar>(num_own + num_near), INSERT_VALUES));
      OpenSnPETScCall(
        VecSetValue(counts[1], row, static_cast<PetscScalar>(num_far), INSERT_VALUES));
    }
  }

  std::array<std::vector<PetscInt>, 2> sizes;
  for (std::size_t i = 0; i < counts.size(); ++i)
  {
    OpenSnPETScCall(VecAssemblyBegin(counts[i]));
    OpenSnPETScCall(VecAssemblyEnd(counts[i]));
    const PetscScalar* values = nullptr;
    OpenSnPETScCall(VecGetArrayRead(counts[i], &values));
    sizes[i].reserve(num_rows);
    for (std::size_t row = 0; row < num_rows; ++row)
      sizes[i].push_back(static_cast<PetscInt>(PetscRealPart(values[row])));
    OpenSnPETScCall(VecRestoreArrayRead(counts[i], &values));
    OpenSnPETScCall(VecDestroy(&counts[i]));
  }
  return {std::move(sizes[0]), std::move(sizes[1])};
}

void
CMFDCheckExchangeSize(const std::map<int, std::size_t>& records,
                      const std::size_t width,
                      const std::string& operation)
{
  // MapAllToAll packs all peers into one buffer. Even if each peer fits, a displacement
  // or the total receive count can overflow. Exchange only wide record counts here.
  std::vector<std::size_t> send(mpi_comm.size(), 0);
  std::vector<std::size_t> receive(mpi_comm.size(), 0);
  bool invalid = width == 0;
  for (const auto& [rank, count] : records)
    if (rank >= 0 and rank < mpi_comm.size())
      send[rank] = count;
    else
      invalid = true;

  mpi_comm.all_to_all(send, receive);
  const auto fits = [width](const auto& counts)
  {
    auto remaining = static_cast<std::size_t>(std::numeric_limits<int>::max()) / width;
    for (const auto count : counts)
    {
      if (count > remaining)
        return false;
      remaining -= count;
    }
    return true;
  };
  invalid = invalid or not fits(send) or not fits(receive);
  int any_invalid = 0;
  mpi_comm.all_reduce(invalid ? 1 : 0, any_invalid, mpi::op::max<int>());
  OpenSnLogicalErrorIf(
    any_invalid,
    "CMFD " + operation +
      " has an invalid destination or record width, or exceeds the MPI count limit.");
}

double
CMFDRelativeBalanceResidual(const std::vector<std::pair<double, double>>& residual_rhs)
{
  double local_scale = 0.0;
  for (const auto& [residual, rhs] : residual_rhs)
  {
    if (not std::isfinite(residual) or not std::isfinite(rhs))
    {
      local_scale = std::numeric_limits<double>::infinity();
      break;
    }
    local_scale = std::max({local_scale, std::fabs(residual), std::fabs(rhs)});
  }
  double global_scale = 0.0;
  mpi_comm.all_reduce(local_scale, global_scale, mpi::op::max<double>());
  if (global_scale == 0.0 or not std::isfinite(global_scale))
    return std::numeric_limits<double>::infinity();

  double local_residual_l2 = 0.0;
  double local_rhs_l2 = 0.0;
  for (const auto& [residual, rhs] : residual_rhs)
  {
    local_residual_l2 += (residual / global_scale) * (residual / global_scale);
    local_rhs_l2 += (rhs / global_scale) * (rhs / global_scale);
  }
  double global_residual_l2 = 0.0;
  double global_rhs_l2 = 0.0;
  mpi_comm.all_reduce(local_residual_l2, global_residual_l2, mpi::op::sum<double>());
  mpi_comm.all_reduce(local_rhs_l2, global_rhs_l2, mpi::op::sum<double>());
  return global_rhs_l2 > 0.0 ? std::sqrt(global_residual_l2) / std::sqrt(global_rhs_l2)
                             : std::numeric_limits<double>::infinity();
}

bool
CMFDRatioChangesSign(const double coarse_phi_old, const double coarse_phi_new)
{
  if (IsZeroCoarseFlux(coarse_phi_old))
    return false;
  // A negative transport value is not rescaled: the coarse solution there comes from a closure
  // that divides by it, and a large positive ratio of two negative values would amplify the
  // negative fine flux.
  if (coarse_phi_old < 0.0)
    return true;
  // A zero ratio sets the fine flux to zero without changing its sign. The coarse solution is
  // zero in a source-free region that no face couples to the rest, and zero is then right.
  const double ratio = coarse_phi_new / coarse_phi_old;
  return not std::isfinite(ratio) or ratio < 0.0;
}

std::size_t
CMFDCountSignChangingRatios(const std::vector<double>& coarse_phi_old,
                            const std::vector<double>& coarse_phi_new)
{
  OpenSnInvalidArgumentIf(coarse_phi_old.size() != coarse_phi_new.size(),
                          "Old and new coarse scalar flux vector size mismatch.");
  std::size_t count = 0;
  for (std::size_t i = 0; i < coarse_phi_old.size(); ++i)
    if (CMFDRatioChangesSign(coarse_phi_old[i], coarse_phi_new[i]))
      ++count;
  return count;
}

std::vector<double>
CMFDRestrictScalarFlux(const DiscreteOrdinatesProblem& do_problem,
                       const unsigned int first_group,
                       const unsigned int num_groups,
                       const CMFDCoarseMesh& coarse_mesh,
                       std::span<const double> phi)
{
  return CMFDRestrictScalarFlux(do_problem, first_group, num_groups, 1, coarse_mesh, phi);
}

std::vector<double>
CMFDRestrictScalarFlux(const DiscreteOrdinatesProblem& do_problem,
                       const unsigned int first_group,
                       const unsigned int num_groups,
                       const unsigned int group_aggregation_size,
                       const CMFDCoarseMesh& coarse_mesh,
                       std::span<const double> phi)
{
  const auto& transport_views = do_problem.GetCellTransportViews();
  const auto& unit_cell_matrices = do_problem.GetUnitCellMatrices();

  OpenSnInvalidArgumentIf(phi.size() != do_problem.GetFluxMomentLayout().GetNumLocalDOFs(),
                          "Input scalar flux vector size does not match the transport problem.");

  OpenSnInvalidArgumentIf(group_aggregation_size == 0,
                          "CMFD group aggregation size must be greater than zero.");

  const unsigned int num_coarse_groups = NumCoarseGroups(num_groups, group_aggregation_size);
  std::vector<double> coarse_phi(coarse_mesh.NumLocalCells() * num_coarse_groups, 0.0);

  std::map<int, std::vector<uint64_t>> pid_keys;
  std::map<int, std::vector<double>> pid_values;

  for (const auto& membership : coarse_mesh.LocalFineCellMemberships())
  {
    std::vector<double> group_integrals(num_coarse_groups, 0.0);
    const auto& fine_cell = do_problem.GetGrid()->GetGlobalCell(membership.fine_cell_id);
    OpenSnInvalidArgumentIf(fine_cell.partition_id != opensn::mpi_comm.rank(),
                            "CMFD restriction fine-cell membership is not locally owned.");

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
                         "Missing CMFD restriction contribution values.");
    const auto& values = values_it->second;
    const auto record_size = static_cast<std::size_t>(num_coarse_groups) + 1;
    OpenSnLogicalErrorIf(values.size() != keys.size() * record_size,
                         "Invalid CMFD restriction contribution size.");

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
    OpenSnLogicalErrorIf(volume <= 0.0, "CMFD coarse cell has non-positive volume.");
    const auto coarse_offset = coarse_cell.local_id * num_coarse_groups;
    for (unsigned int cg = 0; cg < num_coarse_groups; ++cg)
      coarse_phi[coarse_offset + cg] /= volume;
  }

  return coarse_phi;
}

std::vector<double>
CMFDComputeFineCellRatios(const DiscreteOrdinatesProblem& do_problem,
                          const unsigned int num_groups,
                          const unsigned int group_aggregation_size,
                          const CMFDCoarseMesh& coarse_mesh,
                          const std::vector<double>& coarse_phi_old,
                          const std::vector<double>& coarse_phi_new)
{
  OpenSnInvalidArgumentIf(group_aggregation_size == 0,
                          "CMFD group aggregation size must be greater than zero.");
  const unsigned int num_coarse_groups = NumCoarseGroups(num_groups, group_aggregation_size);
  OpenSnInvalidArgumentIf(coarse_phi_old.size() != coarse_mesh.NumLocalCells() * num_coarse_groups,
                          "Old coarse scalar flux vector size mismatch.");
  OpenSnInvalidArgumentIf(coarse_phi_new.size() != coarse_mesh.NumLocalCells() * num_coarse_groups,
                          "New coarse scalar flux vector size mismatch.");

  std::map<int, std::set<uint64_t>> pid_request_sets;
  for (const auto& membership : coarse_mesh.LocalFineCellMemberships())
    pid_request_sets[membership.coarse_cell_partition_id].insert(membership.coarse_cell_id);

  std::map<int, std::vector<uint64_t>> pid_requests;
  for (const auto& [pid, request_set] : pid_request_sets)
    pid_requests[pid] = {request_set.begin(), request_set.end()};

  const auto received_requests = MapAllToAll(pid_requests);

  std::map<int, std::vector<uint64_t>> pid_response_keys;
  std::map<int, std::vector<double>> pid_response_values;
  for (const auto& [pid, coarse_cell_ids] : received_requests)
  {
    auto& keys = pid_response_keys[pid];
    auto& values = pid_response_values[pid];
    for (const auto coarse_cell_id : coarse_cell_ids)
    {
      const auto& coarse_cell = coarse_mesh.LocalCellFromGlobalID(coarse_cell_id);
      const auto coarse_offset = coarse_cell.local_id * num_coarse_groups;
      keys.push_back(coarse_cell_id);
      for (unsigned int cg = 0; cg < num_coarse_groups; ++cg)
      {
        const double denominator = coarse_phi_old[coarse_offset + cg];
        const double ratio =
          IsZeroCoarseFlux(denominator) ? 1.0 : coarse_phi_new[coarse_offset + cg] / denominator;
        values.push_back(ratio);
      }
    }
  }

  const auto received_response_keys = MapAllToAll(pid_response_keys);
  const auto received_response_values = MapAllToAll(pid_response_values);

  std::map<uint64_t, std::vector<double>> coarse_cell_ratios;
  for (const auto& [pid, keys] : received_response_keys)
  {
    const auto values_it = received_response_values.find(pid);
    OpenSnLogicalErrorIf(values_it == received_response_values.end(),
                         "Missing CMFD prolongation ratio values.");
    const auto& values = values_it->second;
    OpenSnLogicalErrorIf(values.size() != keys.size() * num_coarse_groups,
                         "Invalid CMFD prolongation ratio size.");

    for (std::size_t i = 0; i < keys.size(); ++i)
    {
      auto& ratios = coarse_cell_ratios[keys[i]];
      ratios.resize(num_coarse_groups);
      for (unsigned int cg = 0; cg < num_coarse_groups; ++cg)
        ratios[cg] = values[i * num_coarse_groups + cg];
    }
  }

  const auto& grid = *do_problem.GetGrid();
  std::vector<double> fine_cell_ratios(grid.GetLocalCellCount() * num_coarse_groups, 1.0);
  std::vector<char> has_ratio(grid.GetLocalCellCount(), 0);
  for (const auto& membership : coarse_mesh.LocalFineCellMemberships())
  {
    const auto ratios_it = coarse_cell_ratios.find(membership.coarse_cell_id);
    OpenSnLogicalErrorIf(ratios_it == coarse_cell_ratios.end(),
                         "Missing CMFD prolongation ratios for local fine-cell membership.");
    const auto& fine_cell = grid.GetGlobalCell(membership.fine_cell_id);
    OpenSnInvalidArgumentIf(fine_cell.partition_id != opensn::mpi_comm.rank(),
                            "CMFD prolongation fine-cell membership is not locally owned.");
    for (unsigned int cg = 0; cg < num_coarse_groups; ++cg)
      fine_cell_ratios[static_cast<std::size_t>(fine_cell.local_id) * num_coarse_groups + cg] =
        ratios_it->second[cg];
    has_ratio[fine_cell.local_id] = 1;
  }
  OpenSnLogicalErrorIf(std::find(has_ratio.begin(), has_ratio.end(), 0) != has_ratio.end(),
                       "A local fine cell has no CMFD coarse cell.");
  return fine_cell_ratios;
}

void
CMFDApplyFineCellRatios(const DiscreteOrdinatesProblem& do_problem,
                        const unsigned int first_group,
                        const unsigned int num_groups,
                        const unsigned int group_aggregation_size,
                        const std::vector<double>& fine_cell_ratios,
                        const bool all_moments,
                        std::span<double> phi)
{
  OpenSnInvalidArgumentIf(group_aggregation_size == 0,
                          "CMFD group aggregation size must be greater than zero.");
  const unsigned int num_coarse_groups = NumCoarseGroups(num_groups, group_aggregation_size);
  const auto& grid = *do_problem.GetGrid();
  const auto& transport_views = do_problem.GetCellTransportViews();
  OpenSnInvalidArgumentIf(fine_cell_ratios.size() != grid.GetLocalCellCount() * num_coarse_groups,
                          "CMFD fine-cell ratio vector size mismatch.");
  OpenSnInvalidArgumentIf(phi.size() != do_problem.GetFluxMomentLayout().GetNumLocalDOFs(),
                          "Output scalar flux vector size does not match the transport problem.");
  const unsigned int num_moments = all_moments ? do_problem.GetNumMoments() : 1;

  for (const auto& cell : grid.GetLocalCells())
  {
    const auto* ratios =
      &fine_cell_ratios[static_cast<std::size_t>(cell->local_id) * num_coarse_groups];
    const auto& transport_view = transport_views[cell->local_id];
    for (int i = 0; i < transport_view.GetNumNodes(); ++i)
      for (unsigned int m = 0; m < num_moments; ++m)
      {
        for (unsigned int cg = 0; cg < num_coarse_groups; ++cg)
          for (unsigned int gsg = CoarseGroupBegin(cg, group_aggregation_size);
               gsg < CoarseGroupEnd(cg, num_groups, group_aggregation_size);
               ++gsg)
            phi[transport_view.MapDOF(i, m, first_group + gsg)] *= ratios[cg];
      }
  }
}

} // namespace opensn
