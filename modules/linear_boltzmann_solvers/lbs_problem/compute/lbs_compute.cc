// SPDX-FileCopyrightText: 2025 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#include "modules/linear_boltzmann_solvers/lbs_problem/compute/lbs_compute.h"
#include "modules/linear_boltzmann_solvers/lbs_problem/lbs_problem.h"
#include "framework/materials/multi_group_xs/multi_group_xs.h"
#include "framework/math/spatial_weight_function.h"
#include "framework/runtime.h"
#include "framework/utils/error.h"
#include <algorithm>
#include <cassert>
#include <cmath>
#include <cstdint>
#include <limits>
#include <set>
#include <unordered_map>
#include <utility>

namespace opensn
{

bool
UseDelayedNeutronProduction(const LBSProblem& lbs_problem)
{
  return lbs_problem.GetNumPrecursors() > 0 and lbs_problem.GetOptions().use_precursors;
}

double
ComputeDelayedFissionProduction(const MultiGroupXS& xs,
                                const unsigned int to_group,
                                const unsigned int from_group)
{
  if (xs.GetNumPrecursors() == 0)
    return 0.0;

  const auto& nu_delayed_sigma_f = xs.GetNuDelayedSigmaF();
  if (nu_delayed_sigma_f.empty())
    return 0.0;

  double delayed_production = 0.0;
  for (const auto& precursor : xs.GetPrecursors())
    delayed_production += precursor.emission_spectrum[to_group] * precursor.fractional_yield *
                          nu_delayed_sigma_f[from_group];

  return delayed_production;
}

namespace
{

/**
 * Global fission production. When cell_sources is given, it receives the unscaled local production
 * of each fissionable local cell, in local cell order.
 */
double
ComputeFissionProductionImpl(const LBSProblem& lbs_problem,
                             const GroupsetBlockedSpan<const double>& phi,
                             std::vector<double>* cell_sources)
{
  const auto& grid = lbs_problem.GetGrid();
  const auto& cell_transport_views = lbs_problem.GetCellTransportViews();
  const auto& unit_cell_matrices = lbs_problem.GetUnitCellMatrices();
  const auto phi_group_blocks = phi.GetGroupBlocks(lbs_problem.GetFluxMomentLayout());
  const bool include_delayed_production = UseDelayedNeutronProduction(lbs_problem);
  const bool adjoint = lbs_problem.GetOptions().adjoint;

  const auto first_grp = 0;
  const auto last_grp = lbs_problem.GetNumGroups() - 1;

  // Production per unit flux in source group g', summed over destination groups g. It depends
  // only on the XS, so it is formed once per XS in this call rather than at every node. It is
  // not kept across calls, so XS scaling and changed problem options apply to the next call.
  std::unordered_map<const MultiGroupXS*, std::vector<double>> production_by_xs;

  // Loop over local cells
  double local_production = 0.0;
  for (const auto& cell : grid->GetLocalCells())
  {
    const auto& transport_view = cell_transport_views[cell->local_id];
    const auto& cell_matrices = unit_cell_matrices[cell->local_id];

    // Obtain xs
    const auto& xs = transport_view.GetXS();
    if (not xs.IsFissionable())
      continue;

    const auto [entry, inserted] = production_by_xs.try_emplace(&xs, last_grp + 1, 0.0);
    auto& production = entry->second;
    if (inserted)
    {
      const auto& F = xs.GetProductionMatrix(adjoint);
      for (unsigned int g = first_grp; g <= last_grp; ++g)
        for (unsigned int gp = first_grp; gp <= last_grp; ++gp)
          production[gp] += F[g][gp];

      // When delayed-neutron data is included, the production matrix is prompt-only and delayed
      // production is added separately. If the production matrix changes to include delayed
      // production, adjust this sum to prevent double counting. In adjoint mode F is transposed,
      // and so is the delayed production.
      if (include_delayed_production)
        for (unsigned int gp = first_grp; gp <= last_grp; ++gp)
          for (unsigned int g = first_grp; g <= last_grp; ++g)
            production[gp] += adjoint ? ComputeDelayedFissionProduction(xs, gp, g)
                                      : ComputeDelayedFissionProduction(xs, g, gp);
    }

    // Loop over nodes
    double cell_production = 0.0;
    const int num_nodes = transport_view.GetNumNodes();
    for (int i = 0; i < num_nodes; ++i)
    {
      const double IntV_ShapeI = cell_matrices.intV_shapeI(i);

      for (unsigned int gp = first_grp; gp <= last_grp; ++gp)
      {
        const double value =
          production[gp] * phi_group_blocks[gp][transport_view.MapBlockDOF(i, 0, gp)] * IntV_ShapeI;
        local_production += value;
        cell_production += value;
      }
    } // for node
    if (cell_sources)
      cell_sources->push_back(cell_production);
  } // for cell

  // Report a physical rate: curvilinear unit integrals omit the angular extent (2*pi in RZ).
  local_production *= IntegralMeasureScale(grid->GetCoordinateSystem());

  // Allreduce global production
  double global_production = 0.0;
  mpi_comm.all_reduce(local_production, global_production, mpi::op::sum<double>());

  return global_production;
}

} // namespace

double
ComputeFissionProduction(const LBSProblem& lbs_problem,
                         const GroupsetBlockedSpan<const double>& phi)
{
  return ComputeFissionProductionImpl(lbs_problem, phi, nullptr);
}

double
ComputeParticleInventory(const LBSProblem& lbs_problem, std::span<const double> phi)
{
  OpenSnLogicalErrorIf(phi.size() != lbs_problem.GetPhiNewLocal().Size(),
                       "ComputeParticleInventory size mismatch.");
  const auto& grid = lbs_problem.GetGrid();
  const auto& cell_transport_views = lbs_problem.GetCellTransportViews();
  const auto& unit_cell_matrices = lbs_problem.GetUnitCellMatrices();
  const auto num_groups = lbs_problem.GetNumGroups();

  double local_inventory = 0.0;
  for (const auto& cell : grid->GetLocalCells())
  {
    const auto& transport_view = cell_transport_views[cell->local_id];
    const auto& intV_shapeI = unit_cell_matrices[cell->local_id].intV_shapeI;
    const auto& inv_vel = transport_view.GetXS().GetInverseVelocity();
    for (int i = 0; i < transport_view.GetNumNodes(); ++i)
      for (unsigned int g = 0; g < num_groups; ++g)
        local_inventory += inv_vel[g] * intV_shapeI(i) * phi[transport_view.MapDOF(i, 0, g)];
  }
  local_inventory *= IntegralMeasureScale(grid->GetCoordinateSystem());

  double global_inventory = 0.0;
  mpi_comm.all_reduce(local_inventory, global_inventory, mpi::op::sum<double>());
  return global_inventory;
}

double
ComputeFissionProduction(const LBSProblem& lbs_problem, std::span<const double> phi)
{
  return ComputeFissionProduction(
    lbs_problem, GroupsetBlockedSpan<const double>(phi, lbs_problem.GetFluxMomentLayout()));
}

std::vector<double>
ComputeNormalizedCellFissionSources(const LBSProblem& lbs_problem,
                                    const GroupsetBlockedSpan<const double>& phi)
{
  std::vector<double> sources;
  ComputeFissionProductionImpl(lbs_problem, phi, &sources);
  // The sources are divided by their own global sum, not by the physical production, which also
  // holds the curvilinear angular extent. They then sum to one in every geometry and at every flux
  // scale. Dividing each source avoids the overflow of 1 / sum for a subnormal sum.
  double local_sum = 0.0;
  for (const auto value : sources)
    local_sum += value;
  double global_sum = 0.0;
  mpi_comm.all_reduce(local_sum, global_sum, mpi::op::sum<double>());
  OpenSnLogicalErrorIf(not std::isfinite(global_sum) or global_sum <= 0.0,
                       "Normalized cell fission sources require a positive, finite global fission "
                       "production.");
  for (auto& value : sources)
    value /= global_sum;
  return sources;
}

std::vector<double>
ComputeNormalizedCellFissionSources(const LBSProblem& lbs_problem, std::span<const double> phi)
{
  OpenSnLogicalErrorIf(phi.size() != lbs_problem.GetFluxMomentLayout().GetStorageSize(),
                       "Fission-source flux vector size does not match the problem.");
  return ComputeNormalizedCellFissionSources(
    lbs_problem, GroupsetBlockedSpan<const double>(phi, lbs_problem.GetFluxMomentLayout()));
}

double
ComputeMinoritySignFissionFraction(const LBSProblem& lbs_problem,
                                   const GroupsetBlockedSpan<const double>& phi)
{
  std::vector<double> sources;
  ComputeFissionProductionImpl(lbs_problem, phi, &sources);
  double local_sums[2] = {0.0, 0.0};
  for (const auto value : sources)
    local_sums[value < 0.0 ? 1 : 0] += std::fabs(value);
  double global_sums[2] = {0.0, 0.0};
  mpi_comm.all_reduce(local_sums, 2, global_sums, mpi::op::sum<double>());
  const double total = global_sums[0] + global_sums[1];
  return total > 0.0 ? std::min(global_sums[0], global_sums[1]) / total : 0.0;
}

LargestKEigenvalueCheck
CheckLargestKEigenvalue(const LBSProblem& lbs_problem,
                        const GroupsetBlockedSpan<const double>& phi,
                        const double k_eff)
{
  // A flux is unresolved if it is at most this fraction of the average flux.
  constexpr double unresolved_fraction = 1.0e-6;
  // The eigenvalue of the unresolved part must be below k_eff by this fraction, which is much
  // larger than the error of a converged k_eff. Without it, round-off decides for a part whose own
  // eigenvalue equals k_eff. It applies to fission only, because a part without fission has no
  // eigenvalue, however little it absorbs.
  constexpr double margin = 1.0e-3;
  // Each iteration follows the unresolved neutrons through one more collision.
  constexpr int max_iterations = 100;

  const auto& cell_transport_views = lbs_problem.GetCellTransportViews();
  const auto& unit_cell_matrices = lbs_problem.GetUnitCellMatrices();
  const auto phi_group_blocks = phi.GetGroupBlocks(lbs_problem.GetFluxMomentLayout());
  const auto& local_cells = lbs_problem.GetGrid()->GetLocalCells();
  const unsigned int num_groups = lbs_problem.GetNumGroups();

  // The magnitude of the flux and the volume of all cells.
  double local_sums[2] = {0.0, 0.0};
  for (const auto& cell : local_cells)
  {
    const auto& transport_view = cell_transport_views[cell->local_id];
    const auto& intV_shapeI = unit_cell_matrices[cell->local_id].intV_shapeI;
    for (int i = 0; i < transport_view.GetNumNodes(); ++i)
    {
      local_sums[1] += intV_shapeI(i);
      for (unsigned int g = 0; g < num_groups; ++g)
        local_sums[0] +=
          intV_shapeI(i) * std::fabs(phi_group_blocks[g][transport_view.MapBlockDOF(i, 0, g)]);
    }
  }
  double global_sums[2] = {0.0, 0.0};
  mpi_comm.all_reduce(local_sums, 2, global_sums, mpi::op::sum<double>());
  const double threshold = unresolved_fraction * global_sums[0] / global_sums[1];

  // The different combinations of a material and its unresolved groups.
  std::set<std::pair<const MultiGroupXS*, std::vector<unsigned int>>> unresolved_parts;
  bool negative_flux = false;
  for (const auto& cell : local_cells)
  {
    const auto& transport_view = cell_transport_views[cell->local_id];
    std::vector<unsigned int> groups;
    for (unsigned int g = 0; g < num_groups; ++g)
    {
      bool unresolved = false;
      for (int i = 0; i < transport_view.GetNumNodes(); ++i)
      {
        const double value = phi_group_blocks[g][transport_view.MapBlockDOF(i, 0, g)];
        unresolved = unresolved or not(value > threshold);
        negative_flux = negative_flux or value < -threshold;
      }
      if (unresolved)
        groups.push_back(g);
    }
    if (not groups.empty())
      unresolved_parts.emplace(&transport_view.GetXS(), std::move(groups));
  }

  // A collision in group gp of a material emits neutrons into group g by scattering and by fission,
  // with the fission neutrons divided by (1 - margin) k_eff. The adjoint problem has the same
  // eigenvalues, so the forward data serve both modes. The emissions are read from the cross
  // sections each time. A table of them would take the square of the number of groups for each
  // material. ForEachEmission calls visit(gp, g, neutrons, fission) for the scattering and for the
  // fission from gp into g, for each pair of unresolved groups of a part. The neutrons are per
  // unit flux, not yet divided by the total cross section of gp.
  const bool delayed_production = UseDelayedNeutronProduction(lbs_problem);
  const double fission_scale = 1.0 / ((1.0 - margin) * k_eff);
  std::vector<char> in_part(num_groups, 0);
  const auto ForEachEmission =
    [&](const MultiGroupXS& xs, const std::vector<unsigned int>& groups, const auto& visit)
  {
    for (const auto g : groups)
      in_part[g] = 1;
    const auto& transfer = xs.GetTransferMatrices(false);
    for (const auto g : groups)
    {
      if (not transfer.empty())
        for (const auto& [_, gp, value] : transfer.front().Row(g))
          if (gp < num_groups and in_part[gp] != 0 and value != 0.0)
            visit(static_cast<unsigned int>(gp), g, value, false);
      if (xs.IsFissionable())
        for (const auto gp : groups)
        {
          double production = xs.GetProductionMatrix(false)[g][gp];
          if (delayed_production)
            production += ComputeDelayedFissionProduction(xs, g, gp);
          if (production != 0.0)
            visit(gp, g, fission_scale * production, true);
        }
    }
    for (const auto g : groups)
      in_part[g] = 0;
  };

  // Only groups that fission neutrons can reach and from which they can cause fission again can
  // belong to a chain reaction. The others, such as groups that only scatter, sustain nothing. Both
  // sets grow by one collision per pass. The last entry of the reduced vector is the negative-flux
  // flag.
  std::vector<int> reached(2 * static_cast<std::size_t>(num_groups) + 1, 0);
  for (std::size_t size = 0;;)
  {
    std::vector<int> local_reached(reached);
    local_reached.back() = negative_flux ? 1 : 0;
    for (const auto& [xs, groups] : unresolved_parts)
      ForEachEmission(*xs,
                      groups,
                      [&](const unsigned int gp, const unsigned int g, double, const bool fission)
                      {
                        if (fission or reached[gp] != 0)
                          local_reached[g] = 1;
                        if (fission or reached[num_groups + g] != 0)
                          local_reached[num_groups + gp] = 1;
                      });
    mpi_comm.all_reduce(local_reached, reached, mpi::op::max<int>());
    const auto new_size = static_cast<std::size_t>(std::count(reached.begin(), reached.end(), 1));
    if (new_size == size)
      break;
    size = new_size;
  }
  const auto passed = reached.back() != 0 ? LargestKEigenvalueCheck::PASSED_WITH_NEGATIVE_FLUX
                                          : LargestKEigenvalueCheck::PASSED;
  const auto in_chain = [&](const unsigned int g)
  { return reached[g] != 0 and reached[num_groups + g] != 0; };

  // Iterate on an importance per group.
  std::vector<double> importance(num_groups, 1.0);
  std::vector<double> local_emitted(num_groups);
  std::vector<double> emitted(num_groups);
  std::vector<double> part_emitted(num_groups, 0.0);
  for (int iteration = 0; iteration < max_iterations; ++iteration)
  {
    std::fill(local_emitted.begin(), local_emitted.end(), 0.0);
    for (const auto& [xs, groups] : unresolved_parts)
    {
      ForEachEmission(*xs,
                      groups,
                      [&](const unsigned int gp, const unsigned int g, const double neutrons, bool)
                      {
                        if (in_chain(gp) and in_chain(g))
                          part_emitted[gp] += neutrons * importance[g];
                      });
      for (const auto gp : groups)
      {
        if (part_emitted[gp] != 0.0)
          local_emitted[gp] =
            std::max(local_emitted[gp], part_emitted[gp] / xs->GetSigmaTotal()[gp]);
        part_emitted[gp] = 0.0;
      }
    }
    mpi_comm.all_reduce(
      local_emitted.data(), static_cast<int>(num_groups), emitted.data(), mpi::op::max<double>());
    bool subcritical = true;
    bool finite = true;
    for (unsigned int g = 0; g < num_groups; ++g)
    {
      subcritical = subcritical and emitted[g] <= importance[g];
      importance[g] = 1.0 + emitted[g];
      finite = finite and std::isfinite(importance[g]);
    }
    if (subcritical)
      return passed;
    // The importance of a strongly supercritical part overflows.
    if (not finite)
      break;
  }
  return LargestKEigenvalueCheck::FAILED;
}

double
ComputeFissionSourceRMSChange(const std::vector<double>& previous,
                              const std::vector<double>& current)
{
  OpenSnLogicalErrorIf(previous.size() != current.size(),
                       "Fission-source vectors of successive iterations differ in size.");
  double local_squared = 0.0;
  for (std::size_t i = 0; i < previous.size(); ++i)
    if (previous[i] > 0.0)
    {
      const double relative_change = (current[i] - previous[i]) / previous[i];
      local_squared += relative_change * relative_change;
    }
  double global_squared = 0.0;
  mpi_comm.all_reduce(local_squared, global_squared, mpi::op::sum<double>());
  const auto local_count = static_cast<std::uint64_t>(previous.size());
  std::uint64_t global_count = 0;
  mpi_comm.all_reduce(local_count, global_count, mpi::op::sum<std::uint64_t>());
  if (global_count == 0)
    return 0.0;
  return std::sqrt(global_squared / static_cast<double>(global_count));
}

double
ComputeFissionRate(const LBSProblem& lbs_problem, std::span<const double> phi)
{
  return ComputeFissionRate(
    lbs_problem, GroupsetBlockedSpan<const double>(phi, lbs_problem.GetFluxMomentLayout()));
}

double
ComputeFissionRate(const LBSProblem& lbs_problem, const GroupsetBlockedSpan<const double>& phi)
{

  const auto& grid = lbs_problem.GetGrid();
  const auto& cell_transport_views = lbs_problem.GetCellTransportViews();
  const auto& unit_cell_matrices = lbs_problem.GetUnitCellMatrices();
  const auto phi_group_blocks = phi.GetGroupBlocks(lbs_problem.GetFluxMomentLayout());

  const auto first_grp = 0;
  const auto last_grp = lbs_problem.GetNumGroups() - 1;

  // Loop over local cells
  double local_fission_rate = 0.0;
  for (const auto& cell : grid->GetLocalCells())
  {
    const auto& transport_view = cell_transport_views[cell->local_id];
    const auto& cell_matrices = unit_cell_matrices[cell->local_id];

    // Obtain xs
    const auto& xs = transport_view.GetXS();
    const auto& sigma_f = xs.GetSigmaFission();

    // skip non-fissionable material
    if (not xs.IsFissionable())
      continue;

    // Loop over nodes
    const int num_nodes = transport_view.GetNumNodes();
    for (auto i = 0; i < num_nodes; ++i)
    {
      const double IntV_ShapeI = cell_matrices.intV_shapeI(i);

      // Loop over groups
      for (unsigned int g = first_grp; g <= last_grp; ++g)
        local_fission_rate +=
          sigma_f[g] * phi_group_blocks[g][transport_view.MapBlockDOF(i, 0, g)] * IntV_ShapeI;
    } // for node
  } // for cell

  // Report a physical rate: curvilinear unit integrals omit the angular extent (2*pi in RZ).
  local_fission_rate *= IntegralMeasureScale(grid->GetCoordinateSystem());

  // Allreduce global fission rate
  double global_fission_rate = 0.0;
  mpi_comm.all_reduce(local_fission_rate, global_fission_rate, mpi::op::sum<double>());

  return global_fission_rate;
}

void
ComputePrecursors(LBSProblem& lbs_problem)
{
  // Equilibrium precursor concentrations C_j = gamma_j / lambda_j * sum_g nu_d sigma_f,g phi_g,
  // stored per spatial node like the scalar flux (index node * J + j).
  const auto J = lbs_problem.GetMaxPrecursorsPerMaterial();

  auto& precursor_new_local = lbs_problem.GetPrecursorsNewLocal();
  precursor_new_local.assign(precursor_new_local.size(), 0.0);
  // An adjoint flux has no precursor concentrations: the formula above applies to a forward flux.
  if (lbs_problem.IsAdjoint())
    return;

  const auto& grid = lbs_problem.GetGrid();
  const auto& discretization = lbs_problem.GetSpatialDiscretization();
  const auto& cell_transport_views = lbs_problem.GetCellTransportViews();
  const auto phi_new_local = std::as_const(lbs_problem).GetPhiNewLocal().Data();

  for (const auto& cell : grid->GetLocalCells())
  {
    const auto& transport_view = cell_transport_views[cell->local_id];
    const auto& xs = transport_view.GetXS();
    const auto& precursors = xs.GetPrecursors();
    if (precursors.empty())
      continue;
    const auto& nu_delayed_sigma_f = xs.GetNuDelayedSigmaF();

    for (int i = 0; i < transport_view.GetNumNodes(); ++i)
    {
      double delayed_production = 0.0;
      for (unsigned int g = 0; g < lbs_problem.GetNumGroups(); ++g)
        delayed_production += nu_delayed_sigma_f[g] * phi_new_local[transport_view.MapDOF(i, 0, g)];

      const size_t node_base = discretization.MapDOFLocal(*cell, i) * J;
      for (unsigned int j = 0; j < precursors.size(); ++j)
      {
        const auto& precursor = precursors[j];
        assert(precursor.decay_constant > 0.0 &&
               "ComputePrecursors encountered non-positive precursor decay constant.");
        precursor_new_local[node_base + j] =
          precursor.fractional_yield / precursor.decay_constant * delayed_production;
      }
    } // for node i
  } // for cell
}

} // namespace opensn
