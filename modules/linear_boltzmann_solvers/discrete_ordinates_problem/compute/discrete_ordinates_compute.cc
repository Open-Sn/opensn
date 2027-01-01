// SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/compute/discrete_ordinates_compute.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/csda_utils.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/discrete_ordinates_problem.h"
#include "framework/logging/log.h"
#include "framework/math/spatial_weight_function.h"
#include "framework/runtime.h"
#include "framework/utils/caliper_scopes.h"
#include "framework/utils/error.h"
#include "caliper/cali.h"
#include <algorithm>
#include <array>
#include <cmath>
#include <iomanip>
#include <limits>
#include <sstream>
#include <map>
#include <span>
#include <utility>
#include <unordered_set>

namespace opensn
{
namespace
{

double
ComputeSignedRelativeBalance(const double gain, const double balance)
{
  if (gain != 0.0)
    return balance / gain;

  return balance == 0.0 ? 0.0 : std::copysign(std::numeric_limits<double>::infinity(), balance);
}

/**
 * Integral over boundary face `f` of the incoming angular flux of groupset-local group `g`. The
 * incoming angular flux is the one the last solve recorded (RecordBoundaryInflow()), which is what
 * its sweeps used and so matches their outflow tallies. Without a record, it is read from the
 * boundary as it is now, except that with source moments the sweeps apply no boundary source, so
 * a boundary that is not reflecting contributes zero.
 */
double
GetInflow(const DiscreteOrdinatesProblem& do_problem,
          const Cell& cell,
          const CellMapping& cell_mapping,
          const CellFace& face,
          const std::shared_ptr<AngularQuadrature> quadrature,
          SweepBoundary& boundary,
          unsigned int f,
          int gs_id,
          unsigned int g)
{
  const auto& fe_vals = do_problem.GetUnitCellMatrices().at(cell.local_id);
  const auto& int_f_shape_i = fe_vals.intS_shapeI[f];
  const unsigned int num_face_nodes = cell_mapping.GetNumFaceNodes(f);
  const size_t num_angles = quadrature->GetNumAngles();
  const bool has_record = do_problem.HasBoundaryInflow();

  // A mixed angular flux makes the caller throw after its reduction, so the inflow is not needed.
  // A step that failed while recording may also have left the record incomplete.
  if (do_problem.IsAngularFluxMixed())
    return 0.0;
  if (not has_record and do_problem.GetOptions().use_src_moments and not boundary.IsReflecting())
    return 0.0;

  double inflow = 0.0;
  for (size_t n = 0; n < num_angles; ++n)
  {
    const auto& omega = quadrature->GetOmega(n);
    const auto& weight = quadrature->GetWeight(n);
    const double mu = omega.Dot(face.normal);

    if (mu >= 0.0)
      continue;

    for (unsigned int fi = 0; fi < num_face_nodes; ++fi)
    {
      const unsigned int i = cell_mapping.MapFaceNode(f, fi);
      double psi_inc = 0.0;
      if (has_record)
        psi_inc = do_problem.GetBoundaryInflow(
          static_cast<unsigned int>(gs_id), cell.local_id, f, fi, static_cast<unsigned int>(n), g);
      else
      {
        const double* psi_ptr = boundary.PsiIncoming(cell.local_id, f, fi, n, gs_id, g);
        psi_inc = (psi_ptr != nullptr) ? *psi_ptr : 0.0;
      }
      inflow += mu * weight * int_f_shape_i(i) * psi_inc;
    }
  }

  return inflow;
}

/**
 * Throws on every rank if the flag that ends `global` after a sum reduction shows that the stored
 * angular flux mixes two time levels on any rank (IsAngularFluxMixed()).
 */
void
CheckLeakageAngularFluxNotMixed(const std::vector<double>& global)
{
  OpenSnInvalidArgumentIf(
    global.back() > 0.0,
    "ComputeLeakage: a time step failed after its sweeps began to overwrite the angular flux, so "
    "the stored solution mixes two time levels. Complete a solve before computing the leakage.");
}

/**
 * The absorption rate that closes the particle balance of the adjoint problem. The adjoint
 * equation scatters with the transposed transfer matrix, so the rate removed from group g summed
 * over groups is sigma_t[g] minus the column-g sum of the transposed P0 transfer matrix. That is
 * the forward scattering into g, not the forward scattering out of g that defines sigma_a.
 *
 * With the particle types of a problem (problem_types non-empty), only the entries whose row and
 * column groups have the same species are subtracted; a transfer between species is a gain of the
 * receiving species. Groups beyond the problem's take the material's own particle types.
 */
std::vector<double>
ComputeAdjointAbsorption(const MultiGroupXS& xs, const std::vector<ParticleType>& problem_types)
{
  auto sigma_a = xs.GetSigmaTotal();
  if (xs.GetTransferMatrices(false).empty())
    return sigma_a;

  const auto& transfer_matrices = xs.GetTransferMatrices(true);
  OpenSnLogicalErrorIf(transfer_matrices.empty(),
                       "ComputeBalanceTable: adjoint transfer matrices were not built.");

  const auto& S0 = transfer_matrices.front();
  if (problem_types.empty())
  {
    for (size_t row = 0; row < S0.GetNumRows(); ++row)
    {
      const auto& cols = S0.rowI_indices[row];
      const auto& vals = S0.rowI_values[row];
      for (size_t t = 0; t < cols.size(); ++t)
        sigma_a.at(cols[t]) -= vals[t];
    }
    return sigma_a;
  }

  const auto& xs_types = xs.GetParticleTypes();
  const auto species = [&](const size_t g)
  {
    if (g < problem_types.size())
      return problem_types[g];
    return g < xs_types.size() ? xs_types[g] : ParticleType::UNKNOWN;
  };
  for (size_t row = 0; row < S0.GetNumRows(); ++row)
  {
    const auto& cols = S0.rowI_indices[row];
    const auto& vals = S0.rowI_values[row];
    for (size_t t = 0; t < cols.size(); ++t)
      if (species(row) == species(cols[t]))
        sigma_a.at(cols[t]) -= vals[t];
  }
  return sigma_a;
}

/// The rates of one particle species that ComputeBalanceTable sums over the local cells.
struct SpeciesRates
{
  double absorption = 0.0;
  double production = 0.0;
  double in_flow = 0.0;
  double out_flow = 0.0;
  double net_in_flow = 0.0;
  double transfer = 0.0;
  double annihilation = 0.0;
  double inactive_transfer = 0.0;
  double initial_inventory = 0.0;
  double final_inventory = 0.0;
  double csda_particle_deposition = 0.0;
  double csda_energy_collision_loss = 0.0;
  double csda_energy_continuous_loss = 0.0;
  double csda_energy_production = 0.0;
  double csda_energy_in_flow = 0.0;
  double csda_energy_out_flow = 0.0;
  double csda_energy_net_in_flow = 0.0;
  double csda_energy_transfer = 0.0;
  double csda_energy_annihilation = 0.0;
};

/// Every rate of SpeciesRates, in the order in which the reduction over the ranks packs and unpacks
/// them, and whether it takes the integral measure scale. The CSDA rates do not, as their totals.
constexpr std::array species_rates = {std::pair{&SpeciesRates::absorption, true},
                                      std::pair{&SpeciesRates::production, true},
                                      std::pair{&SpeciesRates::in_flow, true},
                                      std::pair{&SpeciesRates::out_flow, true},
                                      std::pair{&SpeciesRates::net_in_flow, true},
                                      std::pair{&SpeciesRates::transfer, true},
                                      std::pair{&SpeciesRates::annihilation, true},
                                      std::pair{&SpeciesRates::inactive_transfer, true},
                                      std::pair{&SpeciesRates::initial_inventory, true},
                                      std::pair{&SpeciesRates::final_inventory, true},
                                      std::pair{&SpeciesRates::csda_particle_deposition, false},
                                      std::pair{&SpeciesRates::csda_energy_collision_loss, false},
                                      std::pair{&SpeciesRates::csda_energy_continuous_loss, false},
                                      std::pair{&SpeciesRates::csda_energy_production, false},
                                      std::pair{&SpeciesRates::csda_energy_in_flow, false},
                                      std::pair{&SpeciesRates::csda_energy_out_flow, false},
                                      std::pair{&SpeciesRates::csda_energy_net_in_flow, false},
                                      std::pair{&SpeciesRates::csda_energy_transfer, false},
                                      std::pair{&SpeciesRates::csda_energy_annihilation, false}};
static_assert(species_rates.size() * sizeof(double) == sizeof(SpeciesRates));

/// The transfers of one material between groups of different species. Entry [s][h] of a rate is
/// the sum of the P0 transfers from group h into the groups of species s, and is zero for the
/// species of group h.
struct CrossSpeciesTransfers
{
  /// Transfers with the P0 matrix of the problem's mode.
  std::vector<std::vector<double>> particles;
  /// Transfers with the forward P0 matrix, times the midpoint energy of the receiving group; empty
  /// without CSDA.
  std::vector<std::vector<double>> energy;
};

/**
 * Sums the P0 transfers S0 (rows are the receiving groups) between groups of different species by
 * receiving species and source group. group_species gives the species index of each simulated
 * group; transfers from or into other groups are left out. A transfer is multiplied by the entry of
 * its receiving group in weights, if any.
 */
std::vector<std::vector<double>>
SumCrossSpeciesTransfers(const SparseMatrix& S0,
                         const std::vector<size_t>& group_species,
                         const size_t num_species,
                         const std::vector<double>& weights = {})
{
  const size_t num_groups = group_species.size();
  std::vector<std::vector<double>> sums(num_species, std::vector<double>(num_groups, 0.0));
  for (size_t row = 0; row < std::min<size_t>(S0.GetNumRows(), num_groups); ++row)
    for (const auto& [_, h, value] : S0.Row(row))
      if (h < num_groups and group_species[h] != group_species[row])
        sums[group_species[row]][h] += weights.empty() ? value : weights[row] * value;
  return sums;
}

} // namespace

BalanceTable
ComputeBalanceTable(DiscreteOrdinatesProblem& do_problem,
                    double scaling_factor,
                    const std::vector<double>* initial_phi,
                    const std::vector<double>* final_phi)
{
  // The species tables use the problem's particle-species map, which a material reloaded after
  // initialization may no longer match. The check is collective, so a failure on one rank is
  // raised on every rank before the barrier below.
  do_problem.CheckParticleTypesCurrent();

  opensn::mpi_comm.barrier();
  do_problem.PublishOutflowForHost();

  const auto& grid = do_problem.GetGrid();
  const auto& discretization = do_problem.GetSpatialDiscretization();
  const auto& phi_new_vector = std::as_const(do_problem.GetPhiNewLocal());
  const auto phi_new_local = phi_new_vector.Data();
  const auto& groupsets = do_problem.GetGroupsets();
  auto active_set_source_fn = do_problem.GetActiveSetSourceFunction();
  const auto& cell_transport_views = do_problem.GetCellTransportViews();
  const auto& cell_outflow_views = do_problem.GetCellOutflowViews();
  const auto& unit_cell_matrices = do_problem.GetUnitCellMatrices();
  const auto& sweep_boundaries = do_problem.GetSweepBoundaries();
  const auto& block_id_to_xs_map = do_problem.GetBlockID2XSMap();
  const auto num_groups = do_problem.GetNumGroups();
  const auto& options = do_problem.GetOptions();
  const auto energy = options.csda_enabled
                        ? MultiGroupXS::ResolveEnergyGroupStructure(block_id_to_xs_map, num_groups)
                        : EnergyGroupStructure{};
  const auto& phi_e_new_local = do_problem.GetPhiENewLocal();
  const auto time_dependent = do_problem.IsTimeDependent();
  const auto dt = time_dependent ? do_problem.GetTimeStep() : 0.0;
  const auto& psi_local = std::as_const(do_problem).GetPsiNewLocal();

  // The boundary inflow is the one the last solve recorded, which is what its sweeps used and so
  // matches their outflow tallies, with the boundary types of that solve. Without a record, the
  // boundaries are read as they are now, and with source moments the sweeps applied no boundary
  // source. A rank with a mixed angular flux skips the record, which a step that failed while
  // recording may have left incomplete.
  const bool use_record = do_problem.HasBoundaryInflow() and not do_problem.IsAngularFluxMixed();
  const auto IsReflecting = [&](const uint64_t bid)
  {
    return use_record ? do_problem.GetBoundaryInflowType(bid) == LBSBoundaryType::REFLECTING
                      : sweep_boundaries.at(bid)->IsReflecting();
  };
  const bool boundary_sources_suppressed = not use_record and options.use_src_moments;

  // Adjoint absorption per cross-section object, built on first use.
  const bool adjoint = do_problem.IsAdjoint();
  std::map<const MultiGroupXS*, std::vector<double>> adjoint_sigma_a;

  // A problem whose groups have particle types also accumulates the rates of each species, in the
  // group order of first appearance, and the transfers into each species from the others.
  const auto& particle_types = do_problem.GetParticleTypes();
  const bool typed =
    std::any_of(particle_types.begin(),
                particle_types.end(),
                [](const ParticleType type) { return type != ParticleType::UNKNOWN; });
  const std::vector<ParticleType> no_particle_types;
  std::vector<ParticleType> species_types;
  std::vector<size_t> group_species;
  if (typed)
  {
    OpenSnLogicalErrorIf(particle_types.size() != num_groups,
                         "ComputeBalanceTable: the problem's particle types must have one entry "
                         "per group.");
    group_species.resize(num_groups);
    for (unsigned int g = 0; g < num_groups; ++g)
    {
      OpenSnLogicalErrorIf(particle_types[g] == ParticleType::UNKNOWN,
                           "ComputeBalanceTable: group " + std::to_string(g) +
                             " has no particle species in a problem with particle types.");
      const auto it = std::find(species_types.begin(), species_types.end(), particle_types[g]);
      group_species[g] = static_cast<size_t>(it - species_types.begin());
      if (it == species_types.end())
        species_types.push_back(particle_types[g]);
    }
  }
  std::vector<SpeciesRates> local_species(species_types.size());

  // Adds the value of group g to a local total and, with particle types, to the same rate of the
  // group's species.
  const auto Tally =
    [&](double& total, double SpeciesRates::* rate, const unsigned int g, const double value)
  {
    total += value;
    if (typed)
      local_species[group_species[g]].*rate += value;
  };

  // The cross-species transfers per cross-section object, built on first use.
  std::map<const MultiGroupXS*, CrossSpeciesTransfers> cross_species_transfers;

  // Material source production. The sources are built with the source function, which is
  // flexible, and which adds only to its groupset's block. So the sources of one groupset at a time
  // are built in a buffer of one block, and the problem's source moments are left untouched. The
  // production uses only the scalar moment of the source.
  double local_production = 0.0;
  double local_csda_energy_production = 0.0;
  {
    std::vector<double> block_src;
    std::vector<std::span<double>> src_blocks(phi_new_vector.GetNumBlocks());
    for (const auto& groupset : groupsets)
    {
      const auto block = do_problem.GetFluxBlock(groupset);
      block_src.assign(phi_new_vector.GetBlockSize(block), 0.0);
      std::fill(src_blocks.begin(), src_blocks.end(), std::span<double>());
      src_blocks[block] = block_src;
      active_set_source_fn(groupset,
                           GroupsetBlockedSpan<double>(src_blocks),
                           phi_new_vector.ConstBlocks(),
                           APPLY_FIXED_SOURCES | APPLY_AGS_FISSION_SOURCES |
                             APPLY_WGS_FISSION_SOURCES | APPLY_PREVIOUS_PRECURSOR_SOURCES);
      const auto offset = phi_new_vector.GetBlockOffset(block);
      for (const auto& cell : grid->GetLocalCells())
      {
        const auto& transport_view = cell_transport_views[cell->local_id];
        const auto& IntV_shapeI = unit_cell_matrices[cell->local_id].intV_shapeI;
        const size_t num_nodes = transport_view.GetNumNodes();
        for (size_t i = 0; i < num_nodes; ++i)
          for (auto g = groupset.first_group; g <= groupset.last_group; ++g)
          {
            // The first-collision source of an uncollided flux is passed in the source moments,
            // which this does not include. The uncollided source rate counts it.
            const auto imap = transport_view.MapDOF(i, 0, g);
            const double q_0g = block_src[imap - offset];
            Tally(local_production, &SpeciesRates::production, g, q_0g * IntV_shapeI(i));
            if (options.csda_enabled)
              Tally(local_csda_energy_production,
                    &SpeciesRates::csda_energy_production,
                    g,
                    energy.centers[g] * q_0g * IntV_shapeI(i));
          }
      }
    }
  }

  // Absorption accounts for all material groups. If the solve stops earlier, scattering out
  // of the modeled interval has no matching source. Use the same P0 orientation as the solve.
  std::map<const MultiGroupXS*, std::vector<double>> inactive_transfer;
  for (const auto& [block_id, xs] : block_id_to_xs_map)
  {
    if (xs->GetNumGroups() <= num_groups or inactive_transfer.contains(xs.get()))
      continue;

    auto& rate = inactive_transfer[xs.get()];
    rate.assign(num_groups, 0.0);
    const auto& scatter = xs->GetTransferMatrices(adjoint);
    if (not scatter.empty())
    {
      const auto& S0 = scatter.front();
      for (size_t to = num_groups; to < S0.GetNumRows(); ++to)
        for (const auto& [_, from, value] : S0.Row(to))
          if (from < num_groups)
            rate[from] += value;
    }
  }
  double local_inactive_transfer = 0.0;

  // With particle types, the absorption of the balance counts a transfer into an omitted group of
  // another species, as one into a simulated group, as a loss of the sending species. Only the
  // transfers into omitted groups that it does not count are the sending species' inactive
  // transfer. The others are netted out of the total absorption, which keeps its meaning, since the
  // total inactive transfer counts every transfer into an omitted group. The split follows the
  // absorption: MultiGroupXS::ComputeAbsorption with the material's particle types in forward mode,
  // ComputeAdjointAbsorption with the problem's in adjoint mode.
  std::map<const MultiGroupXS*, std::pair<std::vector<double>, std::vector<double>>>
    inactive_transfer_by_kind;
  if (typed)
    for (const auto& entry : inactive_transfer)
    {
      const MultiGroupXS* xs_ptr = entry.first;
      auto& [not_absorbed, absorbed] = inactive_transfer_by_kind[xs_ptr];
      not_absorbed.assign(num_groups, 0.0);
      absorbed.assign(num_groups, 0.0);
      const auto& scatter = xs_ptr->GetTransferMatrices(adjoint);
      if (scatter.empty())
        continue;
      const auto& xs_types = xs_ptr->GetParticleTypes();
      const bool xs_typed =
        std::any_of(xs_types.begin(),
                    xs_types.end(),
                    [](const ParticleType type) { return type != ParticleType::UNKNOWN; });
      const auto omitted_type = [&xs_types](const size_t h)
      { return h < xs_types.size() ? xs_types[h] : ParticleType::UNKNOWN; };
      const auto& S0 = scatter.front();
      for (size_t to = num_groups; to < S0.GetNumRows(); ++to)
        for (const auto& [_, from, value] : S0.Row(to))
        {
          if (from >= num_groups)
            continue;
          const bool same = adjoint ? omitted_type(to) == particle_types[from]
                                    : (not xs_typed or omitted_type(to) == omitted_type(from));
          (same ? not_absorbed : absorbed)[from] += value;
        }
    }
  double local_inactive_transfer_absorbed = 0.0;

  // Compute absorption, material-source and in-flow
  double local_out_flow = 0.0;
  double local_in_flow = 0.0;
  double local_net_in_flow = 0.0;
  double local_absorption = 0.0;
  double local_initial = 0.0;
  double local_final = 0.0;
  double local_csda_particle_deposition = 0.0;
  double local_csda_energy_collision_loss = 0.0;
  double local_csda_energy_continuous_loss = 0.0;
  double local_csda_energy_in_flow = 0.0;
  double local_csda_energy_out_flow = 0.0;
  double local_csda_energy_net_in_flow = 0.0;

  // CSDA per-material data, built once on the first local cell of each block.
  struct CSDAMaterialData
  {
    std::vector<std::pair<unsigned int, unsigned int>> charged_ranges;
    std::vector<double> delta_e;
    std::vector<double> collision_loss_coeff;
  };
  std::map<unsigned int, CSDAMaterialData> csda_material_data;
  const auto GetCSDAMaterialData = [&](const unsigned int block_id) -> const CSDAMaterialData&
  {
    if (const auto it = csda_material_data.find(block_id); it != csda_material_data.end())
      return it->second;

    auto& data = csda_material_data[block_id];
    const auto& xs = *block_id_to_xs_map.at(block_id);
    OpenSnLogicalErrorIf(xs.GetSigmaTotal().size() != num_groups,
                         "CSDA energy balance requires one total cross section per group.");
    data.collision_loss_coeff = xs.ComputeCollisionEnergyLossCoefficients(energy);
    const auto& stopping_power = xs.GetStoppingPower();
    if (not stopping_power.empty())
    {
      data.charged_ranges = xs.GetStoppingPowerGroupRanges();
      data.delta_e = energy.widths;
    }
    return data;
  };

  for (const auto& cell : grid->GetLocalCells())
  {
    const auto& cell_mapping = discretization.GetCellMapping(*cell);
    const auto& transport_view = cell_transport_views[cell->local_id];
    const auto& outflow_view = cell_outflow_views[cell->local_id];
    const auto& fe_intgrl_values = unit_cell_matrices[cell->local_id];
    const size_t num_nodes = transport_view.GetNumNodes();
    const auto& IntV_shapeI = fe_intgrl_values.intV_shapeI;
    const auto& IntS_shapeI = fe_intgrl_values.intS_shapeI;
    const auto& xs_data = block_id_to_xs_map.at(cell->block_id);
    const bool compute_csda_energy_balance = options.csda_enabled;
    const CSDAMaterialData* csda_data =
      compute_csda_energy_balance ? &GetCSDAMaterialData(cell->block_id) : nullptr;

    // Inflow: This is essentially an integration over all faces, all angles, and all groups. For
    // non-reflective boundaries, only the cosines that are negative are added to the inflow
    // integral. For reflective boundaries, it is expected that, upon convergence, inflow = outflow
    // (within numerical tolerances set by the user).
    for (int f = 0; f < cell->faces.size(); ++f)
    {
      const auto& face = cell->faces[f];

      if (not face.has_neighbor) // Boundary face
      {
        const auto& bndry = sweep_boundaries.at(face.neighbor_id);

        if (IsReflecting(face.neighbor_id))
        {
          for (unsigned int g = 0; g < num_groups; ++g)
          {
            const double outflow = outflow_view.Get(f, g);
            Tally(local_in_flow, &SpeciesRates::in_flow, g, outflow);
            if (compute_csda_energy_balance)
              Tally(local_csda_energy_in_flow,
                    &SpeciesRates::csda_energy_in_flow,
                    g,
                    energy.centers[g] * outflow);
          }
        }
        else if (not boundary_sources_suppressed)
        {
          for (const auto& groupset : groupsets)
          {
            for (size_t n = 0; n < groupset.quadrature->GetNumAngles(); ++n)
            {
              const auto& omega = groupset.quadrature->GetOmega(n);
              const double wt = groupset.quadrature->GetWeight(n);
              const double mu = omega.Dot(face.normal);

              if (mu < 0.0)
              {
                for (int fi = 0; fi < face.vertex_ids.size(); ++fi)
                {
                  const int i = cell_mapping.MapFaceNode(f, fi);
                  const auto& IntFi_shapeI = IntS_shapeI[f](i);

                  for (unsigned int gsg = 0; gsg < groupset.GetNumGroups(); ++gsg)
                  {
                    const auto g = groupset.first_group + gsg;
                    double psi = 0.0;
                    if (use_record)
                      psi = do_problem.GetBoundaryInflow(groupset.id,
                                                         cell->local_id,
                                                         static_cast<unsigned int>(f),
                                                         static_cast<unsigned int>(fi),
                                                         static_cast<unsigned int>(n),
                                                         gsg);
                    else
                    {
                      const double* incoming =
                        bndry->PsiIncoming(cell->local_id, f, fi, n, groupset.id, gsg);
                      psi = incoming != nullptr ? *incoming : 0.0;
                    }
                    const double inflow = -mu * wt * psi * IntFi_shapeI;
                    Tally(local_in_flow, &SpeciesRates::in_flow, g, inflow);
                    Tally(local_net_in_flow, &SpeciesRates::net_in_flow, g, inflow);
                    if (compute_csda_energy_balance)
                    {
                      const double energy_inflow = energy.centers[g] * inflow;
                      Tally(local_csda_energy_in_flow,
                            &SpeciesRates::csda_energy_in_flow,
                            g,
                            energy_inflow);
                      Tally(local_csda_energy_net_in_flow,
                            &SpeciesRates::csda_energy_net_in_flow,
                            g,
                            energy_inflow);
                    }
                  } // for group
                } // for fi
              } // if mu < 0
            } // for n
          } // for groupset
        } // if reflecting boundary
      } // if boundary
    } // for f

    // Report the gross outflow on every boundary. Reflecting faces have zero net current.
    for (size_t f = 0; f < cell->faces.size(); ++f)
      if (not cell->faces[f].has_neighbor)
      {
        const bool reflecting = IsReflecting(cell->faces[f].neighbor_id);
        for (unsigned int g = 0; g < num_groups; ++g)
        {
          const double outflow = outflow_view.Get(f, g);
          Tally(local_out_flow, &SpeciesRates::out_flow, g, outflow);
          if (not reflecting)
            Tally(local_net_in_flow, &SpeciesRates::net_in_flow, g, -outflow);
          if (compute_csda_energy_balance)
          {
            const double energy_outflow = energy.centers[g] * outflow;
            Tally(
              local_csda_energy_out_flow, &SpeciesRates::csda_energy_out_flow, g, energy_outflow);
            if (not reflecting)
              Tally(local_csda_energy_net_in_flow,
                    &SpeciesRates::csda_energy_net_in_flow,
                    g,
                    -energy_outflow);
          }
        }
      }

    // Absorption and sources
    const auto& xs = transport_view.GetXS();
    if (adjoint and not adjoint_sigma_a.contains(&xs))
      adjoint_sigma_a[&xs] =
        ComputeAdjointAbsorption(xs, typed ? particle_types : no_particle_types);
    const auto& sigma_a = adjoint ? adjoint_sigma_a.at(&xs) : xs.GetSigmaAbsorption();
    const auto transfer = inactive_transfer.find(&xs);
    const auto transfer_by_kind = inactive_transfer_by_kind.find(&xs);
    const auto& inv_vel = xs.GetInverseVelocity();
    const auto& stopping_power = xs_data->GetStoppingPower();
    for (size_t i = 0; i < num_nodes; ++i)
    {
      for (unsigned int g = 0; g < num_groups; ++g)
      {
        auto imap = transport_view.MapDOF(i, 0, g);
        double phi_0g = phi_new_local[imap];
        Tally(local_absorption, &SpeciesRates::absorption, g, sigma_a[g] * phi_0g * IntV_shapeI(i));
        if (transfer != inactive_transfer.end())
          local_inactive_transfer += transfer->second[g] * phi_0g * IntV_shapeI(i);
        if (transfer_by_kind != inactive_transfer_by_kind.end())
        {
          const auto& [not_absorbed, absorbed] = transfer_by_kind->second;
          local_species[group_species[g]].inactive_transfer +=
            not_absorbed[g] * phi_0g * IntV_shapeI(i);
          local_inactive_transfer_absorbed += absorbed[g] * phi_0g * IntV_shapeI(i);
        }
      } // for g
    } // for i

    // Transfers into each species from the groups of the other species. The sending species'
    // absorption already counts them as a loss.
    const CrossSpeciesTransfers* species_transfers = nullptr;
    if (typed and not xs.GetTransferMatrices(false).empty())
    {
      const auto [it, first_use] = cross_species_transfers.try_emplace(&xs);
      species_transfers = &it->second;
      if (first_use)
      {
        it->second.particles = SumCrossSpeciesTransfers(
          xs.GetTransferMatrices(adjoint).front(), group_species, species_types.size());
        if (compute_csda_energy_balance)
          it->second.energy = SumCrossSpeciesTransfers(xs.GetTransferMatrices(false).front(),
                                                       group_species,
                                                       species_types.size(),
                                                       energy.centers);
      }
      for (size_t s = 0; s < species_types.size(); ++s)
        for (size_t i = 0; i < num_nodes; ++i)
          for (unsigned int g = 0; g < num_groups; ++g)
            local_species[s].transfer += species_transfers->particles[s][g] *
                                         phi_new_local[transport_view.MapDOF(i, 0, g)] *
                                         IntV_shapeI(i);
    }

    // Annihilation photons of positrons slowing down through the cutoff, as emitted in the solve.
    const auto& annihilations = do_problem.GetCSDAAnnihilations();
    for (size_t a = 0; a < annihilations.size(); ++a)
      for (size_t i = 0; i < num_nodes; ++i)
      {
        const double emitted =
          do_problem.GetCSDAAnnihilationSource()[a][discretization.MapDOFLocal(*cell, i)] *
          IntV_shapeI(i);
        local_production += emitted;
        local_csda_energy_production += energy.centers[annihilations[a].photon_group] * emitted;
        // Per species, the photons are a transfer from the positrons into the photon group. The
        // positrons that emit them are deposited at the cutoff.
        if (typed)
        {
          auto& rates = local_species[group_species[annihilations[a].photon_group]];
          rates.annihilation += emitted;
          rates.csda_energy_annihilation += energy.centers[annihilations[a].photon_group] * emitted;
        }
      }

    if (compute_csda_energy_balance)
    {
      const auto& collision_loss_coeff = csda_data->collision_loss_coeff;
      for (size_t i = 0; i < num_nodes; ++i)
        for (unsigned int g = 0; g < num_groups; ++g)
        {
          const auto imap = transport_view.MapDOF(i, 0, g);
          Tally(local_csda_energy_collision_loss,
                &SpeciesRates::csda_energy_collision_loss,
                g,
                collision_loss_coeff[g] * phi_new_local[imap] * IntV_shapeI(i));
        }

      // The collision loss coefficients count a transfer into a group of another species as
      // energy lost at the receiving group's midpoint energy. Per species, that energy leaves the
      // sending species and is a gain of the receiving one, as in the particle balance. The forward
      // P0 matrix gives the energy, as in the coefficients.
      if (species_transfers)
        for (size_t s = 0; s < species_types.size(); ++s)
          for (size_t i = 0; i < num_nodes; ++i)
            for (unsigned int g = 0; g < num_groups; ++g)
            {
              const double energy_transfer = species_transfers->energy[s][g] *
                                             phi_new_local[transport_view.MapDOF(i, 0, g)] *
                                             IntV_shapeI(i);
              local_species[group_species[g]].csda_energy_collision_loss += energy_transfer;
              local_species[s].csda_energy_transfer += energy_transfer;
            }
    }

    if (options.csda_enabled)
    {
      if (not stopping_power.empty())
      {
        const auto& delta_e = csda_data->delta_e;
        double cell_volume = 0.0;
        for (size_t i = 0; i < num_nodes; ++i)
          cell_volume += IntV_shapeI(i);

        if (cell_volume > 0.0)
        {
          const size_t cell_g_offset = cell->local_id * static_cast<size_t>(num_groups);
          for (const auto& [g_begin, g_end] : csda_data->charged_ranges)
          {
            for (unsigned int g = g_begin; g < g_end; ++g)
            {
              double phi_integral = 0.0;
              for (size_t i = 0; i < num_nodes; ++i)
              {
                const auto imap = transport_view.MapDOF(i, 0, g);
                phi_integral += IntV_shapeI(i) * phi_new_local[imap];
              }
              const double phi_avg = phi_integral / cell_volume;
              const double Sg = stopping_power[g];
              const double energy_space_current =
                Sg * (phi_avg / delta_e[g] - phi_e_new_local[cell_g_offset + g]);
              const bool is_terminal_group = (g + 1 == g_end);
              const double next_energy = is_terminal_group ? 0.0 : energy.centers[g + 1];
              const double edge_energy_loss = energy.centers[g] - next_energy;

              Tally(local_csda_energy_continuous_loss,
                    &SpeciesRates::csda_energy_continuous_loss,
                    g,
                    edge_energy_loss * energy_space_current * cell_volume);

              if (is_terminal_group)
                Tally(local_csda_particle_deposition,
                      &SpeciesRates::csda_particle_deposition,
                      g,
                      energy_space_current * cell_volume);
            }
          }
        }
      }
    }

    if (time_dependent and initial_phi != nullptr and final_phi != nullptr)
    {
      for (size_t i = 0; i < num_nodes; ++i)
        for (unsigned int g = 0; g < num_groups; ++g)
        {
          const auto imap = transport_view.MapDOF(i, 0, g);
          const double val = inv_vel[g] * IntV_shapeI(i);
          Tally(local_initial, &SpeciesRates::initial_inventory, g, val * (*initial_phi)[imap]);
          Tally(local_final, &SpeciesRates::final_inventory, g, val * (*final_phi)[imap]);
        }
    }
    else if (time_dependent)
    {
      for (const auto& groupset : groupsets)
      {
        const auto& quad = groupset.quadrature;
        const auto num_angles = quad->GetNumAngles();
        const auto first_grp = groupset.first_group;
        const auto num_gs_groups = groupset.GetNumGroups();
        for (size_t i = 0; i < num_nodes; ++i)
        {
          for (unsigned int gsg = 0; gsg < num_gs_groups; ++gsg)
          {
            // Between time steps the stored angular flux is the state at the current time, so
            // the initial and final inventories are equal.
            double phi = 0.0;
            for (size_t n = 0; n < num_angles; ++n)
            {
              const auto c = cell->local_id;
              const auto d = static_cast<std::uint32_t>(n);
              const auto node = static_cast<std::uint32_t>(i);
              phi += quad->GetWeight(n) * psi_local.Get(c, d, groupset.id, gsg, node);
            }

            const auto g = first_grp + gsg;
            const double val = inv_vel[g] * IntV_shapeI(i);
            Tally(local_initial, &SpeciesRates::initial_inventory, g, val * phi);
            Tally(local_final, &SpeciesRates::final_inventory, g, val * phi);
          }
        }
      }
    }
  } // for cell

  // The materials are rank-local objects, so the libraries of some ranks only can have omitted
  // groups. The reductions below need the same entries on every rank.
  bool has_inactive_transfer = not inactive_transfer.empty();
  mpi_comm.all_reduce(has_inactive_transfer, mpi::op::logical_or<bool>());

  // Reduce net boundary current separately so large reflected partial currents cannot hide
  // smaller source, absorption, or non-reflecting boundary contributions.
  std::vector<double> local_balance_table = {
    local_absorption, local_production, local_in_flow, local_out_flow, local_net_in_flow};
  if (time_dependent)
  {
    local_balance_table.push_back(local_initial);
    local_balance_table.push_back(local_final);
  }
  if (has_inactive_transfer)
    local_balance_table.push_back(local_inactive_transfer);
  // Report physical rates: curvilinear unit integrals omit the angular extent (2*pi in RZ).
  const double measure_scale = IntegralMeasureScale(grid->GetCoordinateSystem());
  for (auto& value : local_balance_table)
    value *= measure_scale;
  auto table_size = static_cast<int>(local_balance_table.size());

  // Compute global balance
  std::vector<double> global_balance_table(table_size, 0.0);
  mpi_comm.all_reduce(
    local_balance_table.data(), table_size, global_balance_table.data(), mpi::op::sum<double>());
  double global_absorption = global_balance_table.at(0);
  double global_production = global_balance_table.at(1);
  double global_in_flow = global_balance_table.at(2);
  double global_out_flow = global_balance_table.at(3);
  double global_net_in_flow = global_balance_table.at(4);
  std::optional<double> uncollided_outflow_rate;
  if (do_problem.HasUncollidedFlux())
  {
    uncollided_outflow_rate = do_problem.GetUncollidedOutflowRate();
    global_production += do_problem.GetUncollidedSourceRate();
    global_out_flow += do_problem.GetUncollidedOutflowRate();
    global_net_in_flow -= do_problem.GetUncollidedOutflowRate();
  }
  global_production *= scaling_factor;

  // Species rates. The total absorption is net of the cross-species transfers, so the totals keep
  // their meaning.
  std::vector<SpeciesBalanceTable> species_tables;
  if (typed)
  {
    std::vector<double> local_species_table;
    local_species_table.reserve(species_rates.size() * local_species.size() + 1);
    for (const auto& rates : local_species)
      for (const auto& [rate, scaled] : species_rates)
        local_species_table.push_back(scaled ? rates.*rate * measure_scale : rates.*rate);
    local_species_table.push_back(local_inactive_transfer_absorbed * measure_scale);
    std::vector<double> global_species_table(local_species_table.size(), 0.0);
    mpi_comm.all_reduce(local_species_table.data(),
                        static_cast<int>(local_species_table.size()),
                        global_species_table.data(),
                        mpi::op::sum<double>());

    // The uncollided source and outflow of each species, from the file's rates by group. They
    // are global and, as in the totals, not scaled by the integral measure.
    std::vector<double> uncollided_source(species_types.size(), 0.0);
    std::vector<double> uncollided_outflow(species_types.size(), 0.0);
    if (do_problem.HasUncollidedFlux())
    {
      const auto& source_by_group = do_problem.GetUncollidedSourceRateByGroup();
      const auto& outflow_by_group = do_problem.GetUncollidedOutflowRateByGroup();
      OpenSnLogicalErrorIf(source_by_group.size() != num_groups or
                             outflow_by_group.size() != num_groups,
                           "ComputeBalanceTable: the uncollided rates by group must have one "
                           "entry per group in a problem with particle types.");
      for (unsigned int g = 0; g < num_groups; ++g)
      {
        uncollided_source[group_species[g]] += source_by_group[g];
        uncollided_outflow[group_species[g]] += outflow_by_group[g];
      }
    }

    // The species that receive annihilation photons.
    std::vector<bool> has_annihilation_photons(species_types.size(), false);
    for (const auto& annihilation : do_problem.GetCSDAAnnihilations())
      has_annihilation_photons[group_species[annihilation.photon_group]] = true;

    double global_transfer = 0.0;
    for (size_t s = 0; s < species_types.size(); ++s)
    {
      SpeciesRates rates;
      for (size_t r = 0; r < species_rates.size(); ++r)
        rates.*species_rates[r].first = global_species_table[species_rates.size() * s + r];
      SpeciesBalanceTable species_table;
      species_table.particle_type = species_types[s];
      species_table.absorption_rate = rates.absorption;
      double production = rates.production;
      double outflow = rates.out_flow;
      double net_in_flow = rates.net_in_flow;
      if (do_problem.HasUncollidedFlux())
      {
        // As in the totals: the uncollided source is production and its outflow leaves.
        production += uncollided_source[s];
        outflow += uncollided_outflow[s];
        net_in_flow -= uncollided_outflow[s];
        species_table.uncollided_outflow_rate = uncollided_outflow[s];
      }
      species_table.production_rate = production * scaling_factor;
      species_table.inflow_rate = rates.in_flow;
      species_table.outflow_rate = outflow;
      // The annihilation photons are a transfer into the species that receives them (photons).
      // The total counts them in production, so they take its scaling factor.
      const double p0_transfer = rates.transfer;
      const double annihilation = rates.annihilation * scaling_factor;
      species_table.cross_species_transfer_rate = p0_transfer + annihilation;
      if (has_annihilation_photons[s])
        species_table.annihilation_photon_rate = annihilation;
      species_table.balance = (species_table.production_rate - species_table.absorption_rate) +
                              net_in_flow + species_table.cross_species_transfer_rate;
      if (has_inactive_transfer)
      {
        species_table.inactive_transfer_rate = rates.inactive_transfer;
        species_table.balance -= species_table.inactive_transfer_rate.value();
      }
      if (time_dependent)
      {
        // The same inventory terms as the total, from the species' own groups.
        const double initial_inventory = rates.initial_inventory;
        const double final_inventory = rates.final_inventory;
        const double predicted_change = dt * species_table.balance;
        const double actual_change = final_inventory - initial_inventory;
        species_table.initial_inventory = initial_inventory;
        species_table.final_inventory = final_inventory;
        species_table.predicted_inventory_change = predicted_change;
        species_table.actual_inventory_change = actual_change;
        species_table.inventory_residual = actual_change - predicted_change;
      }
      if (options.csda_enabled)
      {
        // The CSDA balances of the total, with the species' cross-species transfers as a gain in
        // the residual. The denominator takes their magnitude: transfers with negative entries
        // (CEPXS) can make a species' net transfer negative.
        const double deposition = rates.csda_particle_deposition;
        const double energy_collision_loss = rates.csda_energy_collision_loss;
        const double energy_continuous_loss = rates.csda_energy_continuous_loss;
        const double energy_production = rates.csda_energy_production * scaling_factor;
        const double energy_in_flow = rates.csda_energy_in_flow;
        const double energy_out_flow = rates.csda_energy_out_flow;
        const double energy_net_in_flow = rates.csda_energy_net_in_flow;
        const double energy_transfer = rates.csda_energy_transfer;
        const double energy_annihilation = rates.csda_energy_annihilation * scaling_factor;
        species_table.csda_particle_deposition_rate = deposition;
        species_table.csda_particle_balance =
          ComputeSignedRelativeBalance(species_table.production_rate + species_table.inflow_rate +
                                         std::abs(species_table.cross_species_transfer_rate),
                                       species_table.balance - deposition);
        species_table.csda_energy_production_rate = energy_production;
        species_table.csda_energy_inflow_rate = energy_in_flow;
        species_table.csda_energy_outflow_rate = energy_out_flow;
        species_table.csda_energy_collision_loss_rate = energy_collision_loss;
        species_table.csda_energy_continuous_loss_rate = energy_continuous_loss;
        species_table.csda_energy_cross_species_transfer_rate =
          energy_transfer + energy_annihilation;
        if (has_annihilation_photons[s])
          species_table.csda_energy_annihilation_photon_rate = energy_annihilation;
        species_table.csda_energy_balance = ComputeSignedRelativeBalance(
          energy_production + energy_in_flow +
            std::abs(species_table.csda_energy_cross_species_transfer_rate.value()),
          (energy_production - energy_collision_loss - energy_continuous_loss) +
            energy_net_in_flow + species_table.csda_energy_cross_species_transfer_rate.value());
      }
      // The total counts the annihilation photons in production, so only the P0 transfers are
      // netted out of its absorption.
      global_transfer += p0_transfer;
      species_tables.push_back(species_table);
    }
    global_absorption -= global_transfer;
    // Transfers into omitted groups of other species: in the species' absorption and in the total
    // inactive transfer.
    if (has_inactive_transfer)
      global_absorption -= global_species_table.back();
  }

  std::optional<double> inactive_transfer_rate;
  if (has_inactive_transfer)
    inactive_transfer_rate = global_balance_table.back();
  const double global_balance = (global_production - global_absorption) + global_net_in_flow -
                                inactive_transfer_rate.value_or(0.0);
  double global_initial = 0.0;
  double global_final = 0.0;
  double global_csda_particle_deposition = 0.0;
  double global_csda_energy_collision_loss = 0.0;
  double global_csda_energy_continuous_loss = 0.0;
  double global_csda_energy_production = 0.0;
  double global_csda_energy_in_flow = 0.0;
  double global_csda_energy_out_flow = 0.0;
  std::optional<double> csda_particle_deposition_rate;
  std::optional<double> csda_particle_balance;
  std::optional<double> csda_energy_production_rate;
  std::optional<double> csda_energy_inflow_rate;
  std::optional<double> csda_energy_outflow_rate;
  std::optional<double> csda_energy_balance;

  if (options.csda_enabled)
  {
    mpi_comm.all_reduce(
      &local_csda_particle_deposition, 1, &global_csda_particle_deposition, mpi::op::sum<double>());

    std::vector<double> local_csda_energy_balance_table = {local_csda_energy_collision_loss,
                                                           local_csda_energy_continuous_loss,
                                                           local_csda_energy_production,
                                                           local_csda_energy_in_flow,
                                                           local_csda_energy_out_flow,
                                                           local_csda_energy_net_in_flow};
    std::vector<double> global_csda_energy_balance_table(local_csda_energy_balance_table.size(),
                                                         0.0);
    mpi_comm.all_reduce(local_csda_energy_balance_table.data(),
                        static_cast<int>(local_csda_energy_balance_table.size()),
                        global_csda_energy_balance_table.data(),
                        mpi::op::sum<double>());
    global_csda_energy_collision_loss = global_csda_energy_balance_table.at(0);
    global_csda_energy_continuous_loss = global_csda_energy_balance_table.at(1);
    global_csda_energy_production = global_csda_energy_balance_table.at(2);
    global_csda_energy_in_flow = global_csda_energy_balance_table.at(3);
    global_csda_energy_out_flow = global_csda_energy_balance_table.at(4);

    global_csda_energy_production *= scaling_factor;
    const double global_csda_energy_net_in_flow = global_csda_energy_balance_table.at(5);
    csda_particle_deposition_rate = global_csda_particle_deposition;
    csda_particle_balance = global_balance - global_csda_particle_deposition;
    csda_energy_balance = (global_csda_energy_production - global_csda_energy_collision_loss -
                           global_csda_energy_continuous_loss) +
                          global_csda_energy_net_in_flow;
    csda_particle_balance = ComputeSignedRelativeBalance(global_production + global_in_flow,
                                                         csda_particle_balance.value());
    csda_energy_balance = ComputeSignedRelativeBalance(
      global_csda_energy_production + global_csda_energy_in_flow, csda_energy_balance.value());
    csda_energy_production_rate = global_csda_energy_production;
    csda_energy_inflow_rate = global_csda_energy_in_flow;
    csda_energy_outflow_rate = global_csda_energy_out_flow;
  }

  if (time_dependent)
  {
    global_initial = global_balance_table.at(5);
    global_final = global_balance_table.at(6);

    // Rates are evaluated at the problem's current state and time. TransientSolver passes the
    // theta-centered state, for which the theta scheme balances exactly. Sources and boundaries
    // that switch on or off inside the step are evaluated at that single time, not averaged.
    const double predicted_inventory_change = dt * global_balance;
    const double actual_inventory_change = global_final - global_initial;
    const double inventory_residual = actual_inventory_change - predicted_inventory_change;
    BalanceTable table{global_absorption,
                       global_production,
                       global_in_flow,
                       global_out_flow,
                       global_balance,
                       csda_particle_deposition_rate,
                       csda_particle_balance,
                       csda_energy_production_rate,
                       csda_energy_inflow_rate,
                       csda_energy_outflow_rate,
                       csda_energy_balance,
                       global_initial,
                       global_final,
                       predicted_inventory_change,
                       actual_inventory_change,
                       inventory_residual,
                       uncollided_outflow_rate,
                       inactive_transfer_rate};
    table.species = std::move(species_tables);
    opensn::mpi_comm.barrier();
    return table;
  }

  BalanceTable table{global_absorption,
                     global_production,
                     global_in_flow,
                     global_out_flow,
                     global_balance,
                     csda_particle_deposition_rate,
                     csda_particle_balance,
                     csda_energy_production_rate,
                     csda_energy_inflow_rate,
                     csda_energy_outflow_rate,
                     csda_energy_balance,
                     std::nullopt,
                     std::nullopt,
                     std::nullopt,
                     std::nullopt,
                     std::nullopt,
                     uncollided_outflow_rate,
                     inactive_transfer_rate};
  table.species = std::move(species_tables);
  opensn::mpi_comm.barrier();
  return table;
}

void
LogBalanceTable(const BalanceTable& table, const double dt)
{
  std::string inactive_line;
  if (table.inactive_transfer_rate.has_value())
  {
    std::ostringstream line;
    line << std::setprecision(6) << std::scientific
         << " Inactive transfer rate      = " << table.inactive_transfer_rate.value() << "\n";
    inactive_line = line.str();
  }
  if (table.initial_inventory.has_value())
  {
    log.Log() << "\nTimestep balance (dt = " << std::setprecision(6) << std::fixed << dt << "):\n"
              << std::setprecision(6) << std::scientific
              << " Production rate             = " << table.production_rate << "\n"
              << " In-flow rate                = " << table.inflow_rate << "\n"
              << " Absorption rate             = " << table.absorption_rate << "\n"
              << " Out-flow rate               = " << table.outflow_rate << "\n"
              << inactive_line << " Balance                     = " << table.balance << "\n"
              << " Initial inventory           = " << table.initial_inventory.value() << "\n"
              << " Final inventory             = " << table.final_inventory.value_or(0.0) << "\n"
              << " Predicted inventory change  = " << table.predicted_inventory_change.value_or(0.0)
              << "\n"
              << " Actual inventory change     = " << table.actual_inventory_change.value_or(0.0)
              << "\n"
              << " Inventory residual          = " << table.inventory_residual.value_or(0.0)
              << "\n\n";
  }
  else if (table.csda_particle_balance.has_value() and table.csda_energy_balance.has_value())
  {
    log.Log() << "\nCSDA balance:\n"
              << std::setprecision(6) << std::scientific
              << " CSDA particle balance = " << table.csda_particle_balance.value() << "\n"
              << " CSDA energy balance   = " << table.csda_energy_balance.value() << "\n\n";
  }
  else
  {
    log.Log() << "\nBalance table:\n"
              << std::setprecision(6) << std::scientific
              << " Absorption rate             = " << table.absorption_rate << "\n"
              << " Production rate             = " << table.production_rate << "\n"
              << " In-flow rate                = " << table.inflow_rate << "\n"
              << " Out-flow rate               = " << table.outflow_rate << "\n";
    if (table.uncollided_outflow_rate.has_value())
      log.Log() << "  of which uncollided        = " << table.uncollided_outflow_rate.value()
                << "\n";
    log.Log() << inactive_line << " Balance                     = " << table.balance << "\n\n";
  }

  for (const auto& species : table.species)
  {
    log.Log() << "\nBalance table, " << ParticleTypeName(species.particle_type) << ":\n"
              << std::setprecision(6) << std::scientific
              << " Absorption rate             = " << species.absorption_rate << "\n"
              << " Production rate             = " << species.production_rate << "\n"
              << " In-flow rate                = " << species.inflow_rate << "\n"
              << " Out-flow rate               = " << species.outflow_rate << "\n";
    // As in the total, the uncollided part of the out-flow follows it.
    if (species.uncollided_outflow_rate.has_value())
      log.Log() << std::setprecision(6) << std::scientific
                << "  of which uncollided        = " << species.uncollided_outflow_rate.value()
                << "\n";
    log.Log() << std::setprecision(6) << std::scientific
              << " Cross-species transfer rate = " << species.cross_species_transfer_rate << "\n";
    // The annihilation photons, part of the transfer, follow it.
    if (species.annihilation_photon_rate.has_value())
      log.Log() << std::setprecision(6) << std::scientific
                << "  of which annihilation      = " << species.annihilation_photon_rate.value()
                << "\n";
    if (species.inactive_transfer_rate.has_value())
      log.Log() << std::setprecision(6) << std::scientific
                << " Inactive transfer rate      = " << species.inactive_transfer_rate.value()
                << "\n";
    // As in the total, the balance without CSDA deposition is not reported with CSDA.
    if (not species.csda_particle_balance.has_value())
      log.Log() << std::setprecision(6) << std::scientific
                << " Balance                     = " << species.balance << "\n";
    if (species.initial_inventory.has_value())
      log.Log() << std::setprecision(6) << std::scientific
                << " Initial inventory           = " << species.initial_inventory.value() << "\n"
                << " Final inventory             = " << species.final_inventory.value_or(0.0)
                << "\n"
                << " Predicted inventory change  = "
                << species.predicted_inventory_change.value_or(0.0) << "\n"
                << " Actual inventory change     = "
                << species.actual_inventory_change.value_or(0.0) << "\n"
                << " Inventory residual          = " << species.inventory_residual.value_or(0.0)
                << "\n";
    if (species.csda_particle_balance.has_value() and species.csda_energy_balance.has_value())
      log.Log() << std::setprecision(6) << std::scientific
                << " CSDA particle balance       = " << species.csda_particle_balance.value()
                << "\n"
                << " CSDA energy balance         = " << species.csda_energy_balance.value() << "\n";
    log.Log() << "\n";
  }
}

void
ComputeBalance(DiscreteOrdinatesProblem& do_problem, double scaling_factor)
{
  CaliperPhaseScope cali_post_phase("Post", CaliperPostPhaseDepth());
  CALI_CXX_MARK_SCOPE("Balance");

  const auto table = ComputeBalanceTable(do_problem, scaling_factor);
  LogBalanceTable(table, do_problem.IsTimeDependent() ? do_problem.GetTimeStep() : 0.0);
}

std::vector<double>
ComputeLeakage(DiscreteOrdinatesProblem& do_problem,
               const unsigned int groupset_id,
               const uint64_t boundary_id)
{
  OpenSnInvalidArgumentIf(groupset_id >= do_problem.GetNumGroupsets(),
                          "ComputeLeakage: groupset " + std::to_string(groupset_id) +
                            " does not exist.");
  do_problem.PublishOutflowForHost();

  const auto& grid = do_problem.GetGrid();
  const auto& sdm = do_problem.GetSpatialDiscretization();
  const auto& groupset = do_problem.GetGroupset(groupset_id);
  do_problem.SynchronizeCBCDReflectingFlux(groupset.id, std::span(&boundary_id, 1));
  const auto& cell_transport_views = do_problem.GetCellTransportViews();
  const auto& cell_outflow_views = do_problem.GetCellOutflowViews();
  const auto& sweep_boundaries = do_problem.GetSweepBoundaries();
  const auto& quad = groupset.quadrature;
  const auto num_gs_groups = groupset.GetNumGroups();
  const auto gsi = groupset.first_group;

  std::vector<double> local_leakage(num_gs_groups, 0.0);
  for (const auto& cell : grid->GetLocalCells())
  {
    const auto& transport_view = cell_transport_views[cell->local_id];
    const auto& outflow_view = cell_outflow_views[cell->local_id];
    const auto& cell_mapping = sdm.GetCellMapping(*cell);

    for (unsigned int f = 0; f < cell->faces.size(); ++f)
    {
      const auto& face = cell->faces[f];

      if (not face.has_neighbor && face.neighbor_id == boundary_id)
      {
        auto& bndry = *sweep_boundaries.at(face.neighbor_id);

        for (unsigned int gsg = 0; gsg < num_gs_groups; ++gsg)
        {
          auto g = gsi + gsg;
          local_leakage[gsg] += outflow_view.Get(f, g);
          local_leakage[gsg] +=
            GetInflow(do_problem, *cell, cell_mapping, face, quad, bndry, f, groupset.id, gsg);
        }
      }
    }
  }

  // Report physical rates: curvilinear unit integrals omit the angular extent (2*pi in RZ).
  const double measure_scale = IntegralMeasureScale(grid->GetCoordinateSystem());
  for (auto& value : local_leakage)
    value *= measure_scale;

  // Reduce. The last entry flags a mixed angular flux, which is local, so that every rank learns
  // from the same reduction whether any rank has it.
  local_leakage.push_back(do_problem.IsAngularFluxMixed() ? 1.0 : 0.0);
  std::vector<double> global_leakage(local_leakage.size(), 0.0);
  mpi_comm.all_reduce(local_leakage.data(),
                      static_cast<int>(local_leakage.size()),
                      global_leakage.data(),
                      mpi::op::sum<double>());
  CheckLeakageAngularFluxNotMixed(global_leakage);
  global_leakage.pop_back();

  return global_leakage;
}

std::map<uint64_t, std::vector<double>>
ComputeLeakage(DiscreteOrdinatesProblem& do_problem, const std::vector<uint64_t>& boundary_ids)
{
  const auto& grid = do_problem.GetGrid();
  const auto uniq = grid->GetUniqueBoundaryIDs();
  for (const auto& bid : boundary_ids)
    OpenSnInvalidArgumentIf(std::find(uniq.begin(), uniq.end(), bid) == uniq.end(),
                            "Boundary id " + std::to_string(bid) + " not found on grid.");
  do_problem.PublishOutflowForHost();

  const auto num_groups = do_problem.GetNumGroups();
  const auto& sdm = do_problem.GetSpatialDiscretization();
  const auto& groupsets = do_problem.GetGroupsets();
  const auto& cell_transport_views = do_problem.GetCellTransportViews();
  const auto& cell_outflow_views = do_problem.GetCellOutflowViews();
  const auto& sweep_boundaries = do_problem.GetSweepBoundaries();

  std::map<uint64_t, std::vector<double>> local_leakage;
  for (const auto& bid : boundary_ids)
    local_leakage[bid].assign(num_groups, 0.0);

  const std::unordered_set<uint64_t> requested_ids(boundary_ids.begin(), boundary_ids.end());

  for (const auto& groupset : groupsets)
  {
    do_problem.SynchronizeCBCDReflectingFlux(groupset.id, boundary_ids);
    const auto& quad = groupset.quadrature;

    for (const auto& cell : grid->GetLocalCells())
    {
      const auto& transport_view = cell_transport_views[cell->local_id];
      const auto& outflow_view = cell_outflow_views[cell->local_id];
      const auto& cell_mapping = sdm.GetCellMapping(*cell);

      for (unsigned int f = 0; f < cell->faces.size(); ++f)
      {
        const auto& face = cell->faces[f];

        if (not face.has_neighbor && requested_ids.count(face.neighbor_id))
        {
          auto& bndry = *sweep_boundaries.at(face.neighbor_id);

          for (unsigned int g = 0; g < groupset.GetNumGroups(); ++g)
          {
            auto group_num = groupset.first_group + g;
            local_leakage[face.neighbor_id][group_num] += outflow_view.Get(f, group_num);
            local_leakage[face.neighbor_id][group_num] +=
              GetInflow(do_problem, *cell, cell_mapping, face, quad, bndry, f, groupset.id, g);
          }
        }
      }
    }
  }

  // Serialize in user-requested order
  std::vector<double> local_data;
  local_data.reserve(boundary_ids.size() * num_groups + 1);
  for (const auto& bid : boundary_ids)
  {
    const auto& vec = local_leakage.at(bid);
    local_data.insert(local_data.end(), vec.begin(), vec.end());
  }

  // Report physical rates: curvilinear unit integrals omit the angular extent (2*pi in RZ).
  const double measure_scale = IntegralMeasureScale(grid->GetCoordinateSystem());
  for (auto& value : local_data)
    value *= measure_scale;

  // Reduce. The last entry flags a mixed angular flux, which is local, so that every rank learns
  // from the same reduction whether any rank has it.
  local_data.push_back(do_problem.IsAngularFluxMixed() ? 1.0 : 0.0);
  auto count = static_cast<const int>(local_data.size());
  std::vector<double> global_data(count, 0.0);
  mpi_comm.all_reduce(local_data.data(), count, global_data.data(), mpi::op::sum<double>());
  CheckLeakageAngularFluxNotMixed(global_data);

  // Unpack in user-requested order
  std::map<uint64_t, std::vector<double>> global_leakage;
  for (const auto& bid : boundary_ids)
    global_leakage[bid] = std::vector<double>();

  for (size_t b = 0; b < boundary_ids.size(); ++b)
  {
    auto& vec = global_leakage[boundary_ids[b]];
    vec.reserve(num_groups);
    for (unsigned int g = 0; g < num_groups; ++g)
      vec.push_back(global_data[b * num_groups + g]);
  }

  return global_leakage;
}

} // namespace opensn
