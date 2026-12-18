// SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#pragma once

#include "framework/materials/multi_group_xs/multi_group_xs.h"
#include <cstdint>
#include <map>
#include <optional>
#include <vector>

namespace opensn
{

class DiscreteOrdinatesProblem;

/// Balance of one particle species in a problem whose groups have particle types.
struct SpeciesBalanceTable
{
  ParticleType particle_type = ParticleType::UNKNOWN;
  /// Absorption with the absorption cross section of the species' own groups.
  double absorption_rate = 0.0;
  double production_rate = 0.0;
  double inflow_rate = 0.0;
  double outflow_rate = 0.0;
  /// Rate of transfers from groups of other species into the species' groups: the P0 transfers
  /// and, with CSDA positron annihilation, the annihilation photons (annihilation_photon_rate).
  double cross_species_transfer_rate = 0.0;
  /// Annihilation photons emitted into the species' groups by positrons slowing down through the
  /// cutoffs, the part of cross_species_transfer_rate that the total counts in production_rate.
  /// Present when the problem has a CSDA annihilation coupling into a group of the species; it is
  /// 0.0 when no positron slows down through its cutoff.
  std::optional<double> annihilation_photon_rate;
  /// P0 scattering from the species' groups to omitted groups that absorption_rate does not count,
  /// those of the same species; transfers to omitted groups of other species are in
  /// absorption_rate, as to simulated ones. Present when the total inactive_transfer_rate is.
  std::optional<double> inactive_transfer_rate;
  /// production + inflow + cross-species transfer - absorption - outflow, less the inactive
  /// transfer when present.
  double balance = 0.0;
  /// Particles slowing down out of the terminal groups of the species' charged-particle blocks.
  std::optional<double> csda_particle_deposition_rate;
  /// Signed particle residual, balance minus CSDA deposition, divided by production plus boundary
  /// inflow plus the magnitude of the cross-species transfer. Zero gain gives zero for a zero
  /// residual, otherwise signed infinity.
  std::optional<double> csda_particle_balance;
  /// Group-midpoint-energy-weighted volumetric source rate.
  std::optional<double> csda_energy_production_rate;
  /// Group-midpoint-energy-weighted boundary inflow rate.
  std::optional<double> csda_energy_inflow_rate;
  /// Group-midpoint-energy-weighted boundary outflow rate.
  std::optional<double> csda_energy_outflow_rate;
  /// Collision energy loss with the transfers into the species' own groups only: transfers into
  /// groups of other species leave the species with the receiving group's midpoint energy.
  std::optional<double> csda_energy_collision_loss_rate;
  /// CSDA continuous energy loss of the species' charged-particle blocks.
  std::optional<double> csda_energy_continuous_loss_rate;
  /// Transfers from groups of other species into the species' groups, the P0 transfers and the
  /// annihilation photons, each weighted by the midpoint energy of the receiving group.
  std::optional<double> csda_energy_cross_species_transfer_rate;
  /// The annihilation photons of annihilation_photon_rate weighted by the midpoint energy of the
  /// receiving group, the part of csda_energy_cross_species_transfer_rate that the total counts in
  /// csda_energy_production_rate. Present with annihilation_photon_rate.
  std::optional<double> csda_energy_annihilation_photon_rate;
  /// Signed energy residual divided by energy production plus boundary inflow plus the magnitude of
  /// the energy cross-species transfer. Zero gain gives zero for a zero residual, otherwise signed
  /// infinity.
  std::optional<double> csda_energy_balance;
  /// The inventory terms of BalanceTable over the species' own groups, in time-dependent mode; the
  /// predicted change is the timestep times the species' balance, or, for a BDF2 step, theta_n dt
  /// times the species' balance plus w (N_s^n - N_s^{n-1}), with N_s the inventory of the species'
  /// own groups (see TransientSolver::ComputeBalanceTable).
  std::optional<double> initial_inventory;
  std::optional<double> final_inventory;
  std::optional<double> predicted_inventory_change;
  std::optional<double> actual_inventory_change;
  std::optional<double> inventory_residual;
  /// Outflow of the uncollided flux in the species' own groups, which outflow_rate includes, for a
  /// problem with an uncollided flux; the uncollided source in those groups is in production_rate.
  std::optional<double> uncollided_outflow_rate;
};

struct BalanceTable
{
  double absorption_rate = 0.0;
  double production_rate = 0.0;
  double inflow_rate = 0.0;
  double outflow_rate = 0.0;
  double balance = 0.0;
  /// Particles slowing down out of the terminal group of each charged-particle block.
  std::optional<double> csda_particle_deposition_rate;
  /// Signed particle residual divided by production plus boundary inflow.
  /// Zero gain gives zero for a zero residual, otherwise signed infinity.
  std::optional<double> csda_particle_balance;
  /// Group-midpoint-energy-weighted volumetric source rate.
  std::optional<double> csda_energy_production_rate;
  /// Group-midpoint-energy-weighted boundary inflow rate.
  std::optional<double> csda_energy_inflow_rate;
  /// Group-midpoint-energy-weighted boundary outflow rate.
  std::optional<double> csda_energy_outflow_rate;
  /// Signed energy residual divided by energy production plus boundary inflow.
  /// Zero gain gives zero for a zero residual, otherwise signed infinity.
  std::optional<double> csda_energy_balance;
  std::optional<double> initial_inventory;
  std::optional<double> final_inventory;
  std::optional<double> predicted_inventory_change;
  std::optional<double> actual_inventory_change;
  std::optional<double> inventory_residual;
  /// Outflow of the uncollided flux, which outflow_rate includes. Present only for a problem with
  /// an uncollided flux. ComputeLeakage does not include it.
  std::optional<double> uncollided_outflow_rate;
  /// P0 scattering from simulated groups to omitted material groups, when any are omitted.
  std::optional<double> inactive_transfer_rate;
  /**
   * One table per particle species, in the group order of first appearance, for a problem whose
   * groups have particle types; empty otherwise. In a problem with particle types, absorption_rate
   * above is absorption net of the cross-species transfers, the sum of the species absorption rates
   * minus the sum of their cross-species transfer rates less their annihilation photon rates, and
   * minus the transfers into omitted groups of other species, which inactive_transfer_rate counts
   * (inactive_transfer_rate less the sum of the species' inactive transfer rates), so the totals
   * keep their meaning. The annihilation photons, a cross-species transfer of the
   * species that receives them, are production in the total, as without particle types.
   */
  std::vector<SpeciesBalanceTable> species;
};

/**
 * Compute the global particle balance table. Does not log; ComputeBalance prints the table.
 *
 * In time-dependent mode, the initial and final inventories are computed from the angular flux
 * unless initial_phi and final_phi are given, in which case they are computed from those scalar
 * flux vectors.
 */
BalanceTable ComputeBalanceTable(DiscreteOrdinatesProblem& do_problem,
                                 double scaling_factor = 1.0,
                                 const std::vector<double>* initial_phi = nullptr,
                                 const std::vector<double>* final_phi = nullptr);

/**
 * Print a balance table on rank 0. A table with inventory data is printed as a timestep balance
 * for a step of size dt.
 */
void LogBalanceTable(const BalanceTable& table, double dt = 0.0);

/// Compute and print the balance table.
void ComputeBalance(DiscreteOrdinatesProblem& do_problem, double scaling_factor = 1.0);

/**
 * Computes the angular flux based leakage from boundary surfaces.
 * \param do_problem The discrete ordinates problem supplying the current angular flux state.
 * \param groupset_id The groupset for which to compute the leakage.
 * \param boundary_id The boundary id for which to perform the integration.
 *
 * The outgoing current comes from the outflow tallies of the last sweeps. The incoming current is
 * the boundary inflow recorded by the solve that produced the solution (RecordBoundaryInflow())
 * when there is one, and is otherwise read from the sweep boundaries as they are now, with zero for
 * boundaries that are not reflecting when the problem uses source moments. After a time step with
 * theta < 1 the sweeps are at t^{n+theta}, so the leakage is at that time. Collective.
 *
 * \throw std::invalid_argument If the stored angular flux mixes two time levels on any rank
 *        (DiscreteOrdinatesProblem::IsAngularFluxMixed()).
 *
 * \return The leakage as a value. For a problem with an uncollided flux this is the leakage of the
 * collided part alone, since the angular flux holds only that part; the uncollided outflow is the
 * uncollided_outflow_rate of the balance table.
 */
std::vector<double> ComputeLeakage(DiscreteOrdinatesProblem& do_problem,
                                   unsigned int groupset_id,
                                   uint64_t boundary_id);

/**
 * Computes the group-wise angular flux-based leakage from the specified boundaries.
 *
 * \param do_problem The discrete ordinates problem supplying the current angular flux state.
 * \param boundary_ids The boundary ids to compute leakages on.
 *
 * The outgoing current comes from the outflow tallies of the last sweeps. The incoming current is
 * the boundary inflow recorded by the solve that produced the solution (RecordBoundaryInflow())
 * when there is one, and is otherwise read from the sweep boundaries as they are now, with zero for
 * boundaries that are not reflecting when the problem uses source moments. After a time step with
 * theta < 1 the sweeps are at t^{n+theta}, so the leakage is at that time. Collective.
 *
 * \throw std::invalid_argument If a boundary id is not on the grid, or if the stored angular flux
 *        mixes two time levels on any rank (DiscreteOrdinatesProblem::IsAngularFluxMixed()).
 *
 * \return A map of boundary ids to group-wise leakages. For a problem with an uncollided flux these
 * are the leakages of the collided part alone, since the angular flux holds only that part; the
 * uncollided outflow is the uncollided_outflow_rate of the balance table.
 */
std::map<uint64_t, std::vector<double>> ComputeLeakage(DiscreteOrdinatesProblem& do_problem,
                                                       const std::vector<uint64_t>& boundary_ids);

} // namespace opensn
