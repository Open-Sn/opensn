// SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#pragma once

#include <cstdint>
#include <map>
#include <optional>
#include <vector>

namespace opensn
{

class Cell;
class DiscreteOrdinatesProblem;
class LBSGroupset;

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
 * Integral over boundary face `face` of `cell` of the incoming current of groupset-local group
 * `gsg` of `groupset`:
 *   sum over directions n with mu_n = Omega_n . n_f < 0 of w_n mu_n sum_i (int_f b_i dA) psi_in(i),
 * with n_f the outward normal and b_i the shape functions of the face nodes. It is not positive
 * when the incoming angular flux is nonnegative. The integral is in the unit measure of the
 * coordinate system: in curvilinear geometry, multiply it by IntegralMeasureScale for a physical
 * rate.
 *
 * psi_in is the incoming angular flux that the last solve recorded (RecordBoundaryInflow()), which
 * is what its sweeps used and so matches their outflow tallies. Without a record it is read from
 * the boundary as it is now, except that with source moments the sweeps apply no boundary source,
 * so a boundary that is not reflecting contributes zero. The integral is zero if the stored angular
 * flux of this rank mixes two time levels (DiscreteOrdinatesProblem::IsAngularFluxMixed()), whose
 * record a failed step may have left incomplete; callers reject that case after their reduction.
 * Local.
 */
double ComputeBoundaryFaceInflow(const DiscreteOrdinatesProblem& do_problem,
                                 const LBSGroupset& groupset,
                                 const Cell& cell,
                                 unsigned int face,
                                 unsigned int gsg);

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
