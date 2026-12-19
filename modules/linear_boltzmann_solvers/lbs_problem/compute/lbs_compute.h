// SPDX-FileCopyrightText: 2025 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#pragma once

#include "modules/linear_boltzmann_solvers/lbs_problem/groupset_blocked_vector.h"
#include <span>
#include <vector>

namespace opensn
{

class LBSProblem;
class MultiGroupXS;

/**
 * Returns true when delayed neutron production contributes to fission sources: the cross
 * sections have delayed-neutron data and options.use_precursors is set. Every solve (steady
 * state, k-eigenvalue and transient) uses the same model.
 */
bool UseDelayedNeutronProduction(const LBSProblem& lbs_problem);

/// Computes the delayed fission production from a source group to a destination group.
double ComputeDelayedFissionProduction(const MultiGroupXS& xs,
                                       unsigned int to_group,
                                       unsigned int from_group);

/**
 * Compute the total fission production in the problem from the flux moments `phi`, given by
 * groupset block. Collective.
 */
double ComputeFissionProduction(const LBSProblem& lbs_problem,
                                const GroupsetBlockedSpan<const double>& phi);

/// ComputeFissionProduction of a whole flux-moment vector `phi` in the problem's layout.
double ComputeFissionProduction(const LBSProblem& lbs_problem, std::span<const double> phi);

/// Global particle inventory, the integral of sum_g phi_g / v_g, of a scalar flux. Collective.
double ComputeParticleInventory(const LBSProblem& lbs_problem, std::span<const double> phi);

/**
 * Global particle inventory of each group, the integral of phi_g / v_g, of a scalar flux. The sum
 * over the groups is ComputeParticleInventory up to rounding. Collective.
 */
std::vector<double> ComputeParticleInventoryByGroup(const LBSProblem& lbs_problem,
                                                    std::span<const double> phi);

/**
 * Fission production of each fissionable local cell divided by the sum of these productions over
 * all ranks, in local cell order. The sources of all ranks sum to one in every coordinate system.
 * `phi` holds the flux moments by groupset block. Collective. Throws if the sum is not positive
 * and finite.
 */
std::vector<double>
ComputeNormalizedCellFissionSources(const LBSProblem& lbs_problem,
                                    const GroupsetBlockedSpan<const double>& phi);

/// ComputeNormalizedCellFissionSources of a whole flux-moment vector `phi` in the problem's layout.
std::vector<double> ComputeNormalizedCellFissionSources(const LBSProblem& lbs_problem,
                                                        std::span<const double> phi);

/**
 * Fraction of the cell fission productions whose sign is the less common one: the smaller of the
 * positive and the negative sums divided by the sum of magnitudes, over all ranks. The fundamental
 * k-eigenvalue mode has one sign everywhere, so a value well above zero means a higher mode. Zero
 * when no cell has fission production. Collective.
 */
double ComputeMinoritySignFissionFraction(const LBSProblem& lbs_problem,
                                          const GroupsetBlockedSpan<const double>& phi);

/**
 * Root-mean-square over all fissionable cells of the relative change from previous to current,
 * two results of ComputeNormalizedCellFissionSources for the same problem. A cell whose previous
 * source is not positive adds nothing to the sum but counts as a cell, as in OpenMOC. Returns zero
 * when no rank has a fissionable cell. Collective.
 */
double ComputeFissionSourceRMSChange(const std::vector<double>& previous,
                                     const std::vector<double>& current);

/**
 * Computes the total fission rate in the problem from the flux moments `phi`, given by groupset
 * block. Collective.
 */
double ComputeFissionRate(const LBSProblem& lbs_problem,
                          const GroupsetBlockedSpan<const double>& phi);

/// ComputeFissionRate of a whole flux-moment vector `phi` in the problem's layout.
double ComputeFissionRate(const LBSProblem& lbs_problem, std::span<const double> phi);

/// Compute the steady state delayed neutron precursor concentrations (zero in adjoint mode).
void ComputePrecursors(LBSProblem& lbs_problem);

} // namespace opensn
