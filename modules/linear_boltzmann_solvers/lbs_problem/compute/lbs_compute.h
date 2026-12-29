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

/// Results of CheckLargestKEigenvalue.
enum class LargestKEigenvalueCheck
{
  PASSED,                    ///< k_eff is the largest eigenvalue.
  PASSED_WITH_NEGATIVE_FLUX, ///< The same, but the proof does not cover a negative flux.
  FAILED                     ///< k_eff may not be the largest eigenvalue.
};

/**
 * Checks whether `k_eff` is the largest eigenvalue, given that `phi` and `k_eff` solve the
 * k-eigenvalue problem.
 *
 * The unresolved part of the problem is the set of cells and groups whose scalar flux at any of
 * the nodes is negative or at most 1e-6 of the average magnitude. If another eigenvalue is larger,
 * the unresolved part sustains at least k_eff on its own. The check passes if that is impossible:
 * with an importance w_g > 0 per group, a collision in any unresolved cell and group gp must emit
 * neutrons with a total importance of at most w_gp, counting only emission into unresolved groups
 * of the cell and dividing fission neutrons by 0.999 k_eff. Leakage only lowers the emission. The
 * importance comes from the iteration w = 1 + T(w), where T(w)_gp is the largest emitted importance
 * over the cells. Groups that cannot belong to a chain of fissions are left out, because they
 * sustain nothing. Because leakage is neglected, the check can fail for the largest eigenvalue.
 *
 * The proof assumes that a nonnegative source gives a nonnegative flux. Discontinuous elements do
 * not guarantee this in optically thick cells. Collective.
 */
LargestKEigenvalueCheck CheckLargestKEigenvalue(const LBSProblem& lbs_problem,
                                                const GroupsetBlockedSpan<const double>& phi,
                                                double k_eff);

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
