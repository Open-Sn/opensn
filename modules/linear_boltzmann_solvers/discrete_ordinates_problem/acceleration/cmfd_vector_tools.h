// SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#pragma once

#include <cstddef>
#include <span>
#include <utility>
#include <vector>

namespace opensn
{
/// Global relative L2 balance residual, scaled before squaring to avoid underflow/overflow.
/// An absent source or nonfinite balance is not converged and returns infinity.
double CMFDRelativeBalanceResidual(const std::vector<std::pair<double, double>>& residual_rhs);

class CMFDCoarseMesh;
class DiscreteOrdinatesProblem;

/**
 * Restrict the scalar flux moments from the transport grid to coarse-cell volume averages.
 */
std::vector<double> CMFDRestrictScalarFlux(const DiscreteOrdinatesProblem& do_problem,
                                           unsigned int first_group,
                                           unsigned int num_groups,
                                           unsigned int group_aggregation_size,
                                           const CMFDCoarseMesh& coarse_mesh,
                                           std::span<const double> phi);
std::vector<double> CMFDRestrictScalarFlux(const DiscreteOrdinatesProblem& do_problem,
                                           unsigned int first_group,
                                           unsigned int num_groups,
                                           const CMFDCoarseMesh& coarse_mesh,
                                           std::span<const double> phi);

/**
 * Count the coarse values whose prolongation ratio would not preserve the sign of the fine flux.
 *
 * CMFDProlongateScalarFluxRatio scales the fine flux of each coarse cell and coarse group by
 * `coarse_phi_new / coarse_phi_old`, or by one where the old value is negligible. A negative or
 * non-finite ratio would change the sign of, or destroy, the fine flux it scales. A zero ratio
 * sets the fine flux to zero, which is the coarse solution of a source-free region that no face
 * couples to the rest of the problem.
 *
 * \param coarse_phi_old Coarse scalar flux before the correction.
 * \param coarse_phi_new Corrected coarse scalar flux.
 * \return The number of local coarse values with a negative or non-finite ratio.
 * \throw std::invalid_argument If the two vectors differ in size.
 */
std::size_t CMFDCountSignChangingRatios(const std::vector<double>& coarse_phi_old,
                                        const std::vector<double>& coarse_phi_new);

/**
 * Scale fine scalar-flux moments by coarse-cell, coarse-group ratios.
 */
void CMFDProlongateScalarFluxRatio(const DiscreteOrdinatesProblem& do_problem,
                                   unsigned int first_group,
                                   unsigned int num_groups,
                                   unsigned int group_aggregation_size,
                                   const CMFDCoarseMesh& coarse_mesh,
                                   const std::vector<double>& coarse_phi_old,
                                   const std::vector<double>& coarse_phi_new,
                                   std::span<double> phi);

} // namespace opensn
