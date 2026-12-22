// SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#pragma once

#include <petscsystypes.h>
#include <cstddef>
#include <map>
#include <span>
#include <string>
#include <utility>
#include <vector>

namespace opensn
{
/**
 * Check the send and receive totals of a CMFD record exchange before packing any data.
 * records maps destination rank to record count. width is the largest number of values
 * sent together per record in either direction. Collective. Throws std::logic_error on
 * every rank for invalid destinations, zero width or counts beyond the MPI int limit.
 */
void CMFDCheckExchangeSize(const std::map<int, std::size_t>& records,
                           std::size_t width,
                           const std::string& operation);

/// Global relative L2 balance residual, scaled before squaring to avoid underflow/overflow.
/// An absent source or nonfinite balance is not converged and returns infinity.
double CMFDRelativeBalanceResidual(const std::vector<std::pair<double, double>>& residual_rhs);

class CMFDCoarseMesh;
class DiscreteOrdinatesProblem;

/// Number of entries of each local row of a coarse matrix, in the columns of the rank that stores
/// the row and in those of the other ranks.
struct CMFDCoarseRowSizes
{
  std::vector<PetscInt> diagonal;
  std::vector<PetscInt> off_diagonal;
};

/**
 * Count the entries of the coarse matrix rows that PETSc stores on this rank.
 *
 * Row `id * num_groups + g` holds group g of the coarse cell with that global id. It couples groups
 * of its own cell and group g of each neighbor. PETSc stores the rows in order of the ids, so a
 * rank can store rows of coarse cells that other ranks own. The owner of a cell sends the counts to
 * the rank that stores its rows. Collective.
 *
 * \param coarse_mesh coarse mesh
 * \param num_groups number of coarse groups
 * \param num_coupled_groups for group g of the local coarse cell c, at `c * num_groups + g`, the
 * number of groups of the same cell that its row couples, including g
 */
CMFDCoarseRowSizes CMFDCountCoarseRowEntries(const CMFDCoarseMesh& coarse_mesh,
                                             unsigned int num_groups,
                                             std::span<const unsigned int> num_coupled_groups);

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
 * Return whether the prolongation ratio `coarse_phi_new / coarse_phi_old` of one coarse value is
 * not admissible: the old value is not zero, and it is negative, or the ratio is negative
 * or not finite. A negative old value is not rescaled, because a positive ratio of two negative
 * values can be large and would amplify the negative fine flux. See CMFDCountSignChangingRatios.
 */
bool CMFDRatioChangesSign(double coarse_phi_old, double coarse_phi_new);

/**
 * Count the coarse values whose prolongation ratio would not preserve the sign of the fine flux.
 *
 * CMFDApplyFineCellRatios scales the fine flux of each coarse cell and coarse group by
 * `coarse_phi_new / coarse_phi_old`, or by one where the old value is zero. A negative or
 * non-finite ratio would change the sign of, or destroy, the fine flux it scales, and a negative
 * old value is not rescaled at all (see CMFDRatioChangesSign). A zero ratio sets the fine flux to
 * zero, which is the coarse solution of a source-free region that no face couples to the rest of
 * the problem.
 *
 * \param coarse_phi_old Coarse scalar flux before the correction.
 * \param coarse_phi_new Corrected coarse scalar flux.
 * \return The number of local coarse values with an inadmissible ratio.
 * \throw std::invalid_argument If the two vectors differ in size.
 */
std::size_t CMFDCountSignChangingRatios(const std::vector<double>& coarse_phi_old,
                                        const std::vector<double>& coarse_phi_new);

/**
 * Compute the CMFD correction ratio coarse_phi_new / coarse_phi_old of every local fine cell.
 *
 * The groups are split into num_coarse_groups = ceil(num_groups / group_aggregation_size)
 * consecutive coarse groups. `coarse_phi_old` and `coarse_phi_new` hold the values of the local
 * coarse cells, indexed by `coarse cell local id * num_coarse_groups + coarse group`. The ratio of
 * a fine cell is that of its coarse cell and coarse group, or one where the old coarse value is
 * zero. Coarse cells owned by other ranks send their ratios, so the operation is collective.
 *
 * \return Ratios indexed by `fine cell local id * num_coarse_groups + coarse group`.
 * \throw std::invalid_argument If group_aggregation_size is zero or a coarse vector has the wrong
 *        size.
 */
std::vector<double> CMFDComputeFineCellRatios(const DiscreteOrdinatesProblem& do_problem,
                                              unsigned int num_groups,
                                              unsigned int group_aggregation_size,
                                              const CMFDCoarseMesh& coarse_mesh,
                                              const std::vector<double>& coarse_phi_old,
                                              const std::vector<double>& coarse_phi_new);

/**
 * Scale the fine flux moments by the fine-cell ratios of CMFDComputeFineCellRatios.
 *
 * `phi` is a full local flux-moment vector of the problem and is modified in place for the groups
 * first_group to first_group + num_groups - 1. `fine_cell_ratios` has one entry per local cell and
 * coarse group, with the same group_aggregation_size as the call that computed it. Only the
 * scalar moment is scaled unless `all_moments` is true. Scaling every moment by the same ratio
 * scales the angular flux of the cell, so the moments keep their ratios to one another. The
 * operation is local to the rank.
 *
 * \throw std::invalid_argument If group_aggregation_size is zero or a vector has the wrong size.
 */
void CMFDApplyFineCellRatios(const DiscreteOrdinatesProblem& do_problem,
                             unsigned int first_group,
                             unsigned int num_groups,
                             unsigned int group_aggregation_size,
                             const std::vector<double>& fine_cell_ratios,
                             bool all_moments,
                             std::span<double> phi);

} // namespace opensn
