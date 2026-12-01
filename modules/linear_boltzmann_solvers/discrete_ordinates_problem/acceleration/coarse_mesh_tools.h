// SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#pragma once

#include "framework/data_types/vector3.h"
#include <string>
#include <vector>

namespace opensn
{
class CoarseMesh;
class DiscreteOrdinatesProblem;
class Mesh;

/**
 * Restrict the scalar flux moments from the transport grid to coarse-cell volume averages.
 *
 * The groups first_group to first_group + num_groups - 1 are summed in consecutive coarse groups
 * of group_aggregation_size groups. The result holds the values of the local coarse cells, indexed
 * by `coarse cell local id * num_coarse_groups + coarse group`. Fine cells send their integrals to
 * the owners of their coarse cells, so the operation is collective.
 *
 * \throw std::invalid_argument If phi has the wrong size or group_aggregation_size is zero.
 */
std::vector<double> RestrictScalarFluxToCoarseMesh(const DiscreteOrdinatesProblem& do_problem,
                                                   unsigned int first_group,
                                                   unsigned int num_groups,
                                                   unsigned int group_aggregation_size,
                                                   const CoarseMesh& coarse_mesh,
                                                   const std::vector<double>& phi);
/// RestrictScalarFluxToCoarseMesh with one coarse group per group. Collective.
std::vector<double> RestrictScalarFluxToCoarseMesh(const DiscreteOrdinatesProblem& do_problem,
                                                   unsigned int first_group,
                                                   unsigned int num_groups,
                                                   const CoarseMesh& coarse_mesh,
                                                   const std::vector<double>& phi);

/**
 * Weight of the integration measure at a point: the radius in 2D RZ geometry, where OpenSn's cell
 * integrals are weighted by r, and one otherwise. Face areas and volumes of the coarse mesh are
 * Cartesian, so a coarse operator weights them to match the restricted sources.
 */
double CoarseMeshMeasureWeight(const DiscreteOrdinatesProblem& do_problem, const Vector3& point);

/// Multigroup diffusion coefficients of one coarse cell.
struct CoarseCellXS
{
  std::vector<double> diffusion;
  std::vector<double> removal;
  /// Row-major [g * G + gp]: transfer from gp to g, without the diagonal.
  std::vector<double> scattering;
  /// Row-major [g * G + gp]: production in g per unit flux in gp.
  std::vector<double> production;
};

/// Coefficients of the local coarse cells, by local ID.
struct CoarseMeshXS
{
  /// Number of groups, the same on every rank, including ranks without coarse cells.
  unsigned int num_groups = 0;
  std::vector<CoarseCellXS> cells;
  /// Volume of each local coarse cell in the measure of the cell integrals (r dA in RZ).
  std::vector<double> volumes;
};

/**
 * Volume-homogenizes the material cross sections of the problem's groups over each local coarse
 * cell. The diffusion coefficient is 1 / (3 sigma_tr) of the homogenized transport cross section,
 * capped for voids at 1000 V / S, with S the area of the cell's faces other than reflecting
 * boundaries. In adjoint mode the transfer and production matrices are transposed. Collective.
 */
CoarseMeshXS HomogenizeCoarseMeshXS(const DiscreteOrdinatesProblem& do_problem,
                                    const CoarseMesh& coarse_mesh);

/// The fission source of the whole problem from a flat flux, by group. Collective.
std::vector<double> FlatFluxFissionSource(const CoarseMeshXS& xs);

/**
 * Solves (T - S) xi = s for one coarse cell, with T - S its removal minus its transfers between
 * groups. Returns an empty vector if T - S is singular. T - S is an M-matrix when every group
 * absorbs, and xi is then positive for a positive source.
 */
std::vector<double> InfiniteMediumSpectrum(const CoarseCellXS& xs,
                                           const std::vector<double>& source);

/// Coefficients collapsed to coarse groups, with the spectrum of each local coarse cell.
struct CollapsedCoarseMeshXS
{
  std::vector<CoarseCellXS> cells;
  /// Per transport group, summing to one in each coarse group.
  std::vector<std::vector<double>> spectra;
};

/**
 * Collapses the coefficients to coarse groups of group_aggregation_size consecutive groups with a
 * fixed spectrum per coarse cell: the infinite-medium flux of the cell's homogenized material
 * driven by the fission source of the whole problem, normalized within each coarse group. A coarse
 * group without a positive spectrum gets a flat one, with a warning that names `name`. With one
 * group per coarse group the coefficients are unchanged and the spectra are one. Collective.
 */
CollapsedCoarseMeshXS CollapseCoarseMeshXS(const CoarseMeshXS& xs,
                                           unsigned int group_aggregation_size,
                                           const std::string& name);

/**
 * Merges each coarse cell smaller than a tenth of every face neighbor into the larger neighbor
 * with which it shares the most face area, and rebuilds the coarse mesh. Returns whether a cell
 * was merged, which is logged with `name`. Collective.
 */
bool MergeSliverCoarseCells(const Mesh& grid, CoarseMesh& coarse_mesh, const std::string& name);

/**
 * Splits each coarse cell whose optical thickness along an axis exceeds max_mfp into equal
 * intervals of its bounding box along that axis, and rebuilds the coarse mesh. The thickness uses
 * the transport cross section 1 / (3 D) of the cell's coefficients `xs`, weighted by its
 * infinite-medium spectrum. Returns whether a cell was split, which is logged with `name`. A
 * nonpositive max_mfp splits nothing. Collective.
 */
bool SplitThickCoarseCells(const Mesh& grid,
                           CoarseMesh& coarse_mesh,
                           const CoarseMeshXS& xs,
                           double max_mfp,
                           const std::string& name);

} // namespace opensn
