// SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#pragma once

#include "framework/data_types/dense_matrix.h"
#include "framework/data_types/vector3.h"
#include "framework/math/geometry.h"
#include <vector>

namespace opensn
{
class Cell;
class Mesh;
class CellMapping;

/**
 * Helpers of the blended vacuum-boundary closure ("closure R") of the MIP diffusion operator used
 * by DSA. On a face f with a prescribed incoming flux the closure adds
 * \f[
 *   b_\theta(\delta, v) = \beta_f (1 + \theta_f) \int_f \delta v
 *     - \frac{1 - \theta_f}{2} \int_f D (\partial_n \delta\, v + \partial_n v\, \delta),
 * \f]
 * which for \f$\theta_f = 1\f$ is the Marshak condition with the quadrature's half-range moment
 * (coefficient \f$2\beta_f\f$, no gradient terms; equal to the Marshak coefficient 1/2 only when
 * \f$\beta_f = 1/4\f$) and for \f$\theta_f = 0\f$ the half-range transport moment (coefficient
 * \f$\beta_f\f$, half-strength gradient terms). The blend is
 * \f[
 *   \theta_f = \max\left(\min\left(1, (s_0 / \tau_f)^2\right), \theta_{coer}\right),
 *   \qquad \frac{(1 - \theta_{coer})^2}{1 + \theta_{coer}} =
 *          \min\left(1,\frac{6 \beta_f \tau_f}{C_{grad}\,n_f}\right),
 * \f]
 * where \f$\theta_{coer}\in[0,1]\f$ and \f$\tau_f = h_f/(3D)\f$ for the diffusion coefficient
 * of the correction (\f$\tau_f=\infty\f$ for \f$D\le 0\f$).
 * Here \f$h_f\f$ is the uncapped face-dependent orthogonal length, \f$C_{grad}\f$
 * the discrete normal-derivative trace constant of the basis on the face, \f$n_f\f$ the number of
 * faces of the cell carrying the closure and \f$s_0 = 1 + p/2\f$. The second condition is the
 * coercivity bound of the cell form with a safety factor 2, so the operator is SPD for every cell
 * thickness.
 *
 * "Closure RJ" subtracts the gradient term of Nitsche's method for Robin conditions (Juntunen and
 * Stenberg, Math. Comp. 78, 2009),
 * \f[
 *   \tilde b_\theta(\delta, v) = b_\theta(\delta, v)
 *     - \frac{1 - \theta_f}{4 \beta_f} \int_f D \partial_n \delta\, D \partial_n v ,
 * \f]
 * which makes the form consistent with the Marshak condition \f$D \partial_n \delta = -2 \beta_f
 * \delta\f$ for every \f$\theta_f\f$. The added term is negative, and the coercivity floor becomes
 * \f$(1 - \theta_{coer})/(1 + \theta_{coer}) = \min(1, 3 \beta_f \tau_f / (C_{grad}\,n_f))\f$
 * (exact bound with 6, safety factor 2).
 */

/**
 * Half-range moment of a quadrature on a face with unit normal `normal`:
 * \f$\beta_f = \frac12 \sum_d w_d |\Omega_d \cdot n| / \sum_d w_d\f$, the outgoing partial current
 * per unit scalar flux of an isotropic angular flux (1/4 for the exact angular integral).
 */
double QuadratureHalfRangeMoment(const std::vector<Vector3>& omegas,
                                 const std::vector<double>& weights,
                                 const Vector3& normal);

/**
 * Face-dependent orthogonal length \f$h_f\f$ of face `f` of `cell`: \f$d V / A_f\f$ for simplices
 * (d the dimension), \f$V / A_f\f$ for quadrilaterals and 8-vertex hexahedra, \f$2 d V / S\f$ for
 * other polygons and polyhedra (S the total surface), the cell length for slabs.
 */
double FaceOrthogonalLength(const Cell& cell, unsigned int f);

/**
 * Side length of face `f` of `cell` for the PWLD basis: twice the smallest height of the face's
 * side simplices over their face part, \f$2 \min_k d |S_k| / |T_k|\f$. In 3D \f$S_k\f$ is the
 * tetrahedron (edge k of the face, face centroid, cell centroid) and \f$T_k\f$ its triangle on
 * the face; in 2D \f$S\f$ is the triangle (face edge, cell centroid) and \f$T\f$ the edge.
 * PWLD is linear on each side simplex, so \f$\|\partial_n v\|^2_{T_k} \le (d / h_k)
 * \|\nabla v\|^2_{S_k}\f$ exactly, with \f$h_k = d|S_k|/|T_k|\f$, and the side simplices of
 * different faces are disjoint: a penalty \f$\propto D/h\f$ with this length bounds the
 * consistency terms on any cell shape. Equal to \f$V/A_f\f$ on a square or a cube. Slab
 * cells: the cell length.
 */
double FaceSideLength(const Mesh& grid, const Cell& cell, unsigned int f);

/**
 * Largest generalized eigenvalue \f$\lambda\f$ of \f$N v = \lambda K v\f$ over the range of `K`,
 * with `K` the cell stiffness matrix \f$\int_K \nabla b_i \cdot \nabla b_j\f$ (symmetric positive
 * semi-definite, null space the constants) and `N` the face matrix \f$\int_f \partial_n b_i
 * \partial_n b_j\f$, which also vanishes on constants. Times \f$h_f\f$ this is the trace constant
 * \f$C_{grad}\f$ of the basis on the face.
 */
double MaxEigenvalueOnStiffnessRange(const DenseMatrix<double>& N, const DenseMatrix<double>& K);

/**
 * Face matrix \f$N_{ij} = \int_f \partial_n b_i \partial_n b_j\f$ of the basis of `cell_mapping` on
 * face `f` of `cell` (all cell nodes), with the spatial weight of `coord_sys` (r in RZ).
 */
DenseMatrix<double>
FaceNormalDerivativeMatrix(const CellMapping& cell_mapping,
                           const Cell& cell,
                           unsigned int f,
                           CoordinateSystemType coord_sys = CoordinateSystemType::CARTESIAN);

/**
 * Trace constant \f$C_{grad} = h_f \max_v \|\partial_n v\|_f^2 / \|\nabla v\|_K^2\f$ of the basis
 * of `cell_mapping` on face `f` of `cell`, from the cell stiffness matrix `stiffness`
 * (\f$\int_K \nabla b_i \cdot \nabla b_j\f$) and the face's normal-derivative mass matrix, with
 * \f$h_f\f$ = FaceOrthogonalLength. Exactly 3 for linear functions on a tetrahedron. Both norms
 * carry the spatial weight of `coord_sys` (r in RZ); `stiffness` must be computed with the same
 * weight (ComputeUnitCellIntegrals with `coord_sys`).
 */
double FaceTraceConstant(const CellMapping& cell_mapping,
                         const Cell& cell,
                         unsigned int f,
                         const DenseMatrix<double>& stiffness,
                         CoordinateSystemType coord_sys = CoordinateSystemType::CARTESIAN);

/**
 * Blend \f$\theta_f\f$ of closure R from \f$\beta_f\f$, \f$\tau_f\f$, \f$C_{grad}\f$, the
 * number of closure faces of the cell and \f$s_0\f$ (see above). With `consistent`, the blend of
 * closure RJ (same switch, the coercivity floor of the form with the gradient term). Returns a
 * value in [0, 1].
 */
double ClosureRTheta(double beta,
                     double sigma_t_h,
                     double c_grad,
                     unsigned int num_closure_faces,
                     double s0,
                     bool consistent = false);

} // namespace opensn
