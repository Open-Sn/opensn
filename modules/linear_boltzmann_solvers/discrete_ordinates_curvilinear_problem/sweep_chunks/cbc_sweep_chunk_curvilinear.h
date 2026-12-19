// SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#pragma once

#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep_chunks/cbc_sweep_chunk.h"
#include <cstddef>
#include <cstdint>
#include <vector>

namespace opensn
{

class CurvilinearProductQuadrature;
class DiscreteOrdinatesProblem;

/**
 * Angular-derivative terms of the host CBC sweep in curvilinear geometry.
 *
 * The shared CBC kernels call this object as CBCNoAngularTerms describes. A direction sequence is
 * the set of directions that the angular derivative couples. In RZ geometry it is one polar level.
 * In 1D spherical geometry it is all directions. For direction n of a sequence, the cell equation
 * gets the term c_n M_aux (psi_n - psi_{n-1/2}). Here c_n is the streaming-operator factor of the
 * quadrature, and M_aux is the mass matrix with one power of r less than the primary matrices.
 * After direction n, the edge flux is psi_{n+1/2} = (psi_n - (1 - tau_n) psi_{n-1/2}) / tau_n,
 * where tau_n is the diamond-difference factor. In 1D spherical geometry, the primary PWLD
 * matrices use weight r^2 and M_aux uses weight r. The spherical streaming factor is
 * alpha_{n+1/2}/(w_n tau_n) + 2 mu_n. The recurrence starts at the zero-weight direction
 * mu = -1, which has no angular term.
 *
 * The zero-weight direction that streams away from the axis (RZ) or the center (1D sphere) is the
 * last direction of a sequence. The kernels do not solve it, because its cell matrix can be
 * singular. Its flux is the edge flux psi_{N+1/2}. Zero-weight directions add nothing to the flux
 * moments. A boundary face with all vertices at r = 0 has no inflow.
 *
 * The host scheduler calls the hook for one ready cell at a time. Angular-edge storage is local
 * to each owned cell and groupset. Only spatial upwind fluxes cross rank boundaries.
 * Angle-set dependencies keep each cell's directions in sequence even when a cut face uses
 * delayed flux. Surface reflection uses the configured boundary dependency. Opposing
 * reflecting boundaries lag the incoming flux on one boundary.
 * The hook lives no longer than its problem and groupset.
 */
class CBCCurvilinearAngularTerms
{
public:
  /**
   * Build the terms for one groupset.
   *
   * \param problem Curvilinear problem that owns the cell data and the secondary cell matrices.
   * \param groupset Groupset to sweep. Its quadrature must be a CurvilinearProductQuadrature.
   * \throw std::invalid_argument If the quadrature or the coordinate system is not curvilinear,
   *        or if a direction is in no direction sequence.
   */
  CBCCurvilinearAngularTerms(DiscreteOrdinatesProblem& problem, const LBSGroupset& groupset);
  CBCCurvilinearAngularTerms(const CBCCurvilinearAngularTerms&) = delete;
  CBCCurvilinearAngularTerms& operator=(const CBCCurvilinearAngularTerms&) = delete;
  CBCCurvilinearAngularTerms(CBCCurvilinearAngularTerms&&) = delete;
  CBCCurvilinearAngularTerms& operator=(CBCCurvilinearAngularTerms&&) = delete;

  /**
   * Select the cell for the next direction.
   *
   * \param cell_local_id Rank-local cell index.
   * \param cell Sweep data for that cell.
   */
  void BeginCell(std::uint32_t cell_local_id, const AAHCellSweepData::Cell& cell);

  /**
   * Select a direction of the current cell.
   *
   * \param direction Quadrature direction index.
   * \param omega Direction vector.
   * \param weight Quadrature weight.
   * \return False for a zero-weight outward radial direction, which skips the cell solve.
   */
  bool BeginDirection(unsigned int direction, const Vector3& omega, double weight);

  /**
   * Add the angular-derivative terms to the cell system.
   *
   * Add c_n M_aux to A and c_n M_aux psi_{n-1/2} to b.
   *
   * \param A Cell matrix in row-major order.
   * \param b Node-major right-hand sides with group as the inner index.
   * \param num_nodes Number of cell nodes.
   * \param num_groups Number of groups in the groupset.
   */
  void AddAngularTerms(double* A, double* b, std::size_t num_nodes, std::size_t num_groups) const;

  /**
   * Add the angular-derivative terms to the cell system.
   *
   * Add c_n M_aux to A and c_n M_aux psi_{n-1/2} to b.
   *
   * \param A Cell matrix in row-major order.
   * \param b Right-hand-side vectors indexed by group.
   * \param num_nodes Number of cell nodes.
   * \param num_groups Number of groups in the groupset.
   */
  void AddAngularTerms(DenseMatrix<double>& A,
                       std::vector<Vector<double>>& b,
                       std::size_t num_nodes,
                       std::size_t num_groups) const;

  /**
   * Check whether the current cell face can receive boundary inflow.
   *
   * \param cell_local_id Rank-local index of the current cell.
   * \param f Face index in the current cell.
   * \return False for a boundary face with all vertices at r = 0.
   */
  bool HasBoundaryInflow(std::uint32_t cell_local_id, std::size_t f) const;

  /**
   * Check whether this direction contributes to the flux moments.
   *
   * \param weight Quadrature weight.
   * \return True if the weight is nonzero.
   */
  bool AddsMoments(double weight) const { return weight != 0.0; }

  /**
   * Set the unsolved direction flux from the angular edge flux.
   *
   * \param b Node-major flux with group as the inner index.
   * \param num_nodes Number of cell nodes.
   * \param num_groups Number of groups in the groupset.
   */
  void SetUnsolvedFlux(double* b, std::size_t num_nodes, std::size_t num_groups) const;

  /**
   * Set the unsolved direction flux from the angular edge flux.
   *
   * \param b Flux vectors indexed by group.
   * \param num_nodes Number of cell nodes.
   * \param num_groups Number of groups in the groupset.
   */
  void SetUnsolvedFlux(std::vector<Vector<double>>& b,
                       std::size_t num_nodes,
                       std::size_t num_groups) const;

  /**
   * Advance the angular edge flux using the solved direction flux.
   *
   * \param b Node-major solved flux with group as the inner index.
   * \param num_nodes Number of cell nodes.
   * \param num_groups Number of groups in the groupset.
   */
  void EndDirection(const double* b, std::size_t num_nodes, std::size_t num_groups);

  /**
   * Advance the angular edge flux using the solved direction flux.
   *
   * \param b Solved flux vectors indexed by group.
   * \param num_nodes Number of cell nodes.
   * \param num_groups Number of groups in the groupset.
   */
  void
  EndDirection(const std::vector<Vector<double>>& b, std::size_t num_nodes, std::size_t num_groups);

private:
  template <class MatrixEntry, class RightHandSide>
  void AddStreamingTerms(std::size_t num_nodes,
                         std::size_t num_groups,
                         MatrixEntry matrix,
                         RightHandSide rhs) const;

  template <class RightHandSide>
  void AdvanceEdgeFlux(std::size_t num_nodes, std::size_t num_groups, RightHandSide rhs);

  /// Quadrature that defines direction sequences and angular coefficients.
  const CurvilinearProductQuadrature& quadrature_;
  /// Index of r in a direction or a vertex: 0 (x) in RZ geometry and 2 (z) in 1D spherical.
  const std::size_t radial_coordinate_;
  /// Direction sequence of each direction.
  std::vector<unsigned int> direction_sequence_;
  /// Number of direction sequences.
  std::size_t num_sequences_ = 0;
  /// Number of groups in the groupset.
  std::size_t num_groups_ = 0;
  /// Start of the M_aux matrix of each local cell in aux_matrices_.
  std::vector<std::size_t> aux_offsets_;
  /// Row-major M_aux matrices of the local cells.
  std::vector<double> aux_matrices_;
  /// One flag for each local cell face, at its index in the cell face data: 1 if no inflow.
  std::vector<std::uint8_t> zero_radius_boundary_faces_;
  /// Edge flux, at ((node * num_sequences) + sequence) * num_groups + group.
  std::vector<double> edge_flux_;

  /// Auxiliary mass matrix of the current cell.
  const double* cell_aux_ = nullptr;
  /// Offset of the current cell in the face data.
  std::size_t cell_face_offset_ = 0;
  /// First node index of the current cell.
  std::size_t cell_first_node_ = 0;
  /// Address of the current cell and sequence in the angular edge flux.
  double* direction_edge_flux_ = nullptr;
  /// Angular streaming coefficient of the current direction.
  double streaming_factor_ = 0.0;
  /// Coefficient of the solved direction flux in the edge update.
  double edge_factor_new_ = 1.0;
  /// Coefficient of the incoming edge flux in the edge update.
  double edge_factor_old_ = 0.0;
};

/**
 * Host CBC sweep chunk for 2D RZ and 1D spherical geometry.
 *
 * The chunk sweeps a cell with the shared host CBC kernels and adds the angular-derivative terms
 * of CBCCurvilinearAngularTerms.
 * The chunk borrows its problem and groupset. The host scheduler calls it from one thread.
 */
class CBCSweepChunkCurvilinear : public CBCSweepChunk
{
public:
  /**
   * Sweep chunk for one groupset of a curvilinear problem.
   *
   * \param problem Curvilinear problem that owns the flux and cell data.
   * \param groupset Groupset to sweep. Its quadrature must be a CurvilinearProductQuadrature.
   */
  CBCSweepChunkCurvilinear(DiscreteOrdinatesProblem& problem, LBSGroupset& groupset);

  /**
   * Sweep the current cell for the angles in the angle set.
   *
   * \param angle_set Angle set for the sweep.
   */
  void Sweep(AngleSet& angle_set) override;

  /// Angular-derivative terms that the shared CBC kernels add.
  CBCCurvilinearAngularTerms& GetAngularTerms() { return angular_terms_; }

private:
  using SweepFunc = void (CBCSweepChunkCurvilinear::*)(AngleSet&);

  /**
   * Select the curvilinear cell sweep kernel.
   *
   * \param num_nodes Number of nodes in the cell.
   * \return Fixed-node sweep for 2 through 8 nodes or the generic sweep otherwise.
   */
  static SweepFunc SelectSweepKernel(unsigned int num_nodes);

  /**
   * Dispatch a sweep by cell node count.
   *
   * \param angle_set Angle set for the sweep.
   */
  void Sweep_Unified(AngleSet& angle_set);

  /**
   * Sweep a cell with a runtime node count.
   *
   * \param angle_set Angle set for the sweep.
   */
  void Sweep_Generic(AngleSet& angle_set);

  /**
   * Sweep a cell with a fixed node count.
   *
   * \tparam NumNodes Number of cell nodes, from 2 through 8.
   * \param angle_set Angle set for the sweep.
   */
  template <unsigned int NumNodes>
  void Sweep_FixedN(AngleSet& angle_set);

  /// Angular-derivative data for this groupset.
  CBCCurvilinearAngularTerms angular_terms_;
  /// Sweep kernel selected for the supported cell sizes.
  SweepFunc curvilinear_sweep_impl_ = nullptr;
};

/**
 * Return the angular terms for a curvilinear sweep.
 *
 * \param sweep_chunk Curvilinear sweep chunk.
 * \return Mutable angular terms owned by the chunk.
 */
inline CBCCurvilinearAngularTerms&
GetCBCAngularTerms(CBCSweepChunkCurvilinear& sweep_chunk)
{
  return sweep_chunk.GetAngularTerms();
}

} // namespace opensn
