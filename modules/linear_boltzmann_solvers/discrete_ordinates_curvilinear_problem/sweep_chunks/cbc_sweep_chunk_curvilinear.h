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
 * where tau_n is the diamond-difference factor.
 *
 * The zero-weight direction that streams away from the axis (RZ) or the center (1D sphere) is the
 * last direction of a sequence. The kernels do not solve it, because its cell matrix can be
 * singular. Its flux is the edge flux psi_{N+1/2}. Zero-weight directions add nothing to the flux
 * moments. A boundary face with all vertices at r = 0 has no inflow.
 *
 * The object keeps one edge flux for each local node, sequence and group. Thus each cell must see
 * the directions of a sequence in sequence order. The angle aggregation and the angle-set
 * dependencies give this order. A lagged face flux does not change the order, so the recurrence is
 * exact in each sweep with cycle cuts also.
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

  /// Select the cell for the next directions.
  void BeginCell(std::uint32_t cell_local_id, const AAHCellSweepData::Cell& cell);

  /**
   * Select a direction of the current cell.
   *
   * \return False for the final zero-weight direction of a sequence, which is not solved.
   */
  bool BeginDirection(unsigned int direction, const Vector3& omega, double weight);

  /// Add c_n M_aux to A and c_n M_aux psi_{n-1/2} to b. A is row-major. b is node-major.
  void AddAngularTerms(double* A, double* b, std::size_t num_nodes, std::size_t num_groups) const;

  /// Add c_n M_aux to A and c_n M_aux psi_{n-1/2} to b, with one vector for each group in b.
  void AddAngularTerms(DenseMatrix<double>& A,
                       std::vector<Vector<double>>& b,
                       std::size_t num_nodes,
                       std::size_t num_groups) const;

  /// Return false for a boundary face of the current cell with all vertices at r = 0.
  bool HasBoundaryInflow(std::uint32_t cell_local_id, std::size_t f) const;

  /// Return true if a direction with this weight adds to the flux moments.
  bool AddsMoments(double weight) const { return weight != 0.0; }

  /// Set the flux of an unsolved direction to the edge flux. b is node-major.
  void SetUnsolvedFlux(double* b, std::size_t num_nodes, std::size_t num_groups) const;

  /// Set the flux of an unsolved direction to the edge flux, with one vector for each group.
  void SetUnsolvedFlux(std::vector<Vector<double>>& b,
                       std::size_t num_nodes,
                       std::size_t num_groups) const;

  /// Advance the edge flux with the cell flux b of the direction. b is node-major.
  void EndDirection(const double* b, std::size_t num_nodes, std::size_t num_groups);

  /// Advance the edge flux with the cell flux b of the direction, one vector for each group.
  void
  EndDirection(const std::vector<Vector<double>>& b, std::size_t num_nodes, std::size_t num_groups);

private:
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

  /// State of the current cell and direction.
  const double* cell_aux_ = nullptr;
  std::size_t cell_face_offset_ = 0;
  std::size_t cell_first_node_ = 0;
  double* direction_edge_flux_ = nullptr;
  double streaming_factor_ = 0.0;
  double edge_factor_new_ = 1.0;
  double edge_factor_old_ = 0.0;
};

/**
 * Host CBC sweep chunk for 2D RZ and 1D spherical geometry.
 *
 * The chunk sweeps a cell with the shared host CBC kernels and adds the angular-derivative terms
 * of CBCCurvilinearAngularTerms. Thus it uses the compact face storage, lagged faces of cycle cuts,
 * the asynchronous communication and the group-block solves of the Cartesian host CBC chunk. The
 * chunk lives no longer than its problem and groupset. The host scheduler calls it from one thread.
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

  /// Sweep the current cell through the directions of the angle set.
  void Sweep(AngleSet& angle_set) override;

  /// Angular-derivative terms that the shared CBC kernels add.
  CBCCurvilinearAngularTerms& GetAngularTerms() { return angular_terms_; }

private:
  using SweepFunc = void (CBCSweepChunkCurvilinear::*)(AngleSet&);

  static SweepFunc SelectSweepKernel(unsigned int num_nodes);

  /// Sweep a cell with the kernel for its node count.
  void Sweep_Unified(AngleSet& angle_set);

  /// Sweep a cell with the generic kernel.
  void Sweep_Generic(AngleSet& angle_set);

  /// Sweep a cell with a compile-time node count.
  template <unsigned int NumNodes>
  void Sweep_FixedN(AngleSet& angle_set);

  CBCCurvilinearAngularTerms angular_terms_;
  SweepFunc curvilinear_sweep_impl_ = nullptr;
};

/// Angular terms that the shared CBC kernels use for a curvilinear sweep chunk.
inline CBCCurvilinearAngularTerms&
GetCBCAngularTerms(CBCSweepChunkCurvilinear& sweep_chunk)
{
  return sweep_chunk.GetAngularTerms();
}

} // namespace opensn
