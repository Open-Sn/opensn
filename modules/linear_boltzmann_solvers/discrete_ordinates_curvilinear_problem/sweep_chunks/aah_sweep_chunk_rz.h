// SPDX-FileCopyrightText: 2024 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#pragma once

#include "framework/simd/simd_allocator.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep_chunks/sweep_chunk.h"
#include <vector>

namespace opensn
{

class LBSGroupset;
class DiscreteOrdinatesProblem;
class CurvilinearProductQuadrature;
class OutflowBank;

/**
 * AAH sweep chunk for 2D r-z geometry.
 * The groupset quadrature must be a GLCProductQuadrature2DRZ. AAHSweepChunkSpherical sweeps 1D
 * spherical problems.
 */
class AAHSweepChunkRZ : public SweepChunk
{
public:
  AAHSweepChunkRZ(DiscreteOrdinatesProblem& problem, LBSGroupset& groupset);

  void Sweep(AngleSet& angle_set) override;

private:
  using SweepFunc = void (AAHSweepChunkRZ::*)(AngleSet&);

  void Sweep_Generic(AngleSet& angle_set);

  template <unsigned int NumNodes>
  void Sweep_FixedN(AngleSet& angle_set);

  /// Outflow bank of the problem. The problem keeps this object when it rebuilds the storage.
  const OutflowBank& outflow_bank_;
  /// Curvilinear angular quadrature used for RZ streaming factors.
  const CurvilinearProductQuadrature& curvilinear_quadrature_;
  /// Secondary spatial discretization cell matrices
  const std::vector<UnitCellMatrices>& secondary_unit_cell_matrices_;
  /// Unknown manager.
  UnknownManager unknown_manager_;
  /// Sweeping dependency angular intensity (for each polar level).
  SimdVector<double> psi_sweep_;
  /// Direction index to polar level mapping.
  std::vector<unsigned int> direction_polar_level_;
  /// Number of groups solved in one block.
  unsigned int group_block_size_;
  /// Flags for local cell boundary faces that have all vertices at r = 0.
  std::vector<std::vector<bool>> zero_radius_boundary_faces_;
  /// Upwind psi pointers of the face nodes of the active incoming face for generic sweeps.
  std::vector<const double*> upwind_psi_;
  /// Selected sweep implementation.
  SweepFunc sweep_impl_;
};

} // namespace opensn
