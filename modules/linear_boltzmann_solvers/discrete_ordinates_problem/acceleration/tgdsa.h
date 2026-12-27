// SPDX-FileCopyrightText: 2025 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#pragma once

#include "modules/linear_boltzmann_solvers/lbs_problem/groupset/lbs_groupset.h"
#include <span>
#include <vector>

namespace opensn
{

class DiscreteOrdinatesProblem;
class SpatialDiscretization;

/**
 * Two-grid diffusion acceleration of the scattering between the groups of a groupset. In a forward
 * problem the residual is summed over the groups, and the correction is spread over them with the
 * two-grid spectrum of each material. With exact diffusion solves, a problem in adjoint mode uses
 * the transpose of this map from the residuals of the groups to their corrections: the residuals
 * are weighted with the forward spectrum, and the correction is the same for every group. The
 * diffusion operator is that of the forward problem in both modes. ClassicRichardson makes an
 * exception: it leaves an adjoint flux of exactly zero uncorrected, unless the absorption of a
 * material assigned to the problem, collapsed over the groupset being solved, is negative beyond
 * roundoff.
 */
class TGDSA
{
public:
  /// Initializes the Two-Grid DSA solver.
  static void Init(DiscreteOrdinatesProblem& do_problem, LBSGroupset& groupset);

  /**
   * Assembles a delta-phi vector on the first moment. `phi_in` is the groupset's block of a
   * flux-moment vector, and DisassembleDeltaPhiVector adds to such a block.
   */
  static void AssembleDeltaPhiVector(DiscreteOrdinatesProblem& do_problem,
                                     const LBSGroupset& groupset,
                                     std::span<const double> phi_in,
                                     std::vector<double>& delta_phi_local);

  /**
   * Adds a delta-phi vector to the first moment of the groupset's block of a flux-moment vector.
   * With `keep_zeros`, entries that are exactly zero stay zero. The correction is then not linear,
   * so a preconditioner of GMRES or BiCGStab must not set it.
   */
  static void DisassembleDeltaPhiVector(DiscreteOrdinatesProblem& do_problem,
                                        const LBSGroupset& groupset,
                                        const std::vector<double>& delta_phi_local,
                                        std::span<double> ref_phi_new,
                                        bool keep_zeros = false);

  /// Cleans up memory consuming items.
  static void CleanUp(LBSGroupset& groupset);
};

} // namespace opensn
