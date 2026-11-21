// SPDX-FileCopyrightText: 2024 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#pragma once

#include "modules/linear_boltzmann_solvers/lbs_problem/lbs_structs.h"
#include "modules/linear_boltzmann_solvers/lbs_problem/groupset_blocked_vector.h"
#include "framework/mesh/mesh/mesh.h"
#include <petscksp.h>
#include <cstdint>
#include <vector>

namespace opensn
{

class LBSProblem;
class LBSGroupset;

/**
 * Shared vector operations.
 *
 * This utility is shared infrastructure. The phi/moment packing logic is
 * generic, and the groupset operations also handle delayed-angular state
 * when the supplied groupset carries it.
 */
class LBSVecOps
{
public:
  /// Sets a value to the zeroth (scalar) moment of the vector.
  static void SetPhiVectorScalarValues(LBSProblem& lbs_problem, PhiSTLOption phi_opt, double value);

  /// Scales a flux moment vector. For sweep methods the delayed angular fluxes will also be scaled.
  static void ScalePhiVector(LBSProblem& lbs_problem, PhiSTLOption phi_opt, double value);

  /// Assembles a vector for a given groupset from a source vector.
  static void SetGSPETScVecFromPrimarySTLvector(LBSProblem& lbs_problem,
                                                const LBSGroupset& groupset,
                                                Vec dest,
                                                PhiSTLOption src,
                                                int64_t offset = 0);

  /// Disassembles a groupset-scoped PETSc vector back into a primary STL vector.
  static void SetPrimarySTLvectorFromGSPETScVec(LBSProblem& lbs_problem,
                                                const LBSGroupset& groupset,
                                                Vec src,
                                                PhiSTLOption dest,
                                                int64_t offset = 0);

  /// Assembles a vector for a given group span from a source vector.
  static void SetGroupScopedPETScVecFromPrimarySTLvector(LBSProblem& lbs_problem,
                                                         unsigned int first_group_id,
                                                         unsigned int last_group_id,
                                                         Vec dest,
                                                         const std::vector<double>& src);

  /// Disassembles a group-span PETSc vector back into a primary STL vector.
  static void SetPrimarySTLvectorFromGroupScopedPETScVec(LBSProblem& lbs_problem,
                                                         unsigned int first_group_id,
                                                         unsigned int last_group_id,
                                                         Vec src,
                                                         PhiSTLOption dest);

  /// Copies the block of one groupset from a source to a destination flux-moment vector.
  static void GSScopedCopyPrimarySTLvectors(LBSProblem& lbs_problem,
                                            const LBSGroupset& groupset,
                                            const GroupsetBlockedSpan<const double>& src,
                                            const GroupsetBlockedSpan<double>& dest);

  /// Copies one groupset scope between primary STL vectors selected by phi options.
  static void GSScopedCopyPrimarySTLvectors(LBSProblem& lbs_problem,
                                            const LBSGroupset& groupset,
                                            PhiSTLOption src,
                                            PhiSTLOption dest);

  /// Copies the block of one groupset of a flux-moment vector into a vector of the block size.
  static void GetGSScopedValues(LBSProblem& lbs_problem,
                                const LBSGroupset& groupset,
                                const GroupsetBlockedVector& src,
                                std::vector<double>& packed);

  /// Copies a vector made by GetGSScopedValues into the block of one groupset.
  static void SetGSScopedValues(LBSProblem& lbs_problem,
                                const LBSGroupset& groupset,
                                const std::vector<double>& packed,
                                GroupsetBlockedVector& dest);

  /// Sets the block of one groupset of a flux-moment vector to a value.
  static void SetGSScopedValues(LBSProblem& lbs_problem,
                                const LBSGroupset& groupset,
                                double value,
                                GroupsetBlockedVector& dest);

  /// Assembles a PETSc vector from multiple groupsets.
  static void SetMultiGSPETScVecFromPrimarySTLvector(LBSProblem& lbs_problem,
                                                     const std::vector<unsigned int>& groupset_ids,
                                                     Vec x,
                                                     PhiSTLOption which_phi);

  /// Disassembles a multi-groupset PETSc vector back into the primary STL vector.
  static void SetPrimarySTLvectorFromMultiGSPETScVec(LBSProblem& lbs_problem,
                                                     const std::vector<unsigned int>& groupset_ids,
                                                     Vec x,
                                                     PhiSTLOption which_phi);

private:
  /**
   * Calls `func(idx, mapped_idx)` for groups [gsi, gsi + gss) at every local node and moment, with
   * `mapped_idx` relative to the groupset's block. The groups must belong to one groupset, whose
   * groups are stored contiguously.
   */
  template <typename Functor>
  static int64_t
  GroupsetScopedCopy(LBSProblem& lbs_problem, unsigned int gsi, unsigned int gss, Functor func);
};

} // namespace opensn
