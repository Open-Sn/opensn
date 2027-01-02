// SPDX-FileCopyrightText: 2024 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#pragma once

namespace opensn
{

class LBSProblem;

/// Runs power iterations on `lbs_problem`, starting from k_eff = 1, until k_eff changes by less
/// than `tolerance` or `max_iterations` is reached, and returns the result in `k_eff`. The value
/// that `k_eff` holds on entry is not read. Each completed iteration stores the updated
/// eigenvalue with the flux in the problem, including at the iteration limit. With zero
/// iterations the problem is unchanged. Collective. Requires positive, finite initial
/// fission production for a nonempty iteration.
void PowerIterationKEigen(LBSProblem& lbs_problem,
                          double tolerance,
                          unsigned int max_iterations,
                          double& k_eff);

/// Runs the same power iterations starting from `initial_k_eff`, the eigenvalue that belongs to
/// the flux that the problem holds, such as that of an earlier solve. Throws std::invalid_argument
/// if `initial_k_eff` is not finite and positive.
void PowerIterationKEigen(LBSProblem& lbs_problem,
                          double tolerance,
                          unsigned int max_iterations,
                          double initial_k_eff,
                          double& k_eff);

} // namespace opensn
