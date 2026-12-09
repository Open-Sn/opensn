// SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#pragma once

#include <petscksp.h>
#include <functional>

namespace opensn
{

/// Result of a dominant-eigenpair solve.
struct DominantEigenpairResult
{
  /// Whether the eigenpair met the tolerance.
  bool converged = false;
  /// The eigenvalue of largest magnitude.
  double eigenvalue = 0.0;
  /// Restarts (Arnoldi) or outer iterations (SLEPc) used.
  int iterations = 0;
};

/**
 * Dominant eigenpair of the generalized problem A x = lambda B x: the real eigenvalue of largest
 * magnitude and its eigenvector, by Arnoldi's method on B^-1 A with explicit restarts.
 *
 * Each restart builds an orthonormal basis of the Krylov space of B^-1 A of `dimension` vectors,
 * orthogonalized by modified Gram-Schmidt applied twice, and computes the eigenpairs of the
 * Hessenberg matrix with LAPACK. The Ritz pair of largest magnitude is accepted when it is real
 * and positive and its residual |h_{m+1,m} y_m| (with |y| = 1) is at most `tolerance` times the
 * Ritz value. Otherwise the next restart starts from the Ritz vector. A basis that spans an
 * invariant subspace gives exact Ritz pairs.
 *
 * `b_solver` applies B^-1 and must be set up by the caller with operator B. `solve_accepted`
 * judges each of its solves from the right-hand side and the solution; a rejected solve ends the
 * method without convergence. `x` holds the start on entry (a zero start is replaced by a flat
 * one) and the eigenvector, with 2-norm one, on return. Collective on the communicator of A.
 */
DominantEigenpairResult
SolveDominantEigenpairArnoldi(Mat A,
                              KSP b_solver,
                              Vec x,
                              int dimension,
                              double tolerance,
                              int max_restarts,
                              const std::function<bool(Vec rhs, Vec solution)>& solve_accepted);

#ifdef OPENSN_WITH_SLEPC
/**
 * The same eigenpair with SLEPc's Krylov-Schur method, largest magnitude, for A x = lambda B x
 * with the default spectral transformation. The eigenpair is accepted when it is real and positive
 * and its explicit residual |A x - lambda B x| / (|lambda| |x|) is at most `tolerance`.
 * `configure_b_solver` sets up the transformation's solver of B. `x` holds the start on entry and
 * the eigenvector, with 2-norm one, on return. A, B, and x must live on opensn::mpi_comm.
 * Collective.
 */
DominantEigenpairResult
SolveDominantEigenpairSLEPc(Mat A,
                            Mat B,
                            Vec x,
                            double tolerance,
                            int max_iterations,
                            const std::function<void(KSP)>& configure_b_solver);
#endif

} // namespace opensn
