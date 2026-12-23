// SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#include "framework/math/linear_solver/dominant_eigenpair.h"
#include "framework/math/petsc_utils/petsc_utils.h"
#include <petscblaslapack.h>
#include <algorithm>
#include <cmath>
#include <vector>

namespace opensn
{
namespace
{

/// Work vectors of the Arnoldi iteration, released also when a solve or `solve_accepted` throws.
struct ArnoldiVectors
{
  ArnoldiVectors() = default;
  ArnoldiVectors(const ArnoldiVectors&) = delete;
  ArnoldiVectors& operator=(const ArnoldiVectors&) = delete;
  ArnoldiVectors(ArnoldiVectors&&) = delete;
  ArnoldiVectors& operator=(ArnoldiVectors&&) = delete;
  ~ArnoldiVectors()
  {
    static_cast<void>(VecDestroyVecs(num_basis, &basis));
    static_cast<void>(VecDestroy(&ritz));
    static_cast<void>(VecDestroy(&w));
  }

  PetscInt num_basis = 0;
  Vec w = nullptr;
  Vec ritz = nullptr;
  Vec* basis = nullptr;
};

} // namespace

DominantEigenpairResult
SolveDominantEigenpairArnoldi(Mat A,
                              KSP b_solver,
                              Vec x,
                              const int dimension,
                              const double tolerance,
                              const int max_restarts,
                              const std::function<bool(Vec rhs, Vec solution)>& solve_accepted)
{
  DominantEigenpairResult result;
  const int dim = std::max(dimension, 2);
  ArnoldiVectors vectors;
  OpenSnPETScCall(VecDuplicate(x, &vectors.w));
  OpenSnPETScCall(VecDuplicate(x, &vectors.ritz));
  vectors.num_basis = dim + 1;
  OpenSnPETScCall(VecDuplicateVecs(x, vectors.num_basis, &vectors.basis));
  Vec* const basis = vectors.basis;
  Vec w = vectors.w;
  Vec ritz = vectors.ritz;
  OpenSnPETScCall(VecCopy(x, basis[0]));
  PetscReal norm = 0.0;
  OpenSnPETScCall(VecNorm(basis[0], NORM_2, &norm));
  if (not(norm > 0.0) or not std::isfinite(norm))
  {
    OpenSnPETScCall(VecSet(basis[0], 1.0));
    OpenSnPETScCall(VecNorm(basis[0], NORM_2, &norm));
  }
  OpenSnPETScCall(VecScale(basis[0], 1.0 / norm));

  // Upper Hessenberg matrix of the Arnoldi relation (B^-1 A) V_m = V_{m+1} H, row major.
  std::vector<double> hessenberg(static_cast<size_t>(dim + 1) * dim, 0.0);
  const auto H = [&](const int i, const int j) -> double& { return hessenberg[i * dim + j]; };
  for (int restart = 0; restart < max_restarts and not result.converged; ++restart)
  {
    result.iterations = restart + 1;
    std::fill(hessenberg.begin(), hessenberg.end(), 0.0);
    int m = dim;
    bool failed = false;
    for (int j = 0; j < dim; ++j)
    {
      OpenSnPETScCall(MatMult(A, basis[j], w));
      OpenSnPETScCall(KSPSolve(b_solver, w, basis[j + 1]));
      KSPConvergedReason reason;
      OpenSnPETScCall(KSPGetConvergedReason(b_solver, &reason));
      if (reason < 0 or not solve_accepted(w, basis[j + 1]))
      {
        failed = true;
        break;
      }
      for (int pass = 0; pass < 2; ++pass)
        for (int i = 0; i <= j; ++i)
        {
          PetscScalar h = 0.0;
          OpenSnPETScCall(VecDot(basis[j + 1], basis[i], &h));
          H(i, j) += PetscRealPart(h);
          OpenSnPETScCall(VecAXPY(basis[j + 1], -h, basis[i]));
        }
      OpenSnPETScCall(VecNorm(basis[j + 1], NORM_2, &norm));
      H(j + 1, j) = norm;
      double column = 0.0;
      for (int i = 0; i <= j; ++i)
        column = std::max(column, std::fabs(H(i, j)));
      // A new direction at the round-off level of its column means the basis spans an invariant
      // subspace.
      if (not(norm > 1.0e-14 * column))
      {
        m = j + 1;
        break;
      }
      OpenSnPETScCall(VecScale(basis[j + 1], 1.0 / norm));
    }
    if (failed)
      break;

    // Eigenpairs of the leading m x m block, column major for LAPACK.
    const auto n = static_cast<PetscBLASInt>(m);
    std::vector<PetscScalar> a(static_cast<size_t>(m) * m);
    for (int i = 0; i < m; ++i)
      for (int j = 0; j < m; ++j)
        a[i + j * m] = H(i, j);
    std::vector<PetscReal> wr(m);
    std::vector<PetscReal> wi(m);
    std::vector<PetscScalar> vr(static_cast<size_t>(m) * m);
    PetscScalar vl_dummy = 0.0;
    const PetscBLASInt one = 1;
    const PetscBLASInt lwork = 8 * n;
    std::vector<PetscScalar> work(lwork);
    PetscBLASInt info = 0;
    LAPACKgeev_("N",
                "V",
                &n,
                a.data(),
                &n,
                wr.data(),
                wi.data(),
                &vl_dummy,
                &one,
                vr.data(),
                &n,
                work.data(),
                &lwork,
                &info);
    if (info != 0)
      break;
    int best = 0;
    for (int i = 1; i < m; ++i)
      if (std::hypot(wr[i], wi[i]) > std::hypot(wr[best], wi[best]))
        best = i;
    // A complex dominant Ritz value means the basis does not resolve the dominant eigenvalue yet.
    // The next restart starts from the real part of its Ritz vector.
    const double theta = wr[best];
    double y_norm = 0.0;
    for (int i = 0; i < m; ++i)
      y_norm += vr[i + best * m] * vr[i + best * m];
    y_norm = std::sqrt(y_norm);
    OpenSnPETScCall(VecSet(ritz, 0.0));
    for (int i = 0; i < m; ++i)
      OpenSnPETScCall(VecAXPY(ritz, vr[i + best * m] / y_norm, basis[i]));
    const double residual = std::fabs(H(m, m - 1)) * std::fabs(vr[(m - 1) + best * m]) / y_norm;
    result.converged = wi[best] == 0.0 and std::isfinite(theta) and theta > 0.0 and
                       residual <= tolerance * std::fabs(theta);
    result.eigenvalue = theta;
    OpenSnPETScCall(VecNorm(ritz, NORM_2, &norm));
    OpenSnPETScCall(VecCopy(ritz, basis[0]));
    OpenSnPETScCall(VecScale(basis[0], 1.0 / norm));
  }
  if (result.converged)
    OpenSnPETScCall(VecCopy(basis[0], x));
  return result;
}

} // namespace opensn
