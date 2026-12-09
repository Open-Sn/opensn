// SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#include "framework/math/linear_solver/dominant_eigenpair.h"
#include "framework/math/petsc_utils/petsc_utils.h"
#include "framework/runtime.h"
#include <gtest/gtest.h>
#include <cmath>
#include <numbers>
#include <vector>

using namespace opensn;

namespace
{

constexpr PetscInt num_rows = 20;

/**
 * The generalized problem A x = lambda B x with A = 2 I and B = tridiag(-1, 2, -1) of order n,
 * distributed over all ranks. The eigenvalues of B are 2 - 2 cos(j pi / (n + 1)), so the dominant
 * lambda is 2 / (2 - 2 cos(pi / (n + 1))), with eigenvector sin(i pi / (n + 1)), i = 1..n. B^-1 A
 * is symmetric, so a Ritz residual r bounds the eigenvalue error by r and the eigenvector error by
 * r / gap.
 */
class DominantEigenpairTest : public ::testing::Test
{
protected:
  void SetUp() override
  {
    for (Mat* mat : {&A_, &B_})
    {
      OpenSnPETScCall(MatCreateAIJ(opensn::mpi_comm,
                                   PETSC_DECIDE,
                                   PETSC_DECIDE,
                                   num_rows,
                                   num_rows,
                                   3,
                                   nullptr,
                                   2,
                                   nullptr,
                                   mat));
    }
    PetscInt begin = 0;
    PetscInt end = 0;
    OpenSnPETScCall(MatGetOwnershipRange(B_, &begin, &end));
    for (PetscInt i = begin; i < end; ++i)
    {
      OpenSnPETScCall(MatSetValue(A_, i, i, 2.0, INSERT_VALUES));
      OpenSnPETScCall(MatSetValue(B_, i, i, 2.0, INSERT_VALUES));
      if (i > 0)
        OpenSnPETScCall(MatSetValue(B_, i, i - 1, -1.0, INSERT_VALUES));
      if (i + 1 < num_rows)
        OpenSnPETScCall(MatSetValue(B_, i, i + 1, -1.0, INSERT_VALUES));
    }
    for (Mat mat : {A_, B_})
    {
      OpenSnPETScCall(MatAssemblyBegin(mat, MAT_FINAL_ASSEMBLY));
      OpenSnPETScCall(MatAssemblyEnd(mat, MAT_FINAL_ASSEMBLY));
    }
    OpenSnPETScCall(MatCreateVecs(B_, &x_, nullptr));
    OpenSnPETScCall(KSPCreate(opensn::mpi_comm, &ksp_));
    ConfigureBSolver(ksp_);
  }

  void TearDown() override
  {
    OpenSnPETScCall(KSPDestroy(&ksp_));
    OpenSnPETScCall(VecDestroy(&x_));
    OpenSnPETScCall(MatDestroy(&A_));
    OpenSnPETScCall(MatDestroy(&B_));
  }

  /// Conjugate gradients solve B exactly, up to round-off, in at most n iterations.
  void ConfigureBSolver(KSP ksp) const
  {
    OpenSnPETScCall(KSPSetOperators(ksp, B_, B_));
    OpenSnPETScCall(KSPSetType(ksp, KSPCG));
    PC pc = nullptr;
    OpenSnPETScCall(KSPGetPC(ksp, &pc));
    OpenSnPETScCall(PCSetType(pc, PCNONE));
    OpenSnPETScCall(KSPSetTolerances(ksp, 1.0e-14, 0.0, PETSC_DEFAULT, 10 * num_rows));
  }

  static double ExactEigenvalue()
  {
    return 2.0 / (2.0 - 2.0 * std::cos(std::numbers::pi / (num_rows + 1)));
  }

  /// Largest difference between x and the normalized exact eigenvector, up to sign.
  double EigenvectorError() const
  {
    std::vector<double> exact(num_rows);
    double norm = 0.0;
    for (PetscInt i = 0; i < num_rows; ++i)
    {
      exact[i] = std::sin(static_cast<double>(i + 1) * std::numbers::pi / (num_rows + 1));
      norm += exact[i] * exact[i];
    }
    norm = std::sqrt(norm);
    PetscInt begin = 0;
    PetscInt end = 0;
    OpenSnPETScCall(VecGetOwnershipRange(x_, &begin, &end));
    const PetscScalar* values = nullptr;
    OpenSnPETScCall(VecGetArrayRead(x_, &values));
    // One sign for the whole vector, from its inner product with the exact vector.
    double local_product = 0.0;
    for (PetscInt i = begin; i < end; ++i)
      local_product += values[i - begin] * exact[i];
    double product = 0.0;
    opensn::mpi_comm.all_reduce(local_product, product, mpi::op::sum<double>());
    const double sign = product < 0.0 ? -1.0 : 1.0;
    double local_error = 0.0;
    for (PetscInt i = begin; i < end; ++i)
      local_error = std::max(local_error, std::fabs(sign * values[i - begin] - exact[i] / norm));
    OpenSnPETScCall(VecRestoreArrayRead(x_, &values));
    double error = 0.0;
    opensn::mpi_comm.all_reduce(local_error, error, mpi::op::max<double>());
    return error;
  }

  Mat A_ = nullptr;
  Mat B_ = nullptr;
  Vec x_ = nullptr;
  KSP ksp_ = nullptr;
};

constexpr double tolerance = 1.0e-10;
// The relative gap 1 - lambda_2 / lambda_1 is about 0.75, so the eigenvector error is at most about
// 1.3 times the relative residual.
constexpr double vector_tolerance = 10.0 * tolerance;

bool
AcceptAll(Vec /*rhs*/, Vec /*solution*/)
{
  return true;
}

TEST_F(DominantEigenpairTest, ArnoldiMatchesAnalyticEigenpair)
{
  OpenSnPETScCall(VecSet(x_, 1.0));
  const auto result = SolveDominantEigenpairArnoldi(A_, ksp_, x_, 8, tolerance, 50, AcceptAll);
  ASSERT_TRUE(result.converged);
  EXPECT_NEAR(result.eigenvalue, ExactEigenvalue(), tolerance * ExactEigenvalue());
  EXPECT_LE(EigenvectorError(), vector_tolerance);
  PetscReal norm = 0.0;
  OpenSnPETScCall(VecNorm(x_, NORM_2, &norm));
  EXPECT_NEAR(norm, 1.0, 1.0e-12);
}

TEST_F(DominantEigenpairTest, ArnoldiReplacesZeroStart)
{
  OpenSnPETScCall(VecSet(x_, 0.0));
  const auto result = SolveDominantEigenpairArnoldi(A_, ksp_, x_, 8, tolerance, 50, AcceptAll);
  ASSERT_TRUE(result.converged);
  EXPECT_NEAR(result.eigenvalue, ExactEigenvalue(), tolerance * ExactEigenvalue());
}

TEST_F(DominantEigenpairTest, ArnoldiConvergesWithBasisLargerThanProblem)
{
  // A basis larger than the problem spans an invariant subspace within one restart, which gives
  // the eigenpair to round-off.
  OpenSnPETScCall(VecSet(x_, 1.0));
  const auto result =
    SolveDominantEigenpairArnoldi(A_, ksp_, x_, num_rows + 5, tolerance, 1, AcceptAll);
  ASSERT_TRUE(result.converged);
  EXPECT_EQ(result.iterations, 1);
  EXPECT_NEAR(result.eigenvalue, ExactEigenvalue(), tolerance * ExactEigenvalue());
}

TEST_F(DominantEigenpairTest, ArnoldiRejectedSolveDoesNotConverge)
{
  OpenSnPETScCall(VecSet(x_, 1.0));
  const auto result =
    SolveDominantEigenpairArnoldi(A_, ksp_, x_, 8, tolerance, 50, [](Vec, Vec) { return false; });
  EXPECT_FALSE(result.converged);
  // The start is left unchanged.
  PetscReal min = 0.0;
  PetscReal max = 0.0;
  OpenSnPETScCall(VecMin(x_, nullptr, &min));
  OpenSnPETScCall(VecMax(x_, nullptr, &max));
  EXPECT_EQ(min, 1.0);
  EXPECT_EQ(max, 1.0);
}

TEST_F(DominantEigenpairTest, ArnoldiRestartLimitWithoutConvergence)
{
  // A two-vector basis with one restart cannot resolve the eigenpair to round-off.
  OpenSnPETScCall(VecSet(x_, 1.0));
  const auto result = SolveDominantEigenpairArnoldi(A_, ksp_, x_, 2, 1.0e-14, 1, AcceptAll);
  EXPECT_FALSE(result.converged);
  EXPECT_EQ(result.iterations, 1);
}

TEST_F(DominantEigenpairTest, ArnoldiReportsResidualOfNearlyInvariantBasis)
{
  // With B = I and A = [[1, 0], [5e-15, 1/2]], the start (1, 0) spans an invariant subspace up to
  // round-off. Its Ritz residual is 5e-15, which meets a tolerance of 1e-14 but not one of 1e-15.
  Mat a = nullptr;
  Mat identity = nullptr;
  for (Mat* mat : {&a, &identity})
    OpenSnPETScCall(MatCreateAIJ(
      opensn::mpi_comm, PETSC_DECIDE, PETSC_DECIDE, 2, 2, 2, nullptr, 2, nullptr, mat));
  PetscInt begin = 0;
  PetscInt end = 0;
  OpenSnPETScCall(MatGetOwnershipRange(a, &begin, &end));
  for (PetscInt i = begin; i < end; ++i)
  {
    OpenSnPETScCall(MatSetValue(identity, i, i, 1.0, INSERT_VALUES));
    OpenSnPETScCall(MatSetValue(a, i, i, i == 0 ? 1.0 : 0.5, INSERT_VALUES));
    if (i == 1)
      OpenSnPETScCall(MatSetValue(a, 1, 0, 5.0e-15, INSERT_VALUES));
  }
  for (Mat mat : {a, identity})
  {
    OpenSnPETScCall(MatAssemblyBegin(mat, MAT_FINAL_ASSEMBLY));
    OpenSnPETScCall(MatAssemblyEnd(mat, MAT_FINAL_ASSEMBLY));
  }
  KSP solver = nullptr;
  OpenSnPETScCall(KSPCreate(opensn::mpi_comm, &solver));
  OpenSnPETScCall(KSPSetOperators(solver, identity, identity));
  OpenSnPETScCall(KSPSetType(solver, KSPPREONLY));
  PC pc = nullptr;
  OpenSnPETScCall(KSPGetPC(solver, &pc));
  OpenSnPETScCall(PCSetType(pc, PCNONE));
  Vec x = nullptr;
  OpenSnPETScCall(MatCreateVecs(a, &x, nullptr));

  for (const auto& [tol, converged] : {std::pair{1.0e-14, true}, std::pair{1.0e-15, false}})
  {
    OpenSnPETScCall(VecSet(x, 0.0));
    if (begin == 0 and end > 0)
      OpenSnPETScCall(VecSetValue(x, 0, 1.0, INSERT_VALUES));
    OpenSnPETScCall(VecAssemblyBegin(x));
    OpenSnPETScCall(VecAssemblyEnd(x));
    const auto result = SolveDominantEigenpairArnoldi(a, solver, x, 2, tol, 1, AcceptAll);
    EXPECT_EQ(result.converged, converged) << "tolerance " << tol;
    EXPECT_DOUBLE_EQ(result.eigenvalue, 1.0);
  }

  OpenSnPETScCall(VecDestroy(&x));
  OpenSnPETScCall(KSPDestroy(&solver));
  OpenSnPETScCall(MatDestroy(&a));
  OpenSnPETScCall(MatDestroy(&identity));
}

TEST_F(DominantEigenpairTest, ArnoldiPropagatesExceptionOfSolveCheck)
{
  OpenSnPETScCall(VecSet(x_, 1.0));
  EXPECT_THROW(SolveDominantEigenpairArnoldi(A_,
                                             ksp_,
                                             x_,
                                             8,
                                             tolerance,
                                             50,
                                             [](Vec, Vec) -> bool
                                             { throw std::runtime_error("solve check"); }),
               std::runtime_error);
}

} // namespace
