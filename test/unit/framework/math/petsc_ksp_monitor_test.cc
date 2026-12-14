// SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#include "framework/math/petsc_utils/petsc_utils.h"
#include "framework/runtime.h"
#include <gtest/gtest.h>
#include <cmath>
#include <sstream>
#include <string>

using namespace opensn;

// For A = 2I, x = 0 and no preconditioner, the first relative residual is one
// even for a tiny or signed load. The monitor uses the norm supplied by KSP.
TEST(PETScKSPMonitorTest, RelativeToNonzeroRHS)
{
  Mat A = nullptr;
  CreateSquareMatrix(A, 1, mpi_comm.size());
  const PetscInt row = mpi_comm.rank();
  OpenSnPETScCall(MatSetValue(A, row, row, 2., INSERT_VALUES));
  OpenSnPETScCall(MatAssemblyBegin(A, MAT_FINAL_ASSEMBLY));
  OpenSnPETScCall(MatAssemblyEnd(A, MAT_FINAL_ASSEMBLY));
  Vec b = nullptr, x = nullptr;
  OpenSnPETScCall(MatCreateVecs(A, &x, &b));

  const auto check = [&](double load, double guess, bool jacobi, double expected)
  {
    auto setup = CreateCommonKrylovSolverSetup(
      A, "CheckRHS", KSPCG, jacobi ? PCJACOBI : PCNONE, 1.e-12, 1.e-50);
    OpenSnPETScCall(
      KSPSetNormType(setup.ksp, jacobi ? KSP_NORM_PRECONDITIONED : KSP_NORM_UNPRECONDITIONED));
    OpenSnPETScCall(VecSet(b, load));
    OpenSnPETScCall(VecSet(x, guess));
    testing::internal::CaptureStdout();
    OpenSnPETScCall(KSPSolve(setup.ksp, b, x));
    const auto output = testing::internal::GetCapturedStdout();
    OpenSnPETScCall(KSPDestroy(&setup.ksp));
    if (mpi_comm.rank() == 0)
    {
      const std::string label = "CheckRHS iteration = 0, residual = ";
      const auto pos = output.find(label);
      ASSERT_NE(pos, std::string::npos) << output;
      double value = -1.;
      std::istringstream result(output.substr(pos + label.size()));
      ASSERT_TRUE(result >> value);
      EXPECT_DOUBLE_EQ(value, expected);
      if (load == 0.)
      {
        EXPECT_NE(output.find("scale = absolute"), std::string::npos);
      }
    }
  };
  check(2., 0., false, 1.);
  check(0x1p-60, 0., false, 1.);
  check(0x1p-60, 0x1p-62, false, .5);
  check(-0x1p-60, 0., true, .5);
  // For a zero load, report the absolute residual ||-2 x||_2.
  check(0., .25 / std::sqrt(mpi_comm.size()), false, .5);
  check(0., 0., false, 0.);
  OpenSnPETScCall(VecDestroy(&x));
  OpenSnPETScCall(VecDestroy(&b));
  OpenSnPETScCall(MatDestroy(&A));
}
