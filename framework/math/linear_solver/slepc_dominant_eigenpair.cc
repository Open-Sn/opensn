// SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#include "framework/math/linear_solver/dominant_eigenpair.h"
#include "framework/math/petsc_utils/petsc_utils.h"
#include "framework/runtime.h"
#include <slepceps.h>
#include <cmath>

namespace opensn
{

DominantEigenpairResult
SolveDominantEigenpairSLEPc(Mat A,
                            Mat B,
                            Vec x,
                            const double tolerance,
                            const int max_iterations,
                            const std::function<void(KSP)>& configure_b_solver)
{
  DominantEigenpairResult result;
  EPS eps = nullptr;
  OpenSnPETScCall(EPSCreate(opensn::mpi_comm, &eps));
  OpenSnPETScCall(EPSSetOperators(eps, A, B));
  OpenSnPETScCall(EPSSetProblemType(eps, EPS_GNHEP));
  OpenSnPETScCall(EPSSetWhichEigenpairs(eps, EPS_LARGEST_MAGNITUDE));
  OpenSnPETScCall(EPSSetDimensions(eps, 1, PETSC_DETERMINE, PETSC_DETERMINE));
  OpenSnPETScCall(EPSSetTolerances(eps, tolerance, max_iterations));
  ST st = nullptr;
  OpenSnPETScCall(EPSGetST(eps, &st));
  KSP st_ksp = nullptr;
  OpenSnPETScCall(STGetKSP(st, &st_ksp));
  configure_b_solver(st_ksp);
  OpenSnPETScCall(EPSSetInitialSpace(eps, 1, &x));
  OpenSnPETScCall(EPSSolve(eps));
  PetscInt num_converged = 0;
  PetscInt iterations = 0;
  OpenSnPETScCall(EPSGetConverged(eps, &num_converged));
  OpenSnPETScCall(EPSGetIterationNumber(eps, &iterations));
  result.iterations = static_cast<int>(iterations);
  if (num_converged > 0)
  {
    PetscScalar k_real = 0.0;
    PetscScalar k_imaginary = 0.0;
    OpenSnPETScCall(EPSGetEigenpair(eps, 0, &k_real, &k_imaginary, x, nullptr));
    result.eigenvalue = static_cast<double>(PetscRealPart(k_real));
    // The explicit residual |A x - k B x| / (|k| |x|), which an inaccurate solve with B cannot
    // hide.
    PetscReal error = 0.0;
    OpenSnPETScCall(EPSComputeError(eps, 0, EPS_ERROR_RELATIVE, &error));
    PetscReal norm = 0.0;
    OpenSnPETScCall(VecNorm(x, NORM_2, &norm));
    if (norm > 0.0)
      OpenSnPETScCall(VecScale(x, 1.0 / norm));
    result.converged = std::isfinite(result.eigenvalue) and result.eigenvalue > 0.0 and
                       PetscRealPart(k_imaginary) == 0.0 and std::isfinite(error) and
                       error <= tolerance;
  }
  OpenSnPETScCall(EPSDestroy(&eps));
  return result;
}

} // namespace opensn
