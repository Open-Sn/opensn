// SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#include "framework/math/linear_solver/petsc_linear_system_solver.h"
#include "framework/math/nonlinear_solver/petsc_nonlinear_solver.h"
#include "framework/math/petsc_utils/petsc_utils.h"
#include "framework/runtime.h"
#include <gtest/gtest.h>
#include <memory>
#include <stdexcept>

using namespace opensn;

/*
 * A setup that throws must free the PETSc objects it created. The solver can then be set up again
 * without creating new objects over the old ones. The solvers below solve 2 x = 4, one unknown per
 * rank. Their first setup throws after it creates every object. The test holds a reference to some
 * objects of the failed setup, so their reference counts show whether the solver released them.
 */

namespace
{

constexpr double kDiagonal = 2.0;
constexpr double kLoad = 4.0;
constexpr double kSolution = kLoad / kDiagonal;

/// Owns one reference to a PETSc object.
class HeldObject
{
public:
  HeldObject() = default;
  HeldObject(const HeldObject&) = delete;
  HeldObject& operator=(const HeldObject&) = delete;
  ~HeldObject() { OpenSnPETScCall(PetscObjectDestroy(&object_)); }

  template <class T>
  void Hold(T object)
  {
    // PETSc objects are pointers to structures that start with the PETSc object header.
    object_ = reinterpret_cast<PetscObject>(object); // NOLINT
    OpenSnPETScCall(PetscObjectReference(object_));
  }

  PetscInt GetReferenceCount() const
  {
    PetscInt count = 0;
    OpenSnPETScCall(PetscObjectGetReference(object_, &count));
    return count;
  }

private:
  PetscObject object_ = nullptr;
};

Mat
MakeDiagonalMatrix()
{
  Mat matrix = nullptr;
  CreateSquareMatrix(matrix, 1, mpi_comm.size());
  const PetscInt row = mpi_comm.rank();
  OpenSnPETScCall(MatSetValue(matrix, row, row, kDiagonal, INSERT_VALUES));
  OpenSnPETScCall(MatAssemblyBegin(matrix, MAT_FINAL_ASSEMBLY));
  OpenSnPETScCall(MatAssemblyEnd(matrix, MAT_FINAL_ASSEMBLY));
  return matrix;
}

void
ExpectSolution(Vec x)
{
  OpenSnPETScCall(VecShift(x, -kSolution));
  PetscReal error = 0.0;
  OpenSnPETScCall(VecNorm(x, NORM_INFINITY, &error));
  EXPECT_LT(error, 1.0e-10);
}

class FailOnceLinearSolver : public PETScLinearSolver
{
public:
  FailOnceLinearSolver()
    : PETScLinearSolver(IterativeMethod::PETSC_GMRES, std::make_shared<LinearSystemContext>())
  {
  }

  bool HasObjects() const { return ksp_ or A_ or x_ or b_; }
  Vec GetSolution() const { return x_; }

  HeldObject held_ksp, held_solution, held_rhs;

protected:
  void SetSystemSize() override
  {
    num_local_dofs_ = 1;
    num_global_dofs_ = mpi_comm.size();
  }

  void SetSystem() override
  {
    A_ = MakeDiagonalMatrix();
    OpenSnPETScCall(MatCreateVecs(A_, &x_, &b_));
    OpenSnPETScCall(KSPSetOperators(ksp_, A_, A_));
  }

  void PostSetupCallback() override
  {
    if (failed_)
      return;
    failed_ = true;
    held_ksp.Hold(ksp_);
    held_solution.Hold(x_);
    held_rhs.Hold(b_);
    throw std::runtime_error("The first setup fails.");
  }

  void SetInitialGuess() override { OpenSnPETScCall(VecSet(x_, 0.0)); }
  void SetRHS() override { OpenSnPETScCall(VecSet(b_, kLoad)); }

private:
  bool failed_ = false;
};

class FailOnceNonLinearSolver : public PETScNonLinearSolver
{
public:
  FailOnceNonLinearSolver()
    : PETScNonLinearSolver(std::make_shared<NonLinearSolverContext>(), MakeParameters())
  {
  }

  using PETScNonLinearSolver::IsSystemSet;

  bool HasObjects() const { return nl_solver_ or J_ or x_ or r_; }
  Vec GetSolution() const { return x_; }

  HeldObject held_snes, held_solution;

protected:
  void SetSystemSize() override
  {
    num_local_dofs_ = 1;
    num_global_dofs_ = mpi_comm.size();
  }

  void SetSystem() override
  {
    J_ = MakeDiagonalMatrix();
    OpenSnPETScCall(MatCreateVecs(J_, &x_, &r_));
  }

  void SetFunction() override { OpenSnPETScCall(SNESSetFunction(nl_solver_, r_, Residual, J_)); }

  void SetJacobian() override
  {
    OpenSnPETScCall(SNESSetJacobian(nl_solver_, J_, J_, KeepJacobian, nullptr));
  }

  void PostSetupCallback() override
  {
    if (failed_)
      return;
    failed_ = true;
    held_snes.Hold(nl_solver_);
    held_solution.Hold(x_);
    throw std::runtime_error("The first setup fails.");
  }

  void SetInitialGuess() override { OpenSnPETScCall(VecSet(x_, 0.0)); }

private:
  static InputParameters MakeParameters()
  {
    auto params = PETScNonLinearSolverOptions::GetInputParameters();
    ParameterBlock block;
    block.AddParameter("name", std::string("fail_once_"));
    params.AssignParameters(block);
    return params;
  }

  /// Computes r = A x - b, with A as the context.
  static PetscErrorCode Residual(SNES /*snes*/, Vec x, Vec r, void* matrix)
  {
    OpenSnPETScCall(MatMult(static_cast<Mat>(matrix), x, r));
    OpenSnPETScCall(VecShift(r, -kLoad));
    return PETSC_SUCCESS;
  }

  /// The Jacobian is the constant matrix, which is already assembled.
  static PetscErrorCode KeepJacobian(
    SNES /*snes*/, Vec /*x*/, Mat /*jacobian*/, Mat /*preconditioner*/, void* /*context*/)
  {
    return PETSC_SUCCESS;
  }

  bool failed_ = false;
};

} // namespace

TEST(PETScSolverSetupTest, LinearSolverReleasesAFailedSetup)
{
  FailOnceLinearSolver solver;
  EXPECT_THROW(solver.Setup(), std::runtime_error);
  EXPECT_FALSE(solver.HasObjects());
  EXPECT_EQ(solver.held_ksp.GetReferenceCount(), 1);
  EXPECT_EQ(solver.held_solution.GetReferenceCount(), 1);
  EXPECT_EQ(solver.held_rhs.GetReferenceCount(), 1);

  solver.Setup();
  EXPECT_TRUE(solver.HasObjects());
  solver.Solve();
  ExpectSolution(solver.GetSolution());
}

TEST(PETScSolverSetupTest, NonLinearSolverReleasesAFailedSetup)
{
  FailOnceNonLinearSolver solver;
  EXPECT_FALSE(solver.IsSystemSet());
  EXPECT_THROW(solver.Setup(), std::runtime_error);
  EXPECT_FALSE(solver.IsSystemSet());
  EXPECT_FALSE(solver.HasObjects());
  EXPECT_EQ(solver.held_snes.GetReferenceCount(), 1);
  EXPECT_EQ(solver.held_solution.GetReferenceCount(), 1);

  solver.Setup();
  EXPECT_TRUE(solver.HasObjects());
  EXPECT_TRUE(solver.IsSystemSet());
  solver.Solve();
  EXPECT_TRUE(solver.IsConverged());
  ExpectSolution(solver.GetSolution());

  solver.Setup();
  EXPECT_TRUE(solver.IsSystemSet());
  EXPECT_FALSE(solver.IsConverged());
  solver.Solve();
  EXPECT_TRUE(solver.IsConverged());
  ExpectSolution(solver.GetSolution());
}
