// SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#include "test/unit/common/mesh_builders.h"
#include "modules/diffusion/diffusion_mip_solver.h"
#include "framework/math/spatial_discretization/finite_element/piecewise_linear/piecewise_linear_discontinuous.h"
#include "framework/math/spatial_discretization/finite_element/unit_cell_matrices.h"
#include "framework/runtime.h"
#include <gtest/gtest.h>
#include <map>
#include <memory>
#include <string>
#include <vector>

using namespace opensn;

namespace
{

// PETSc uses an internal communicator for objects created on the same user communicator.
MPI_Comm
MatrixComm(const DiffusionSolver& solver)
{
  // PETSc's C API takes the common object header of an opaque Mat.
  // NOLINTNEXTLINE(cppcoreguidelines-pro-type-reinterpret-cast)
  return PetscObjectComm(reinterpret_cast<PetscObject>(solver.GetSystemMatrix()));
}

/// Diffusion solvers on a slab without boundary terms. With a unit source, the exact solution is
/// the constant 1 / removal.
class ConcurrentSolvers
{
public:
  ConcurrentSolvers()
    : grid_(BuildLineMesh(1.0, 16, 0.0)), sdm_(PieceWiseLinearDiscontinuous::New(grid_))
  {
    grid_->SetUniformBlockID(0);
    matrices_.resize(grid_->GetLocalCellCount());
    for (const auto& cell : grid_->GetLocalCells())
      matrices_[cell->local_id] = ComputeUnitCellIntegrals(*sdm_, *cell);
    source_.assign(sdm_->GetNumLocalDOFs(sdm_->UNITARY_UNKNOWN_MANAGER), 1.0);
  }

  std::unique_ptr<DiffusionMIPSolver>
  Make(const std::string& policy, double removal, const std::string& options = "") const
  {
    const std::map<unsigned int, Multigroup_D_and_sigR> xs = {{0, {{0.5}, {removal}}}};
    auto solver = std::make_unique<DiffusionMIPSolver>("CommTest",
                                                       *sdm_,
                                                       sdm_->UNITARY_UNKNOWN_MANAGER,
                                                       std::map<uint64_t, BoundaryCondition>{},
                                                       xs,
                                                       matrices_,
                                                       true,
                                                       false);
    solver->options.solver_policy = policy;
    solver->options.additional_options_string = options;
    solver->options.residual_tolerance = 1.0e-12;
    solver->Initialize();
    solver->AssembleAand_b(source_);
    return solver;
  }

  /// Solves and checks the solution against the exact one.
  void ExpectSolves(DiffusionMIPSolver& solver, double removal) const
  {
    std::vector<double> phi(source_.size());
    solver.Solve(phi);
    for (double value : phi)
      EXPECT_NEAR(value, 1.0 / removal, 1.0e-9);
  }

private:
  std::shared_ptr<Mesh> grid_;
  std::shared_ptr<PieceWiseLinearDiscontinuous> sdm_;
  std::vector<UnitCellMatrices> matrices_;
  std::vector<double> source_;
};

} // namespace

TEST(DiffusionMIP, ConcurrentSolverCommunicators)
{
  const ConcurrentSolvers solvers;
  // Energy-ordered WGDSA keeps one system per group alive. Check sharing directly so the
  // test is independent of the MPI implementation's limit on live communication contexts.
  auto first = solvers.Make("iterative", 1.0);
  auto second = solvers.Make("iterative", 2.0);
  EXPECT_EQ(MatrixComm(*first), MatrixComm(*second));

  solvers.ExpectSolves(*first, 1.0);
  first.reset();
  solvers.ExpectSolves(*second, 2.0);
}

// Direct solvers that coexist, are destroyed and are rebuilt, as the WGDSA and TGDSA solvers of a
// problem are when its cross sections change. With SuperLU_DIST, the factorizations of solvers on
// one communicator share a process grid while only one of them uses it.
TEST(DiffusionMIP, ConcurrentDirectSolvers)
{
  const ConcurrentSolvers solvers;
#ifdef PETSC_HAVE_SUPERLU_DIST
  const std::string options = "-pc_factor_mat_solver_type superlu_dist";
#else
  if (opensn::mpi_comm.size() > 1)
    GTEST_SKIP() << "Requires PETSc with SuperLU_DIST";
  const std::string options;
#endif
  // The other PETSc objects of a problem keep its communicator alive while it rebuilds its
  // diffusion solvers. An iterative solver does that here.
  auto keeper = solvers.Make("iterative", 1.0);
  auto first = solvers.Make("direct", 1.0, options);
  solvers.ExpectSolves(*first, 1.0);
  auto second = solvers.Make("direct", 2.0, options);
  solvers.ExpectSolves(*second, 2.0);
  solvers.ExpectSolves(*first, 1.0);

  second.reset();
  solvers.ExpectSolves(*first, 1.0);
  first.reset();

  first = solvers.Make("direct", 4.0, options);
  second = solvers.Make("direct", 8.0, options);
  solvers.ExpectSolves(*first, 4.0);
  solvers.ExpectSolves(*second, 8.0);
  solvers.ExpectSolves(*keeper, 1.0);
}
