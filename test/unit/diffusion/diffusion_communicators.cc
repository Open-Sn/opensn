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
} // namespace

TEST(DiffusionMIP, ConcurrentSolverCommunicators)
{
  auto grid = BuildLineMesh(1.0, 16, 0.0);
  grid->SetUniformBlockID(0);
  auto sdm = PieceWiseLinearDiscontinuous::New(grid);
  const auto& uk = sdm->UNITARY_UNKNOWN_MANAGER;
  std::vector<UnitCellMatrices> matrices(grid->GetLocalCellCount());
  for (const auto& cell : grid->GetLocalCells())
    matrices[cell->local_id] = ComputeUnitCellIntegrals(*sdm, *cell);

  auto make_solver = [&](const std::string& policy, double removal, const std::string& options = "")
  {
    const std::map<unsigned int, Multigroup_D_and_sigR> xs = {{0, {{0.5}, {removal}}}};
    auto solver = std::make_unique<DiffusionMIPSolver>(
      "CommTest", *sdm, uk, std::map<uint64_t, BoundaryCondition>{}, xs, matrices, true, false);
    solver->options.solver_policy = policy;
    solver->options.additional_options_string = options;
    solver->options.residual_tolerance = 1.0e-12;
    solver->Initialize();
    return solver;
  };

  // Energy-ordered WGDSA keeps one system per group alive. Check sharing directly so the
  // test is independent of the MPI implementation's limit on live communication contexts.
  auto first = make_solver("iterative", 1.0);
  auto second = make_solver("iterative", 2.0);
  EXPECT_EQ(MatrixComm(*first), MatrixComm(*second));
  auto automatic = make_solver("auto", 1.0);
  EXPECT_EQ(MatrixComm(*first) == MatrixComm(*automatic), opensn::mpi_comm.size() > 1);

  // Check isolation without requiring a parallel LU package to factor the matrices.
  auto direct = make_solver("direct", 1.0);
  auto custom = make_solver("petsc_options", 1.0);
  auto overridden = make_solver("iterative", 1.0, "-pc_type lu");
  EXPECT_NE(MatrixComm(*direct), MatrixComm(*first));
  EXPECT_NE(MatrixComm(*direct), MatrixComm(*custom));
  EXPECT_NE(MatrixComm(*custom), MatrixComm(*first));
  EXPECT_NE(MatrixComm(*overridden), MatrixComm(*first));
  EXPECT_NE(MatrixComm(*overridden), MatrixComm(*direct));

  {
    // Options of PETSC_OPTIONS carry the options prefix.
    PETScOptionsDatabase global("");
    global.Insert("-CommTest_ksp_type preonly");
    const PETScOptionsDatabase::Scope scope(global);
    auto from_global = make_solver("iterative", 1.0);
    EXPECT_NE(MatrixComm(*from_global), MatrixComm(*first));
  }

  // Without boundary terms, the exact solution for unit source is constant, 1 / removal.
  const std::vector<double> source(sdm->GetNumLocalDOFs(uk), 1.0);
  first->AssembleAand_b(source);
  second->AssembleAand_b(source);
  std::vector<double> phi(source.size());
  first->Solve(phi);
  for (double value : phi)
    EXPECT_NEAR(value, 1.0, 1.0e-9);
  first.reset();
  second->Solve(phi);
  for (double value : phi)
    EXPECT_NEAR(value, 0.5, 1.0e-9);
}
