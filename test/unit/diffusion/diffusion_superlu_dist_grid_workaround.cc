// SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

// Tests of the workaround in modules/diffusion/superlu_dist_grid_workaround.h. Delete this file
// with that header.

#include "modules/diffusion/superlu_dist_grid_workaround.h"

#ifdef OPENSN_SUPERLU_DIST_GRID_WORKAROUND

#include "test/unit/common/mesh_builders.h"
#include "modules/diffusion/diffusion_mip_solver.h"
#include "framework/math/spatial_discretization/finite_element/piecewise_linear/piecewise_linear_discontinuous.h"
#include "framework/math/spatial_discretization/finite_element/unit_cell_matrices.h"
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

TEST(DiffusionMIP, SuperLUDistGridWorkaroundCommunicators)
{
  auto grid = BuildLineMesh(1.0, 16, 0.0);
  grid->SetUniformBlockID(0);
  auto sdm = PieceWiseLinearDiscontinuous::New(grid);
  const auto& uk = sdm->UNITARY_UNKNOWN_MANAGER;
  std::vector<UnitCellMatrices> matrices(grid->GetLocalCellCount());
  for (const auto& cell : grid->GetLocalCells())
    matrices[cell->local_id] = ComputeUnitCellIntegrals(*sdm, *cell);

  auto make_solver = [&](const std::string& policy, const std::string& options = "")
  {
    const std::map<unsigned int, Multigroup_D_and_sigR> xs = {{0, {{0.5}, {1.0}}}};
    auto solver = std::make_unique<DiffusionMIPSolver>(
      "CommTest", *sdm, uk, std::map<uint64_t, BoundaryCondition>{}, xs, matrices, true, false);
    solver->options.solver_policy = policy;
    solver->options.additional_options_string = options;
    solver->Initialize();
    return solver;
  };

  // Iterative solvers share opensn::mpi_comm. A solver that can factor its matrix gets a
  // communicator of its own. Setting up a solver does not factor its matrix, so no parallel LU
  // package is needed.
  auto iterative = make_solver("iterative");
  auto automatic = make_solver("auto");
  EXPECT_EQ(MatrixComm(*iterative) == MatrixComm(*automatic), opensn::mpi_comm.size() > 1);

  auto direct = make_solver("direct");
  auto custom = make_solver("petsc_options");
  auto overridden = make_solver("iterative", "-pc_type lu");
  EXPECT_NE(MatrixComm(*direct), MatrixComm(*iterative));
  EXPECT_NE(MatrixComm(*direct), MatrixComm(*custom));
  EXPECT_NE(MatrixComm(*custom), MatrixComm(*iterative));
  EXPECT_NE(MatrixComm(*overridden), MatrixComm(*iterative));
  EXPECT_NE(MatrixComm(*overridden), MatrixComm(*direct));

  // Options of PETSC_OPTIONS carry the options prefix.
  PETScOptionsDatabase global("");
  global.Insert("-CommTest_ksp_type preonly");
  const PETScOptionsDatabase::Scope scope(global);
  auto from_global = make_solver("iterative");
  EXPECT_NE(MatrixComm(*from_global), MatrixComm(*iterative));
}

#endif
