// SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#include "test/unit/common/mesh_builders.h"
#include "modules/diffusion/diffusion_mip_solver.h"
#include "framework/math/spatial_discretization/finite_element/piecewise_linear/piecewise_linear_discontinuous.h"
#include "framework/math/spatial_discretization/finite_element/unit_cell_matrices.h"
#include "framework/runtime.h"
#include <gtest/gtest.h>
#include <algorithm>
#include <cmath>
#include <map>
#include <memory>
#include <string>
#include <vector>

using namespace opensn;

// A tolerance or iteration limit given in the PETSc options replaces the one in the solver options,
// as for every other PETSc option.
TEST(DiffusionMIP, PETScOptionsSetTheIterationLimit)
{
  auto grid = BuildLineMesh(1.0, 16, 0.0);
  grid->SetUniformBlockID(0);
  auto sdm = PieceWiseLinearDiscontinuous::New(grid);
  const auto& uk = sdm->UNITARY_UNKNOWN_MANAGER;
  std::vector<UnitCellMatrices> matrices(grid->GetLocalCellCount());
  for (const auto& cell : grid->GetLocalCells())
    matrices[cell->local_id] = ComputeUnitCellIntegrals(*sdm, *cell);

  // A source that varies across the slab, so that one conjugate gradient iteration does not solve
  // the system.
  std::vector<double> source(sdm->GetNumLocalDOFs(uk));
  for (std::size_t i = 0; i < source.size(); ++i)
    source[i] = 1.0 + static_cast<double>(i % 5);

  auto solve = [&](const std::string& petsc_options)
  {
    const std::map<unsigned int, Multigroup_D_and_sigR> xs = {{0, {{0.5}, {1.0}}}};
    DiffusionMIPSolver solver("ToleranceTest",
                              *sdm,
                              uk,
                              std::map<uint64_t, BoundaryCondition>{},
                              xs,
                              matrices,
                              true,
                              false);
    solver.options.solver_policy = "iterative";
    solver.options.residual_tolerance = 1.0e-12;
    solver.options.max_iters = 1000;
    solver.options.additional_options_string = petsc_options;
    solver.Initialize();
    solver.AssembleAand_b(source);
    std::vector<double> phi(source.size(), 0.0);
    solver.Solve(phi);
    return phi;
  };

  const auto converged = solve("-pc_type none");
  const auto limited = solve("-pc_type none -ksp_max_it 1");

  double local_diff = 0.0;
  for (std::size_t i = 0; i < converged.size(); ++i)
    local_diff = std::max(local_diff, std::abs(converged[i] - limited[i]));
  double diff = 0.0;
  opensn::mpi_comm.all_reduce(local_diff, diff, mpi::op::max<double>());

  // One iteration leaves an error of order the source variation, far above the converged solve's
  // tolerance.
  EXPECT_GT(diff, 1.0e-2);
}
