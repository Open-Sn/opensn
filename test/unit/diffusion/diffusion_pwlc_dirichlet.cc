// SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#include "gmock/gmock.h"
#include "test/unit/common/mesh_builders.h"

#include "modules/diffusion/diffusion_pwlc_solver.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/acceleration/acceleration.h"

#include "framework/math/spatial_discretization/finite_element/piecewise_linear/piecewise_linear_continuous.h"
#include "framework/math/spatial_discretization/finite_element/unit_cell_matrices.h"
#include "framework/mesh/mesh/mesh.h"
#include "framework/runtime.h"

#include <algorithm>
#include <cmath>
#include <map>
#include <memory>
#include <vector>

using namespace opensn;

// Slab -D u'' = q on [0, L] with u(0) = g_left and u(L) = g_right. The exact solution
// u(z) = g_left + (g_right - g_left) z / L + q z (L - z) / (2 D) is quadratic, and linear
// continuous finite elements reproduce it exactly at the nodes. Nonzero Dirichlet values need the
// lifting term -A_ij g_j in the rows next to the boundary, in both the full and the RHS assembly.
TEST(DiffusionPWLC, NonzeroDirichletIsNodallyExact)
{
  constexpr double L = 4.0;
  constexpr double D = 0.5;
  constexpr double q = 1.0;
  constexpr double g_left = 1.0;
  constexpr double g_right = 2.0;

  auto grid = BuildLineMesh(L, 40, 0.0);
  grid->SetUniformBlockID(0);
  grid->SetOrthogonalBoundaries();

  std::shared_ptr<SpatialDiscretization> sdm_ptr = PieceWiseLinearContinuous::New(grid);
  const auto& sdm = *sdm_ptr;
  const auto& uk_man = sdm.UNITARY_UNKNOWN_MANAGER;
  const size_t num_local_dofs = sdm.GetNumLocalAndGhostDOFs(uk_man);

  // The 1D mesh lies along z.
  std::map<uint64_t, BoundaryCondition> bcs;
  for (const auto& [bid, name] : grid->GetBoundaryIDMap())
    bcs[bid] = {BCType::DIRICHLET, {name == "zmin" ? g_left : g_right, 0.0, 0.0}};

  std::map<unsigned int, Multigroup_D_and_sigR> matid_2_xs_map;
  matid_2_xs_map.insert(std::make_pair(0, Multigroup_D_and_sigR{{D}, {0.0}}));

  std::vector<UnitCellMatrices> unit_cell_matrices(grid->GetLocalCellCount());
  for (const auto& cell : grid->GetLocalCells())
    unit_cell_matrices[cell->local_id] = ComputeUnitCellIntegrals(sdm, *cell);

  DiffusionPWLCSolver solver(
    "PWLCDirichlet", sdm, uk_man, bcs, matid_2_xs_map, unit_cell_matrices, false, false);
  solver.options.residual_tolerance = 1.0e-14;
  solver.options.max_iters = 1000;
  solver.Initialize();

  const std::vector<double> q_vector(num_local_dofs, q);
  std::vector<double> u(num_local_dofs, 0.0);

  auto max_nodal_error = [&]()
  {
    double local_max = 0.0;
    for (const auto& cell : grid->GetLocalCells())
    {
      const auto& cell_mapping = sdm.GetCellMapping(*cell);
      const auto nodes = cell_mapping.GetNodeLocations();
      for (size_t i = 0; i < nodes.size(); ++i)
      {
        const double z = nodes[i].z;
        const double exact = g_left + (g_right - g_left) * z / L + q * z * (L - z) / (2.0 * D);
        const double value = u[sdm.MapDOFLocal(*cell, i, uk_man, 0, 0)];
        local_max = std::max(local_max, std::fabs(value - exact));
      }
    }
    double global_max = 0.0;
    opensn::mpi_comm.all_reduce(local_max, global_max, mpi::op::max<double>());
    return global_max;
  };

  solver.AssembleAand_b(q_vector);
  solver.Solve(u);
  EXPECT_LT(max_nodal_error(), 1.0e-10);

  std::fill(u.begin(), u.end(), 0.0);
  solver.Assemble_b(q_vector);
  solver.Solve(u);
  EXPECT_LT(max_nodal_error(), 1.0e-10);
}
