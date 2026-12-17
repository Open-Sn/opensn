// SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#include "gmock/gmock.h"
#include "test/unit/common/mesh_builders.h"

#include "modules/diffusion/diffusion_pwlc_solver.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/acceleration/acceleration.h"

#include "framework/math/spatial_discretization/finite_element/piecewise_linear/piecewise_linear_continuous.h"
#include "framework/math/spatial_discretization/finite_element/unit_cell_matrices.h"
#include "framework/math/spatial_discretization/finite_element/unit_cell_matrix_store.h"
#include "test/unit/common/unit_cell_integrals.h"
#include "framework/mesh/mesh/mesh.h"
#include "framework/runtime.h"

#include <algorithm>
#include <cmath>
#include <filesystem>
#include <string>
#include <limits>
#include <functional>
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

  UnitCellMatrixStore unit_cell_matrices(sdm);

  DiffusionPWLCSolver solver("PWLCDirichlet",
                             sdm,
                             uk_man,
                             bcs,
                             matid_2_xs_map,
                             unit_cell_matrices,
                             ComputeLocalUnitCellDiffusionIntegrals(sdm),
                             false,
                             false);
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
        // std::max would skip a NaN, so a non-finite value counts as an infinite error.
        local_max = std::isfinite(value) ? std::max(local_max, std::fabs(value - exact))
                                         : std::numeric_limits<double>::infinity();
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

namespace
{

/**
 * Solves -div(grad u) = 0 on the triangle mesh rz_tri_coarse.msh with the condition that `bc_for`
 * gives for each boundary name, and checks that the full and the right-hand-side assemblies both
 * reproduce `exact` at every node. A linear exact solution is reproduced exactly by linear
 * continuous finite elements.
 */
void
ExpectTriangleMeshSolution(const std::function<BoundaryCondition(const std::string&)>& bc_for,
                           const std::function<double(const Vector3&)>& exact,
                           const std::string& name)
{
  const auto mfile =
    std::filesystem::path(OPENSN_TEST_ROOT) / "assets" / "mesh" / "rz_tri_coarse.msh";
  auto grid = BuildMeshFromFile(mfile);
  grid->SetUniformBlockID(0);
  grid->SetOrthogonalBoundaries();

  std::shared_ptr<SpatialDiscretization> sdm_ptr = PieceWiseLinearContinuous::New(grid);
  const auto& sdm = *sdm_ptr;
  const auto& uk_man = sdm.UNITARY_UNKNOWN_MANAGER;
  const size_t num_local_dofs = sdm.GetNumLocalAndGhostDOFs(uk_man);

  std::map<uint64_t, BoundaryCondition> bcs;
  for (const auto& [bid, boundary_name] : grid->GetBoundaryIDMap())
    bcs[bid] = bc_for(boundary_name);

  std::map<unsigned int, Multigroup_D_and_sigR> matid_2_xs_map;
  matid_2_xs_map.insert(std::make_pair(0, Multigroup_D_and_sigR{{1.0}, {0.0}}));

  UnitCellMatrixStore unit_cell_matrices(sdm);

  DiffusionPWLCSolver solver(name,
                             sdm,
                             uk_man,
                             bcs,
                             matid_2_xs_map,
                             unit_cell_matrices,
                             ComputeLocalUnitCellDiffusionIntegrals(sdm),
                             false,
                             false);
  solver.options.residual_tolerance = 1.0e-14;
  solver.options.max_iters = 1000;
  solver.Initialize();

  const std::vector<double> q_vector(num_local_dofs, 0.0);
  std::vector<double> u(num_local_dofs, 0.0);

  auto max_nodal_error = [&]()
  {
    double local_max = 0.0;
    for (const auto& cell : grid->GetLocalCells())
    {
      const auto nodes = sdm.GetCellMapping(*cell).GetNodeLocations();
      for (size_t i = 0; i < nodes.size(); ++i)
      {
        const double value = u[sdm.MapDOFLocal(*cell, i, uk_man, 0, 0)];
        // std::max would skip a NaN, so a non-finite value counts as an infinite error.
        local_max = std::isfinite(value) ? std::max(local_max, std::fabs(value - exact(nodes[i])))
                                         : std::numeric_limits<double>::infinity();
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

} // namespace

// On an unstructured triangle mesh some triangles touch a boundary vertex without a boundary face.
// The node is Dirichlet for those cells too, so their terms must not enter its row. With
// u = 1 + x, D = 1, no source, Dirichlet values on xmin and xmax, and zero flux on ymin and ymax,
// linear continuous finite elements reproduce u exactly at every node. On several ranks the
// Dirichlet vertices of ghost cells must be marked too.
TEST(DiffusionPWLC, DirichletNodeTouchedOnlyAtAVertex)
{
  ExpectTriangleMeshSolution(
    [](const std::string& name) -> BoundaryCondition
    {
      if (name == "xmin")
        return {BCType::DIRICHLET, {1.0, 0.0, 0.0}};
      if (name == "xmax")
        return {BCType::DIRICHLET, {2.0, 0.0, 0.0}};
      return {BCType::ROBIN, {0.0, 1.0, 0.0}};
    },
    [](const Vector3& point) { return 1.0 + point.x; },
    "PWLCVertexTouch");
}

// The Robin condition a u + b D du/dn = f with a = b = f = 1 on ymin and ymax, and Dirichlet value
// 1 on xmin and xmax, has the solution u = 1. The Robin matrix term a/b is nonzero, and the Robin
// faces meet the Dirichlet vertices, so it is lifted into the right-hand side there.
TEST(DiffusionPWLC, RobinLiftingNextToDirichletVertices)
{
  ExpectTriangleMeshSolution(
    [](const std::string& name) -> BoundaryCondition
    {
      if (name == "xmin" or name == "xmax")
        return {BCType::DIRICHLET, {1.0, 0.0, 0.0}};
      return {BCType::ROBIN, {1.0, 1.0, 1.0}};
    },
    [](const Vector3& /*point*/) { return 1.0; },
    "PWLCRobinLifting");
}
