// SPDX-FileCopyrightText: 2024 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#include "gmock/gmock.h"
#include "test/unit/common/mesh_builders.h"
#include "framework/mesh/mesh/mesh.h"
#include "framework/math/spatial_discretization/finite_element/piecewise_linear/piecewise_linear_continuous.h"
#include "framework/math/petsc_utils/petsc_utils.h"
#include "framework/field_functions/field_function_grid_based.h"
#include "framework/runtime.h"
#include "framework/logging/log.h"
#include "python/lib/console.h"
#include <memory>
#include <filesystem>

using namespace opensn;
namespace fs = std::filesystem;

namespace
{

void
math_SDM_Test01_Continuous(std::shared_ptr<Mesh> grid,
                           std::string sdm_type,
                           bool export_vtk,
                           double gold)
{
  opensn::log.Log() << "Global num cells: " << grid->GetGlobalNumberOfCells();

  // Make SDM method
  std::shared_ptr<SpatialDiscretization> sdm_ptr;
  bool is_DG = false;
  {
    using namespace opensn;
    if (sdm_type == "PWLC")
      sdm_ptr = PieceWiseLinearContinuous::New(grid);
    else
      OpenSnInvalidArgument("Unsupported sdm_type \"" + sdm_type + "\"");
  }

  auto& sdm = *sdm_ptr;

  const auto& OneDofPerNode = sdm.UNITARY_UNKNOWN_MANAGER;

  const auto num_local_dofs = sdm.GetNumLocalDOFs(OneDofPerNode);
  const auto num_global_dofs = sdm.GetNumGlobalDOFs(OneDofPerNode);

  opensn::log.Log() << "Num local DOFs: " << num_local_dofs;
  opensn::log.Log() << "Num globl DOFs: " << num_global_dofs;

  // Initializes Mats and Vecs
  const auto n = static_cast<PetscInt>(num_local_dofs);
  const auto N = static_cast<PetscInt>(num_global_dofs);
  Mat A;
  Vec x, b;

  A = CreateSquareMatrix(n, N);
  x = CreateVector(n, N);
  b = CreateVector(n, N);

  std::vector<int64_t> nodal_nnz_in_diag;
  std::vector<int64_t> nodal_nnz_off_diag;
  sdm.BuildSparsityPattern(nodal_nnz_in_diag, nodal_nnz_off_diag, OneDofPerNode);

  InitMatrixSparsity(A, nodal_nnz_in_diag, nodal_nnz_off_diag);

  // Assemble the system
  opensn::log.Log() << "Assembling system: ";
  for (std::uint32_t cell_local_id = 0; cell_local_id < grid->GetLocalCellCount(); ++cell_local_id)
  {
    const auto& cell = grid->GetLocalCell(cell_local_id);
    const auto& cell_mapping = sdm.GetLocalCellMapping(cell_local_id);
    const auto fe_vol_data = cell_mapping.MakeVolumetricFiniteElementData();
    const size_t num_nodes = cell_mapping.GetNumNodes();

    const auto [domain_nodes, bndry_nodes] = sdm.MakeCellInternalAndBndryNodeIDs(cell_local_id);

    DenseMatrix<double> Acell(num_nodes, num_nodes, 0.0);
    Vector<double> cell_rhs(num_nodes, 0.0);

    // Assemble continuous kernels
    {
      const auto& shape = fe_vol_data.GetShapeValues();
      const auto& shape_grad = fe_vol_data.GetShapeGradValues();
      const auto& JxW = fe_vol_data.GetJxWValues();
      for (size_t i = 0; i < num_nodes; ++i)
      {
        if (bndry_nodes.find(i) != bndry_nodes.end())
          continue;
        for (size_t j = 0; j < num_nodes; ++j)
        {
          if (bndry_nodes.find(j) != bndry_nodes.end())
            continue;
          double entry_aij = 0.0;
          for (size_t qp : fe_vol_data.GetQuadraturePointIndices())
            entry_aij += shape_grad[i][qp].Dot(shape_grad[j][qp]) * JxW[qp];

          Acell(i, j) = entry_aij;
        } // for j
        for (size_t qp : fe_vol_data.GetQuadraturePointIndices())
          cell_rhs(i) += 1.0 * shape[i][qp] * JxW[qp];
      } // for i
    } // continuous kernels

    // Apply dirichlet BCs
    for (auto i : bndry_nodes)
    {
      Acell(i, i) = 1.0;
      cell_rhs(i) = 0.0;
    }

    // Develop node mapping
    std::vector<PetscInt> imap(num_nodes, 0); // node-mapping
    for (size_t i = 0; i < num_nodes; ++i)
      imap[i] = static_cast<PetscInt>(sdm.MapDOF(cell.global_id, i));

    // Assembly into system
    for (size_t i = 0; i < num_nodes; ++i)
    {
      for (size_t j = 0; j < num_nodes; ++j)
        MatSetValue(A, imap[i], imap[j], Acell(i, j), ADD_VALUES);

      VecSetValue(b, imap[i], cell_rhs(i), ADD_VALUES);
    } // for i
  } // for cell

  opensn::log.Log() << "Global assembly";

  MatAssemblyBegin(A, MAT_FINAL_ASSEMBLY);
  MatAssemblyEnd(A, MAT_FINAL_ASSEMBLY);
  VecAssemblyBegin(b);
  VecAssemblyEnd(b);

  opensn::log.Log() << "Done global assembly";

  // Create Krylov Solver
  opensn::log.Log() << "Solving: ";
  auto petsc_solver =
    CreateCommonKrylovSolverSetup(A, "PWLCDiffSolver", KSPCG, PCHYPRE, 0.0, 1.0e-9, 15);

  PC pc;
  KSPGetPC(petsc_solver.ksp, &pc);
  PCHYPRESetType(pc, "boomeramg");
  std::vector<std::string> pc_options = {"pc_hypre_boomeramg_agg_nl 1",
                                         "pc_hypre_boomeramg_P_max 4",
                                         "pc_hypre_boomeramg_grid_sweeps_coarse 1",
                                         "pc_hypre_boomeramg_max_levels 25",
                                         "pc_hypre_boomeramg_relax_type_all symmetric-SOR/Jacobi",
                                         "pc_hypre_boomeramg_coarsen_type HMIS",
                                         "pc_hypre_boomeramg_interp_type ext+i"};

  if (grid->GetDimension() == 2)
    pc_options.emplace_back("pc_hypre_boomeramg_strong_threshold 0.6");
  else if (grid->GetDimension() == 3)
    pc_options.emplace_back("pc_hypre_boomeramg_strong_threshold 0.7");

  for (const auto& option : pc_options)
    PetscOptionsInsertString(nullptr, ("-" + option).c_str());

  PCSetFromOptions(pc);
  KSPSetFromOptions(petsc_solver.ksp);

  // Solve
  KSPSolve(petsc_solver.ksp, b, x);
  KSPConvergedReason reason;
  KSPGetConvergedReason(petsc_solver.ksp, &reason);
  EXPECT_TRUE(reason == KSP_CONVERGED_ATOL);

  // Extract PETSc vector
  std::vector<double> field;
  sdm.LocalizePETScVector(x, field, OneDofPerNode);

  double local_max = field.front();
  for (auto val : field)
    local_max = std::max(val, local_max);

  double global_max;
  opensn::mpi_comm.all_reduce(local_max, global_max, mpi::op::max<double>());

  EXPECT_NEAR(global_max, gold, 1e-5);

  // Clean up
  KSPDestroy(&petsc_solver.ksp);

  VecDestroy(&x);
  VecDestroy(&b);
  MatDestroy(&A);

  opensn::log.Log() << "Done cleanup";

  // Create Field Function
  if (export_vtk)
  {
    auto ff =
      std::make_shared<FieldFunctionGridBased>("Phi", sdm_ptr, Unknown(UnknownType::SCALAR));

    ff->UpdateFieldVector(field);

    FieldFunctionGridBased::ExportMultipleToPVTU("ZSDM_Test", {ff});
  }
}

TEST(SDMTestPWLC, 1D_Ortho)
{
  if (opensn::mpi_comm.size() != 4)
    return;

  const unsigned int N = 100;
  const double L = 2.0;

  auto grid = BuildLineMesh(L, N, -L / 2);
  math_SDM_Test01_Continuous(grid, "PWLC", false, 0.5);
}

TEST(SDMTestPWLC, 2D_Ortho)
{
  if (opensn::mpi_comm.size() != 4)
    return;

  const unsigned int N = 100;
  const double L = 2.0;

  auto grid = BuildSquareMesh(L, N, -L / 2);
  math_SDM_Test01_Continuous(grid, "PWLC", false, 0.294697);
}

TEST(SDMTestPWLC, 3D_Ortho)
{
  if (opensn::mpi_comm.size() != 4)
    return;

  const unsigned int N = 30;
  const double L = 2.0;

  auto grid = BuildBoxMesh(L, N, -L / 2);
  math_SDM_Test01_Continuous(grid, "PWLC", false, 0.225042);
}

TEST(SDMTestPWLC, 2D_Tris)
{
  if (opensn::mpi_comm.size() != 4)
    return;

  fs::path mfile = fs::path(OPENSN_TEST_ROOT) / "assets" / "mesh" / "triangle_mesh2x2.obj";
  auto grid = BuildMeshFromFile(mfile);
  math_SDM_Test01_Continuous(grid, "PWLC", false, 0.303836);
}

TEST(SDMTestPWLC, 3D_Hexes)
{
  if (opensn::mpi_comm.size() != 4)
    return;

  fs::path mfile = fs::path(OPENSN_TEST_ROOT) / "assets" / "mesh" / "gmsh_all_hexes.vtu";
  auto grid = BuildMeshFromFile(mfile);
  math_SDM_Test01_Continuous(grid, "PWLC", false, 0.221298);
}

TEST(SDMTestPWLC, 3D_Tets)
{
  if (opensn::mpi_comm.size() != 4)
    return;

  fs::path mfile = fs::path(OPENSN_TEST_ROOT) / "assets" / "mesh" / "gmsh_all_tets.vtu";
  auto grid = BuildMeshFromFile(mfile);
  math_SDM_Test01_Continuous(grid, "PWLC", false, 0.226633);
}

TEST(SDMTestPWLC, GhostCellMapDOFLocal)
{
  if (opensn::mpi_comm.size() <= 1)
    return;

  const unsigned int N = 10;
  const double L = 2.0;
  auto grid = BuildSquareMesh(L, N, -L / 2);

  auto sdm_ptr = PieceWiseLinearContinuous::New(grid);
  const auto& sdm = *sdm_ptr;
  const auto& one_dof_per_node = sdm.UNITARY_UNKNOWN_MANAGER;

  const auto num_local_cells = grid->GetLocalCellCount();
  const auto num_ghost_cells = grid->GhostCellCount();
  const auto num_local_dofs = sdm.GetNumLocalDOFs(one_dof_per_node);
  const auto num_ghost_dofs = sdm.GetNumGhostDOFs(one_dof_per_node);

  ASSERT_GT(num_ghost_cells, 0);

  for (std::uint32_t cell_local_id = num_local_cells;
       cell_local_id < num_local_cells + num_ghost_cells;
       ++cell_local_id)
  {
    const auto& cell_mapping = sdm.GetLocalCellMapping(cell_local_id);
    const size_t num_nodes = cell_mapping.GetNumNodes();

    for (unsigned int node = 0; node < num_nodes; ++node)
    {
      const auto local_dof = sdm.MapDOFLocal(cell_local_id, node);
      EXPECT_LT(local_dof, num_local_dofs + num_ghost_dofs);
    }
  }
}

} // namespace
