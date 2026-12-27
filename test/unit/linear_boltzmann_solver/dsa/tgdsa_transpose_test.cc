// SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/discrete_ordinates_problem.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/acceleration/tgdsa.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/preconditioning/lbs_shell_operations.h"
#include "modules/diffusion/diffusion_mip_solver.h"
#include "framework/materials/multi_group_xs/multi_group_xs.h"
#include "framework/math/petsc_utils/petsc_utils.h"
#include "framework/math/quadratures/angular/product_quadrature.h"
#include "framework/mesh/logical_volume/rpp_logical_volume.h"
#include "framework/parameters/parameter_block.h"
#include "framework/runtime.h"
#include "test/unit/common/mesh_builders.h"
#include "test/unit/linear_boltzmann_solver/scoped_xs_file.h"
#include <gtest/gtest.h>
#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <filesystem>
#include <fstream>
#include <memory>
#include <string>
#include <unistd.h>
#include <vector>

using namespace opensn;

namespace
{

constexpr int kNumGroups = 5;
/// TGDSA acts on the second groupset, which holds groups 2 to 4. Its first group differs from its
/// id, 1.
constexpr int kFirstGroup = 2;

/// Isotropic transfer [material][to][from], with sigma_t = 1 in every group. In material 0, group 2
/// feeds the pair (3, 4), so it has no weight in the spectrum. In material 1 the groups 2 to 4 are
/// all coupled.
using Transfer = std::array<std::array<double, kNumGroups>, kNumGroups>;
constexpr std::array<Transfer, 2> kTransfer = {{{{{0.3, 0.0, 0.0, 0.0, 0.0},
                                                  {0.2, 0.5, 0.0, 0.0, 0.0},
                                                  {0.1, 0.3, 0.4, 0.0, 0.0},
                                                  {0.1, 0.0, 0.5, 0.5, 0.3},
                                                  {0.2, 0.0, 0.0, 0.4, 0.6}}},
                                                {{{0.1, 0.0, 0.0, 0.0, 0.0},
                                                  {0.3, 0.2, 0.3, 0.1, 0.0},
                                                  {0.2, 0.5, 0.1, 0.2, 0.0},
                                                  {0.0, 0.2, 0.3, 0.3, 0.2},
                                                  {0.3, 0.0, 0.1, 0.2, 0.7}}}}};
/// P1 transfer, which enters only the diffusion coefficients: sigma_t minus the column sum in
/// forward mode, and minus the row sum in adjoint mode. In material 1 this difference is 1/32 for
/// group 3 in forward mode, below the void limit of the problem, and above the limit otherwise.
constexpr std::array<Transfer, 2> kTransferP1 = {{{{{0.0, 0.0, 0.0, 0.0, 0.0},
                                                    {0.0, 0.1, 0.0, 0.0, 0.0},
                                                    {0.0, 0.0, 0.1, 0.0, 0.0},
                                                    {0.0, 0.0, 0.0, 0.1, 0.0},
                                                    {0.0, 0.0, 0.0, 0.4, 0.2}}},
                                                  {{{0.0, 0.0, 0.0, 0.0, 0.0},
                                                    {0.0, 0.1, 0.0, 0.25, 0.0},
                                                    {0.0, 0.0, 0.1, 0.25, 0.0},
                                                    {0.0, 0.0, 0.0, 0.46875, 0.0},
                                                    {0.0, 0.0, 0.0, 0.0, 0.2}}}}};

std::shared_ptr<MultiGroupXS>
MakeXS(std::size_t material)
{
  const auto path = std::filesystem::temp_directory_path() /
                    ("opensn_tgdsa_transpose_r" + std::to_string(mpi_comm.rank()) + "_" +
                     std::to_string(getpid()) + ".xs");
  const test::ScopedXSFile file(path);
  {
    std::ofstream out(path);
    out << "NUM_GROUPS " << kNumGroups << "\nNUM_MOMENTS 2\nSIGMA_T_BEGIN\n";
    for (int g = 0; g < kNumGroups; ++g)
      out << g << " 1.0\n";
    out << "SIGMA_T_END\nTRANSFER_MOMENTS_BEGIN\n";
    for (int ell = 0; ell < 2; ++ell)
    {
      const auto& transfer = ell == 0 ? kTransfer[material] : kTransferP1[material];
      for (int to = 0; to < kNumGroups; ++to)
        for (int from = 0; from < kNumGroups; ++from)
          out << "M_GFROM_GTO_VAL " << ell << " " << from << " " << to << " " << transfer[to][from]
              << "\n";
    }
    out << "TRANSFER_MOMENTS_END\n";
  }
  return std::make_shared<MultiGroupXS>(MultiGroupXS::LoadFromOpenSn(path.string()));
}

std::shared_ptr<DiscreteOrdinatesProblem>
MakeProblem(const std::shared_ptr<Mesh>& grid,
            const std::vector<std::shared_ptr<MultiGroupXS>>& materials,
            bool adjoint,
            const std::string& method)
{
  const auto quadrature =
    std::shared_ptr<AngularQuadrature>(std::make_shared<GLProductQuadrature1DSlab>(4, 0));
  ParameterBlock groupsets("groupsets");
  groupsets.ChangeToArray();
  for (const auto& groups : {std::vector<int>{0, kFirstGroup - 1}, {kFirstGroup, kNumGroups - 1}})
  {
    ParameterBlock groupset(std::to_string(groupsets.GetNumParameters()));
    groupset.AddParameter(ParameterBlock("groups_from_to", groups));
    groupset.AddParameter("angular_quadrature", quadrature);
    groupset.AddParameter("inner_linear_method", method);
    groupset.AddParameter("apply_tgdsa", groups[0] == kFirstGroup);
    groupset.AddParameter("tgdsa_l_abs_tol", 1.0e-13);
    groupsets.AddParameter(groupset);
  }
  ParameterBlock xs_map("xs_map");
  xs_map.ChangeToArray();
  for (int block = 0; block < 2; ++block)
  {
    ParameterBlock entry(std::to_string(block));
    entry.AddParameter(ParameterBlock("block_ids", std::vector<int>{block}));
    entry.AddParameter("xs", materials[block]);
    xs_map.AddParameter(entry);
  }
  ParameterBlock options("options");
  options.AddParameter("adjoint", adjoint);
  options.AddParameter("dsa_void_sigma_tr", 0.05);
  ParameterBlock params;
  params.AddParameter("mesh", grid);
  params.AddParameter("num_groups", kNumGroups);
  params.AddParameter(groupsets);
  params.AddParameter(xs_map);
  params.AddParameter(options);
  return DiscreteOrdinatesProblem::Create(params);
}

/// 12 cells of 0.5 cm, with material 1 from 2 cm to 4.5 cm.
std::shared_ptr<Mesh>
MakeGrid()
{
  auto grid = BuildLineMesh(6.0, 12, 0.0);
  grid->SetUniformBlockID(0);
  ParameterBlock box;
  box.AddParameter("infx", true);
  box.AddParameter("infy", true);
  box.AddParameter("zmin", 2.0);
  box.AddParameter("zmax", 4.5);
  grid->SetBlockIDFromLogicalVolume(*RPPLogicalVolume::Create(box), 1, true);
  return grid;
}

/// Returns `flux`, a flux block of the second groupset, with the TGDSA correction for the change
/// `phi` of that block. Without `keep_zeros`, the call relies on the default.
std::vector<double>
Correct(DiscreteOrdinatesProblem& problem,
        const std::vector<double>& phi,
        std::vector<double> flux,
        bool keep_zeros)
{
  const auto& groupset = problem.GetGroupsets().at(1);
  std::vector<double> theta;
  TGDSA::AssembleDeltaPhiVector(problem, groupset, phi, theta);
  groupset.tgdsa_solver->Assemble_b(theta);
  groupset.tgdsa_solver->Solve(theta);
  if (keep_zeros)
    TGDSA::DisassembleDeltaPhiVector(problem, groupset, theta, flux, true);
  else
    TGDSA::DisassembleDeltaPhiVector(problem, groupset, theta, flux);
  return flux;
}

} // namespace

// With B the scattering between the groups of the groupset, xi the forward spectrum, and P the
// symmetric solve with the forward diffusion coefficients, the forward correction of b is xi P 1^T
// B b and the adjoint correction of a is 1 P xi^T B^T a. In the inner product of the flux space,
// therefore, <B^T a, forward correction of b> = <adjoint correction of a, B b> for all a and b.
TEST(TGDSATransposeTest, AdjointCorrectionIsTransposeOfForward)
{
  const auto grid = MakeGrid();

  // Both problems share the cross sections, and both exist before either is used.
  const std::vector<std::shared_ptr<MultiGroupXS>> materials = {MakeXS(0), MakeXS(1)};
  const auto forward = MakeProblem(grid, materials, false, "classic_richardson");
  const auto adjoint = MakeProblem(grid, materials, true, "petsc_gmres");

  // Material 1 is a slab of 2.5 cm with walls on both sides, so group 3 has D = V / S = 1.25. The
  // other groups have D = 1 / (3 sigma_tr), with the forward sigma_tr = 0.9 and 0.8.
  for (const auto& problem : {forward, adjoint})
  {
    const auto& info =
      problem->GetGroupsets().at(1).tg_acceleration_info_.map_mat_id_2_tginfo.at(1);
    const auto& xi = info.spectrum;
    EXPECT_NEAR(info.collapsed_D, xi[2] / 2.7 + 1.25 * xi[3] + xi[4] / 2.4, 1.0e-12);
  }

  const auto& sdm = forward->GetSpatialDiscretization();
  const auto& layout = forward->GetFluxMomentLayout();
  std::vector<double> a(forward->GetLocalNodeCount() * (kNumGroups - kFirstGroup));
  std::vector<double> b(a.size());
  for (std::size_t i = 0; i < a.size(); ++i)
  {
    // Every ninth entry of a, always in group 3, is zero. The residual there still counts.
    if (i % 9 != 1)
      a[i] = 2.0 + std::sin(1.0 + 7.0 * static_cast<double>(i) + mpi_comm.rank());
    b[i] = 2.0 + std::cos(2.0 + 5.0 * static_cast<double>(i) + mpi_comm.rank());
  }
  const std::vector<double> zero(a.size(), 0.0);
  const auto forward_of_b = Correct(*forward, b, zero, false);
  const auto adjoint_of_a = Correct(*adjoint, a, zero, false);

  std::array<double, 2> local_products = {0.0, 0.0};
  for (const auto& cell : grid->GetLocalCells())
  {
    const auto& transfer = kTransfer[cell->block_id];
    const auto& mass = forward->GetUnitCellMatrices()[cell->local_id].intV_shapeI_shapeJ;
    const auto num_nodes = sdm.GetCellMapping(*cell).GetNumNodes();
    const auto dof = [&](std::size_t i, int g)
    { return layout.MapBlockDOF(sdm.MapDOFLocal(*cell, i), 0, g); };
    for (std::size_t i = 0; i < num_nodes; ++i)
    {
      // Each cell uses the spectrum of its own material. Only that of material 0 omits group 2.
      EXPECT_EQ(forward_of_b[dof(i, kFirstGroup)] == 0.0, cell->block_id == 0);
      // The adjoint correction is the same in every group, with or without a weight.
      EXPECT_NE(adjoint_of_a[dof(i, kFirstGroup)], 0.0);
      for (int g = kFirstGroup + 1; g < kNumGroups; ++g)
        EXPECT_DOUBLE_EQ(adjoint_of_a[dof(i, g)], adjoint_of_a[dof(i, kFirstGroup)]);
      for (std::size_t j = 0; j < num_nodes; ++j)
        for (int g = kFirstGroup; g < kNumGroups; ++g)
          for (int gp = kFirstGroup; gp < kNumGroups; ++gp)
            if (g != gp)
            {
              local_products[0] +=
                mass(i, j) * transfer[gp][g] * a[dof(i, gp)] * forward_of_b[dof(j, g)];
              local_products[1] +=
                mass(i, j) * adjoint_of_a[dof(i, g)] * transfer[g][gp] * b[dof(j, gp)];
            }
    }
  }
  std::array<double, 2> products{};
  mpi_comm.all_reduce(local_products.data(), 2, products.data(), mpi::op::sum<double>());
  EXPECT_NEAR(products[1] / products[0], 1.0, 1.0e-10);
}

// By default, a flux of zero is corrected too. With keep_zeros, it stays zero, and the other groups
// get the full correction. The preconditioner does not keep zeros, whatever the method of the
// groupset. GMRES and BiCGStab assume a linear one, and the nonlinear k-eigenvalue solver uses it
// with any of the methods.
TEST(TGDSATransposeTest, OnlyKeepZerosLeavesZeroFlux)
{
  const auto grid = MakeGrid();
  const std::vector<std::shared_ptr<MultiGroupXS>> materials = {MakeXS(0), MakeXS(1)};
  constexpr std::size_t n = kNumGroups - kFirstGroup;
  for (const std::string method : {"classic_richardson", "petsc_richardson", "petsc_gmres"})
  {
    const auto problem = MakeProblem(grid, materials, true, method);
    std::vector<double> flux(problem->GetLocalNodeCount() * n, 0.5);
    for (std::size_t i = 1; i < flux.size(); i += n)
      flux[i] = 0.0;
    const auto full = Correct(*problem, flux, flux, false);
    const auto kept = Correct(*problem, flux, flux, true);

    Vec vec = CreateVector(static_cast<int64_t>(flux.size()),
                           static_cast<int64_t>(problem->GetGlobalNodeCount() * n));
    {
      ScopedVecArray<false> values(vec);
      std::copy(flux.begin(), flux.end(), values.Get());
      values.Restore();
    }
    ASSERT_EQ(WGDSA_TGDSA_PreConditionerMult2(problem->GetWGSContext(1), vec, vec), PETSC_SUCCESS);
    ScopedVecArray<true> preconditioned(vec);
    for (std::size_t i = 0; i < flux.size(); ++i)
    {
      EXPECT_NE(full[i], flux[i]);
      EXPECT_EQ(kept[i], flux[i] == 0.0 ? 0.0 : full[i]);
      EXPECT_DOUBLE_EQ(preconditioned.Get()[i], full[i]);
    }
    preconditioned.Restore();
    OpenSnPETScCall(VecDestroy(&vec));
  }
}
