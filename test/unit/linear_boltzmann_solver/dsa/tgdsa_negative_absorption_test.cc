// SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/discrete_ordinates_problem.h"
#include "framework/materials/multi_group_xs/multi_group_xs.h"
#include "framework/math/linear_solver/linear_solver.h"
#include "framework/math/quadratures/angular/product_quadrature.h"
#include "framework/mesh/logical_volume/rpp_logical_volume.h"
#include "framework/parameters/parameter_block.h"
#include "framework/runtime.h"
#include "test/unit/common/mesh_builders.h"
#include "test/unit/linear_boltzmann_solver/scoped_xs_file.h"
#include <gtest/gtest.h>
#include <cstddef>
#include <filesystem>
#include <fstream>
#include <memory>
#include <string>
#include <unistd.h>
#include <utility>
#include <vector>

using namespace opensn;

namespace
{

/// Three groups with a total cross section of 1, where groups 0 and 1 scatter with `sigma` into
/// each group below. No transfer forms a cycle, so the spectrum is flat, and the collapsed
/// absorption is 1 - sigma.
std::shared_ptr<MultiGroupXS>
MakeXS(double sigma)
{
  const auto path = std::filesystem::temp_directory_path() /
                    ("opensn_tgdsa_negative_absorption_r" + std::to_string(mpi_comm.rank()) + "_" +
                     std::to_string(getpid()) + ".xs");
  const test::ScopedXSFile file(path);
  {
    std::ofstream out(path);
    out << "NUM_GROUPS 3\nNUM_MOMENTS 1\n"
           "SIGMA_T_BEGIN\n0 1.0\n1 1.0\n2 1.0\nSIGMA_T_END\n"
           "TRANSFER_MOMENTS_BEGIN\n"
        << "M_GFROM_GTO_VAL 0 0 1 " << sigma << "\nM_GFROM_GTO_VAL 0 0 2 " << sigma
        << "\nM_GFROM_GTO_VAL 0 1 2 " << sigma << "\nTRANSFER_MOMENTS_END\n";
  }
  return std::make_shared<MultiGroupXS>(MultiGroupXS::LoadFromOpenSn(path.string()));
}

/// An adjoint problem in 8 cells of 0.5 cm that makes one iteration per solve. The last two cells
/// hold the material with `sigma`, and the others one with 0.4.
std::shared_ptr<DiscreteOrdinatesProblem>
MakeProblem(double sigma)
{
  auto grid = BuildLineMesh(4.0, 8, 0.0);
  grid->SetUniformBlockID(0);
  ParameterBlock box;
  box.AddParameter("infx", true);
  box.AddParameter("infy", true);
  box.AddParameter("zmin", 3.0);
  box.AddParameter("zmax", 4.0);
  grid->SetBlockIDFromLogicalVolume(*RPPLogicalVolume::Create(box), 1, true);

  ParameterBlock groupset("0");
  groupset.AddParameter(ParameterBlock("groups_from_to", std::vector<int>{0, 2}));
  groupset.AddParameter(
    "angular_quadrature",
    std::shared_ptr<AngularQuadrature>(std::make_shared<GLProductQuadrature1DSlab>(4, 0)));
  groupset.AddParameter("inner_linear_method", std::string("classic_richardson"));
  groupset.AddParameter("l_max_its", 1);
  groupset.AddParameter("apply_tgdsa", true);
  ParameterBlock groupsets("groupsets");
  groupsets.ChangeToArray();
  groupsets.AddParameter(groupset);
  ParameterBlock xs_map("xs_map");
  xs_map.ChangeToArray();
  for (const int block : {0, 1})
  {
    ParameterBlock entry(std::to_string(block));
    entry.AddParameter(ParameterBlock("block_ids", std::vector<int>{block}));
    entry.AddParameter("xs", MakeXS(block == 0 ? 0.4 : sigma));
    xs_map.AddParameter(entry);
  }
  ParameterBlock options("options");
  options.AddParameter("adjoint", true);
  ParameterBlock params;
  params.AddParameter("mesh", grid);
  params.AddParameter("num_groups", 3);
  params.AddParameter(groupsets);
  params.AddParameter(xs_map);
  params.AddParameter(options);
  return DiscreteOrdinatesProblem::Create(params);
}

} // namespace

// The adjoint source is in groups 0 and 1, so the adjoint flux of group 2 is zero.
// classic_richardson leaves it uncorrected, unless the collapsed absorption of some material is
// negative. Then it corrects group 2 in every cell, also on the ranks without that material. A new
// cross-section map makes a new decision.
TEST(TGDSANegativeAbsorptionTest, NegativeMaterialCorrectsZerosOnAllRanks)
{
  const auto problem = MakeProblem(1.2);
  const auto positive = MakeXS(0.8);
  const auto& layout = problem->GetFluxMomentLayout();
  for (const bool negative : {true, false})
  {
    if (not negative)
      problem->SetBlockID2XSMap({{0, positive}, {1, positive}});
    const auto& info = problem->GetGroupsets().at(0).tg_acceleration_info_;
    EXPECT_EQ(info.has_negative_sig_a, negative);

    problem->ZeroPhi();
    std::vector<double> q(problem->GetQMomentsLocal().Size(), 0.0);
    for (std::size_t i = 0; i < problem->GetLocalNodeCount(); ++i)
      for (const unsigned int g : {0, 1})
        q[layout.MapBlockDOF(i, 0, g)] = 1.0;
    problem->GetQMomentsLocal().Assign(q);
    const auto solver = problem->GetWGSSolver(0);
    solver->Setup();
    solver->Solve();

    const auto phi = std::as_const(problem->GetPhiNewLocal()).Data();
    for (std::size_t i = 0; i < problem->GetLocalNodeCount(); ++i)
    {
      EXPECT_NE(phi[layout.MapBlockDOF(i, 0, 1)], 0.0);
      EXPECT_EQ(phi[layout.MapBlockDOF(i, 0, 2)] != 0.0, negative) << "node " << i;
    }
  }
}
