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
#include <array>
#include <cmath>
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

/// Isotropic transfer cross section between two groups
struct Transfer
{
  int from;
  int to;
  double sigma;
};

/// Groups with a total cross section of 1. No transfer may form a cycle, so that the spectrum of a
/// groupset is flat.
std::shared_ptr<MultiGroupXS>
MakeXS(int num_groups, const std::vector<Transfer>& transfers)
{
  const auto path = std::filesystem::temp_directory_path() /
                    ("opensn_tgdsa_negative_absorption_r" + std::to_string(mpi_comm.rank()) + "_" +
                     std::to_string(getpid()) + ".xs");
  const test::ScopedXSFile file(path);
  {
    std::ofstream out(path);
    out << "NUM_GROUPS " << num_groups << "\nNUM_MOMENTS 1\nSIGMA_T_BEGIN\n";
    for (int g = 0; g < num_groups; ++g)
      out << g << " 1.0\n";
    out << "SIGMA_T_END\nTRANSFER_MOMENTS_BEGIN\n";
    for (const auto& [from, to, sigma] : transfers)
      out << "M_GFROM_GTO_VAL 0 " << from << " " << to << " " << sigma << "\n";
    out << "TRANSFER_MOMENTS_END\n";
  }
  return std::make_shared<MultiGroupXS>(MultiGroupXS::LoadFromOpenSn(path.string()));
}

/// An adjoint problem that makes one iteration per solve. Each groupset is given by its first and
/// last group, and material b is assigned to block b.
std::shared_ptr<DiscreteOrdinatesProblem>
MakeProblem(const std::shared_ptr<Mesh>& grid,
            int num_groups,
            const std::vector<std::vector<int>>& groupset_ranges,
            const std::vector<std::shared_ptr<MultiGroupXS>>& materials,
            bool tgdsa)
{
  ParameterBlock groupsets("groupsets");
  groupsets.ChangeToArray();
  for (const auto& range : groupset_ranges)
  {
    ParameterBlock groupset(std::to_string(groupsets.GetNumParameters()));
    groupset.AddParameter(ParameterBlock("groups_from_to", range));
    groupset.AddParameter(
      "angular_quadrature",
      std::shared_ptr<AngularQuadrature>(std::make_shared<GLProductQuadrature1DSlab>(2, 0)));
    groupset.AddParameter("inner_linear_method", std::string("classic_richardson"));
    groupset.AddParameter("l_max_its", 1);
    groupset.AddParameter("apply_tgdsa", tgdsa);
    groupset.AddParameter("tgdsa_l_abs_tol", 1.0e-13);
    groupset.AddParameter("tgdsa_boundary_closure", std::string("marshak"));
    groupsets.AddParameter(groupset);
  }
  ParameterBlock xs_map("xs_map");
  xs_map.ChangeToArray();
  for (std::size_t block = 0; block < materials.size(); ++block)
  {
    ParameterBlock entry(std::to_string(block));
    entry.AddParameter(ParameterBlock("block_ids", std::vector<int>{static_cast<int>(block)}));
    entry.AddParameter("xs", materials[block]);
    xs_map.AddParameter(entry);
  }
  ParameterBlock options("options");
  options.AddParameter("adjoint", true);
  ParameterBlock params;
  params.AddParameter("mesh", grid);
  params.AddParameter("num_groups", num_groups);
  params.AddParameter(groupsets);
  params.AddParameter(xs_map);
  params.AddParameter(options);
  return DiscreteOrdinatesProblem::Create(params);
}

/// Makes one iteration from a zero flux in every groupset, with a uniform source in each group.
void
Iterate(DiscreteOrdinatesProblem& problem, const std::vector<double>& source)
{
  const auto& layout = problem.GetFluxMomentLayout();
  std::vector<double> q(problem.GetQMomentsLocal().Size(), 0.0);
  for (std::size_t i = 0; i < problem.GetLocalNodeCount(); ++i)
    for (unsigned int g = 0; g < source.size(); ++g)
      q[layout.MapDOF(i, 0, g)] = source[g];
  problem.ZeroPhi();
  problem.GetQMomentsLocal().Assign(q);
  for (std::size_t gs = 0; gs < problem.GetNumWGSSolvers(); ++gs)
  {
    const auto solver = problem.GetWGSSolver(gs);
    solver->Setup();
    solver->Solve();
  }
}

} // namespace

// Two groupsets of three groups, both with TGDSA, and two materials. The adjoint flux of the last
// group of each groupset is zero. classic_richardson leaves it uncorrected, unless the collapsed
// absorption of a material in that groupset is negative. Then it corrects the group in every cell,
// also on the ranks without that material. The other groupset keeps its zeros, and the order of the
// materials does not matter. A new cross-section map makes a new decision.
TEST(TGDSANegativeAbsorptionTest, NegativeMaterialCorrectsZerosOfItsGroupsetOnAllRanks)
{
  // The first two groups of a groupset scatter with sigma into each group below, so the collapsed
  // absorption is 1 - sigma.
  const auto make_material = [](double sigma_0, double sigma_1)
  {
    return MakeXS(6,
                  {{0, 1, sigma_0},
                   {0, 2, sigma_0},
                   {1, 2, sigma_0},
                   {3, 4, sigma_1},
                   {3, 5, sigma_1},
                   {4, 5, sigma_1}});
  };
  const auto positive = make_material(0.4, 0.8);

  auto grid = BuildLineMesh(4.0, 8, 0.0);
  grid->SetUniformBlockID(0);
  ParameterBlock box;
  box.AddParameter("infx", true);
  box.AddParameter("infy", true);
  box.AddParameter("zmin", 2.0);
  box.AddParameter("zmax", 4.0);
  grid->SetBlockIDFromLogicalVolume(*RPPLogicalVolume::Create(box), 1, true);

  const auto check = [](DiscreteOrdinatesProblem& problem, const std::vector<bool>& negative)
  {
    Iterate(problem, {1.0, 1.0, 0.0, 1.0, 1.0, 0.0});
    const auto phi = std::as_const(problem.GetPhiNewLocal()).Data();
    for (const std::size_t gs : {0, 1})
    {
      const auto& info = problem.GetGroupsets().at(gs).tg_acceleration_info_;
      EXPECT_EQ(info.has_negative_sig_a, negative[gs]) << "groupset " << gs;
      for (std::size_t i = 0; i < problem.GetLocalNodeCount(); ++i)
      {
        const double value = phi[problem.GetFluxMomentLayout().MapDOF(i, 0, 3 * gs + 2)];
        EXPECT_TRUE(std::isfinite(value)) << "groupset " << gs << ", node " << i;
        EXPECT_EQ(value != 0.0, negative[gs]) << "groupset " << gs << ", node " << i;
      }
    }
  };

  for (const std::size_t block : {0, 1})
    for (const int gs : {0, 1})
    {
      std::vector<std::shared_ptr<MultiGroupXS>> materials(2, positive);
      materials[block] = make_material(gs == 0 ? 1.2 : 0.4, gs == 0 ? 0.8 : 1.2);
      const auto problem = MakeProblem(grid, 6, {{0, 2}, {3, 5}}, materials, true);
      check(*problem, {gs == 0, gs == 1});
      problem->SetBlockID2XSMap({{0, positive}, {1, positive}});
      check(*problem, {false, false});
    }
}

// One iteration in one cell of width h = 4, with the source (4, 1, 3, 0). The sweep gives T times
// the source, with T the flux for a unit source. Group 0 feeds groups 1 and 2 with 0.5, and these
// feed group 3 with 2.5, so the spectrum is 1/4 in each group, the collapsed absorption is -0.5,
// and the residual is R = 0.5 (T + 3 T) / 4 = 0.5 T. The correction is flat, and with the Marshak
// closure each side loses half of it: (-0.5 h + 1) theta = h R, so theta = -2 T. Every group gets
// it, also group 3.
TEST(TGDSANegativeAbsorptionTest, CorrectionMatchesOneCellBalance)
{
  if (mpi_comm.size() > 1)
    GTEST_SKIP() << "The mesh has one cell.";

  auto grid = BuildLineMesh(4.0, 1, 0.0);
  grid->SetUniformBlockID(0);
  const auto material = MakeXS(4, {{0, 1, 0.5}, {0, 2, 0.5}, {1, 3, 2.5}, {2, 3, 2.5}});
  const auto iterate = [&](bool tgdsa)
  {
    const auto problem = MakeProblem(grid, 4, {{0, 3}}, {material}, tgdsa);
    Iterate(*problem, {4.0, 1.0, 3.0, 0.0});
    const auto phi = std::as_const(problem->GetPhiNewLocal()).Data();
    std::array<double, 8> values{};
    for (std::size_t i = 0; i < values.size(); ++i)
      values[i] = phi[problem->GetFluxMomentLayout().MapDOF(i / 4, 0, i % 4)];
    return values;
  };
  const auto swept = iterate(false);
  const auto corrected = iterate(true);
  const double response = swept[1];
  ASSERT_GT(response, 0.0);
  constexpr std::array<double, 4> expected = {2.0, -1.0, 1.0, -2.0};
  for (std::size_t i = 0; i < corrected.size(); ++i)
    EXPECT_NEAR(corrected[i] / response, expected[i % 4], 1.0e-11) << "entry " << i;
}
