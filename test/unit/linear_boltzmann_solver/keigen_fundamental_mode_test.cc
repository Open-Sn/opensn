// SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#include "test/unit/common/mesh_builders.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/discrete_ordinates_problem.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/solvers/nl_keigen_solver.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/solvers/pi_keigen_solver.h"
#include "modules/linear_boltzmann_solvers/lbs_problem/compute/lbs_compute.h"
#include "framework/materials/multi_group_xs/multi_group_xs.h"
#include "framework/math/quadratures/angular/product_quadrature.h"
#include "framework/mesh/mesh/cell.h"
#include "framework/parameters/parameter_block.h"
#include "framework/runtime.h"
#include <gtest/gtest.h>
#include <algorithm>
#include <chrono>
#include <cmath>
#include <iterator>
#include <filesystem>
#include <fstream>
#include <functional>
#include <memory>
#include <string>
#include <utility>
#include <vector>

using namespace opensn;

namespace
{

// Fuel slab 0 to 30, scatterer 30 to 36, fuel slab 36 to 67, in mean free paths, with vacuum on
// both sides. The two largest eigenvalues differ by 0.06 percent, and the second mode changes sign
// between the slabs. kEigenvalues are the largest eigenvalues of the same S16 linear discontinuous
// discretization, computed with a dense solver outside OpenSn.
constexpr double kLeftFuelEnd = 30.0;
constexpr double kRightFuelStart = 36.0;
constexpr double kLength = 67.0;
constexpr unsigned int kNumCells = 134;
constexpr double kEigenvalues[] = {1.0894423366,
                                   1.0887605425,
                                   1.0590616806,
                                   1.0565202057,
                                   1.0124099176,
                                   1.0072938825,
                                   0.9544115420,
                                   0.9465432532};

/// Loads a one-group material from the text of its sigma_t, scattering, and fission blocks.
std::shared_ptr<MultiGroupXS>
MakeXS(const std::string& blocks)
{
  const auto now = std::chrono::steady_clock::now().time_since_epoch().count();
  const auto path = std::filesystem::temp_directory_path() /
                    ("opensn_fundamental_mode_r" + std::to_string(mpi_comm.rank()) + "_" +
                     std::to_string(now) + ".xs");
  {
    std::ofstream out(path);
    out << "NUM_GROUPS 1\nNUM_MOMENTS 1\n" << blocks;
  }
  auto xs = std::make_shared<MultiGroupXS>(MultiGroupXS::LoadFromOpenSn(path.string()));
  std::filesystem::remove(path);
  return xs;
}

/// Two fuel slabs (sigma_t 1, sigma_s 0.7, nu sigma_f 0.33) coupled through a scatterer (sigma_t
/// 1, sigma_s 0.9), solved with converged GMRES inner iterations.
std::shared_ptr<DiscreteOrdinatesProblem>
MakeTwoSlabProblem()
{
  auto grid = BuildLineMesh(kLength, kNumCells, 0.0);
  for (auto& cell : grid->GetLocalCells())
    cell->block_id =
      (cell->centroid.z > kLeftFuelEnd and cell->centroid.z < kRightFuelStart) ? 1 : 0;

  ParameterBlock groupset("0");
  groupset.AddParameter(ParameterBlock("groups_from_to", std::vector<int>{0, 0}));
  groupset.AddParameter(
    "angular_quadrature",
    std::shared_ptr<AngularQuadrature>(std::make_shared<GLProductQuadrature1DSlab>(16, 0)));
  groupset.AddParameter("inner_linear_method", std::string("petsc_gmres"));
  groupset.AddParameter("l_max_its", 200);
  groupset.AddParameter("l_abs_tol", 1.0e-10);
  ParameterBlock groupsets("groupsets");
  groupsets.ChangeToArray();
  groupsets.AddParameter(groupset);

  const auto fuel = MakeXS("SIGMA_T_BEGIN\n0 1.0\nSIGMA_T_END\n"
                           "SIGMA_F_BEGIN\n0 0.132\nSIGMA_F_END\n"
                           "NU_PROMPT_BEGIN\n0 2.5\nNU_PROMPT_END\n"
                           "CHI_PROMPT_BEGIN\n0 1.0\nCHI_PROMPT_END\n"
                           "TRANSFER_MOMENTS_BEGIN\nM_GFROM_GTO_VAL 0 0 0 0.7\n"
                           "TRANSFER_MOMENTS_END\n");
  const auto scatterer = MakeXS("SIGMA_T_BEGIN\n0 1.0\nSIGMA_T_END\n"
                                "TRANSFER_MOMENTS_BEGIN\nM_GFROM_GTO_VAL 0 0 0 0.9\n"
                                "TRANSFER_MOMENTS_END\n");
  ParameterBlock xs_map("xs_map");
  xs_map.ChangeToArray();
  for (const auto& [block, xs] :
       std::vector<std::pair<int, std::shared_ptr<MultiGroupXS>>>{{0, fuel}, {1, scatterer}})
  {
    ParameterBlock entry(std::to_string(block));
    entry.AddParameter(ParameterBlock("block_ids", std::vector<int>{block}));
    entry.AddParameter("xs", xs);
    xs_map.AddParameter(entry);
  }

  ParameterBlock params;
  params.AddParameter("mesh", grid);
  params.AddParameter("num_groups", 1);
  params.AddParameter(groupsets);
  params.AddParameter(xs_map);
  ParameterBlock options("options");
  options.AddParameter("use_precursors", false);
  options.AddParameter("verbose_inner_iterations", false);
  options.AddParameter("verbose_outer_iterations", false);
  params.AddParameter(options);
  return DiscreteOrdinatesProblem::Create(params);
}

/// Sets every node of the scalar flux to `value(z)` at its cell's centroid.
void
SetPhi(DiscreteOrdinatesProblem& problem,
       GroupsetBlockedVector& phi,
       const std::function<double(double)>& value)
{
  const auto data = phi.Data();
  const auto& views = problem.GetCellTransportViews();
  for (const auto& cell : problem.GetGrid()->GetLocalCells())
  {
    const auto& view = views[cell->local_id];
    for (int i = 0; i < view.GetNumNodes(); ++i)
      data[view.MapDOF(i, 0, 0)] = value(cell->centroid.z);
  }
}

/// Positive in the left fuel slab and negative in the right one, like the second mode.
double
TiltedFlux(const double z)
{
  if (z < kLeftFuelEnd)
    return 1.0;
  return z > kRightFuelStart ? -0.9 : 0.0;
}

std::shared_ptr<NonLinearKEigenSolver>
MakeNonlinearSolver(const std::shared_ptr<DiscreteOrdinatesProblem>& problem, const bool reset_phi0)
{
  ParameterBlock params;
  params.AddParameter("problem", std::shared_ptr<Problem>(problem));
  params.AddParameter("nl_abs_tol", 1.0e-10);
  params.AddParameter("nl_rel_tol", 1.0e-10);
  params.AddParameter("nl_max_its", 100);
  params.AddParameter("l_abs_tol", 1.0e-10);
  params.AddParameter("l_max_its", 200);
  params.AddParameter("reset_phi0", reset_phi0);
  return NonLinearKEigenSolver::Create(params);
}

std::shared_ptr<PowerIterationKEigenSolver>
MakePowerIterationSolver(const std::shared_ptr<DiscreteOrdinatesProblem>& problem,
                         const bool reset_phi0)
{
  ParameterBlock params;
  params.AddParameter("problem", std::shared_ptr<Problem>(problem));
  params.AddParameter("max_iters", 50);
  params.AddParameter("k_tol", 1.0e-8);
  params.AddParameter("fission_source_tol", 1.0e-6);
  params.AddParameter("reset_phi0", reset_phi0);
  return PowerIterationKEigenSolver::Create(params);
}

} // namespace

// The minority-sign fraction is zero for a flux of one sign, whatever the sign, and the smaller of
// the two signed productions divided by their sum otherwise. The scatterer has no fission.
TEST(KEigenFundamentalModeTest, MinoritySignFissionFraction)
{
  auto problem = MakeTwoSlabProblem();
  auto& phi = problem->GetPhiNewLocal();

  SetPhi(*problem, phi, [](double) { return 1.0; });
  EXPECT_EQ(ComputeMinoritySignFissionFraction(*problem, phi.ConstBlocks()), 0.0);

  SetPhi(*problem, phi, [](double) { return -1.0; });
  EXPECT_EQ(ComputeMinoritySignFissionFraction(*problem, phi.ConstBlocks()), 0.0);

  // 60 cells of 1 and 62 cells of -0.9 have equal volumes: 55.8 / (60 + 55.8).
  SetPhi(*problem, phi, TiltedFlux);
  EXPECT_NEAR(
    ComputeMinoritySignFissionFraction(*problem, phi.ConstBlocks()), 55.8 / 115.8, 1.0e-14);

  SetPhi(*problem, phi, [](double) { return 0.0; });
  EXPECT_EQ(ComputeMinoritySignFissionFraction(*problem, phi.ConstBlocks()), 0.0);
}

// Newton's method converges to an eigenpair near its start. From a flux that changes sign between
// the slabs it finds a higher mode (the fifth, at the time of writing), whose fission production
// changes sign, and the nonlinear solve itself converges. The solver must not report convergence.
// From the flat flux it finds the fundamental mode and converges.
TEST(KEigenFundamentalModeTest, NonlinearSolverRejectsHigherMode)
{
  auto fundamental_problem = MakeTwoSlabProblem();
  auto fundamental = MakeNonlinearSolver(fundamental_problem, true);
  fundamental->Initialize();
  fundamental->Execute();
  EXPECT_TRUE(fundamental->IsConverged());
  EXPECT_NEAR(fundamental->GetEigenvalue(), kEigenvalues[0], 1.0e-8);

  auto problem = MakeTwoSlabProblem();
  SetPhi(*problem, problem->GetPhiOldLocal(), TiltedFlux);
  auto solver = MakeNonlinearSolver(problem, false);
  solver->Initialize();
  solver->Execute();
  const double k = solver->GetEigenvalue();
  double distance_to_higher_mode = 1.0;
  for (std::size_t i = 1; i < std::size(kEigenvalues); ++i)
    distance_to_higher_mode = std::min(distance_to_higher_mode, std::fabs(k - kEigenvalues[i]));
  EXPECT_LT(distance_to_higher_mode, 1.0e-8) << "k = " << k;
  EXPECT_FALSE(solver->IsConverged());
}

// A higher eigenpair is a fixed point of power iteration. Started from the higher mode that
// Newton's method finds from the tilted flux, an unaccelerated power iteration changes it only
// through its round-off component along the fundamental mode, which grows by the eigenvalue ratio,
// at most 1.0006 per iteration here. It therefore meets its tolerances on the higher mode within 50
// iterations. Its start has a fission source of both signs, so the check runs and the solve must
// not be reported as converged. From the flat start the same iteration cannot reach a higher mode,
// and it is not checked.
TEST(KEigenFundamentalModeTest, PowerIterationChecksTwoSignedStart)
{
  auto newton_problem = MakeTwoSlabProblem();
  SetPhi(*newton_problem, newton_problem->GetPhiOldLocal(), TiltedFlux);
  auto newton = MakeNonlinearSolver(newton_problem, false);
  newton->Initialize();
  newton->Execute();
  ASSERT_FALSE(newton->IsConverged());
  const auto higher_mode = std::as_const(newton_problem->GetPhiNewLocal()).Data();

  auto problem = MakeTwoSlabProblem();
  problem->GetPhiOldLocal().Assign(higher_mode);
  auto solver = MakePowerIterationSolver(problem, false);
  solver->Initialize();
  solver->Execute();
  EXPECT_NEAR(solver->GetEigenvalue(), newton->GetEigenvalue(), 1.0e-6);
  EXPECT_FALSE(solver->IsConverged());
}
