// SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#include "test/unit/common/mesh_builders.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/discrete_ordinates_problem.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/iterative_methods/power_iteration_keigen.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/iterative_methods/wgs_context.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/solvers/discrete_ordinates_solver.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/solvers/nl_keigen_solver.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/solvers/pi_keigen_solver.h"
#include "modules/linear_boltzmann_solvers/lbs_problem/compute/lbs_compute.h"
#include "framework/materials/multi_group_xs/multi_group_xs.h"
#include "framework/math/quadratures/angular/product_quadrature.h"
#include "framework/mesh/mesh/cell.h"
#include "framework/parameters/input_parameters.h"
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
#include <limits>
#include <memory>
#include <optional>
#include <sstream>
#include <stdexcept>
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

// Largest eigenvalue of the slab of MakeThickAbsorberProblem() with the thick absorber, for the
// same S4 linear discontinuous discretization, computed with a dense solver outside OpenSn. The
// flux is negative behind the absorber, and 1.22% of the fission production has the opposite sign
// of the rest.
constexpr double kThickAbsorberEigenvalue = 0.706920328030249;

/// Loads a material from the text of its sigma_t, scattering, and fission blocks.
std::shared_ptr<MultiGroupXS>
MakeXS(const std::string& blocks, const unsigned int num_groups = 1)
{
  const auto now = std::chrono::steady_clock::now().time_since_epoch().count();
  const auto path = std::filesystem::temp_directory_path() /
                    ("opensn_fundamental_mode_r" + std::to_string(mpi_comm.rank()) + "_" +
                     std::to_string(now) + ".xs");
  {
    std::ofstream out(path);
    out << "NUM_GROUPS " << num_groups << "\nNUM_MOMENTS 1\n" << blocks;
  }
  auto xs = std::make_shared<MultiGroupXS>(MultiGroupXS::LoadFromOpenSn(path.string()));
  std::filesystem::remove(path);
  return xs;
}

/// A slab with vacuum on both sides, solved with converged GMRES inner iterations. The block id of
/// a cell of `grid` is the index of its material in `materials`.
std::shared_ptr<DiscreteOrdinatesProblem>
MakeSlabProblem(const std::shared_ptr<Mesh>& grid,
                const std::vector<std::shared_ptr<MultiGroupXS>>& materials,
                const int num_groups,
                const unsigned int num_polar)
{
  ParameterBlock groupset("0");
  groupset.AddParameter(ParameterBlock("groups_from_to", std::vector<int>{0, num_groups - 1}));
  groupset.AddParameter(
    "angular_quadrature",
    std::shared_ptr<AngularQuadrature>(std::make_shared<GLProductQuadrature1DSlab>(num_polar, 0)));
  groupset.AddParameter("inner_linear_method", std::string("petsc_gmres"));
  groupset.AddParameter("l_max_its", 200);
  groupset.AddParameter("l_abs_tol", 1.0e-10);
  ParameterBlock groupsets("groupsets");
  groupsets.ChangeToArray();
  groupsets.AddParameter(groupset);

  ParameterBlock xs_map("xs_map");
  xs_map.ChangeToArray();
  for (std::size_t block = 0; block < materials.size(); ++block)
  {
    ParameterBlock entry(std::to_string(block));
    entry.AddParameter(ParameterBlock("block_ids", std::vector<int>{static_cast<int>(block)}));
    entry.AddParameter("xs", materials[block]);
    xs_map.AddParameter(entry);
  }

  ParameterBlock params;
  params.AddParameter("mesh", grid);
  params.AddParameter("num_groups", num_groups);
  params.AddParameter(groupsets);
  params.AddParameter(xs_map);
  ParameterBlock options("options");
  options.AddParameter("use_precursors", false);
  options.AddParameter("verbose_inner_iterations", false);
  options.AddParameter("verbose_outer_iterations", false);
  params.AddParameter(options);
  return DiscreteOrdinatesProblem::Create(params);
}

/// Two slabs of `fuel` coupled through a slab of `scatterer`.
std::shared_ptr<DiscreteOrdinatesProblem>
MakeTwoSlabProblem(const std::shared_ptr<MultiGroupXS>& fuel,
                   const std::shared_ptr<MultiGroupXS>& scatterer,
                   const int num_groups)
{
  auto grid = BuildLineMesh(kLength, kNumCells, 0.0);
  for (auto& cell : grid->GetLocalCells())
    cell->block_id =
      (cell->centroid.z > kLeftFuelEnd and cell->centroid.z < kRightFuelStart) ? 1 : 0;
  return MakeSlabProblem(grid, {fuel, scatterer}, num_groups, 16);
}

/// A material that only absorbs.
std::shared_ptr<MultiGroupXS>
MakeAbsorber(const std::string& sigma_t)
{
  return MakeXS("SIGMA_T_BEGIN\n0 " + sigma_t + "\nSIGMA_T_END\n");
}

/// Materials of a slab of seven cells: four cells of fuel with a width of 0.5, one cell of
/// `absorber` with a width of 5, and two cells of a weaker fuel with a width of 2. All total cross
/// sections but that of `absorber` are 1.
std::vector<std::shared_ptr<MultiGroupXS>>
MakeThickAbsorberMaterials(const std::shared_ptr<MultiGroupXS>& absorber)
{
  const auto Fuel = [](const std::string& sigma_s, const std::string& nu_sigma_f)
  {
    return MakeXS("SIGMA_T_BEGIN\n0 1.0\nSIGMA_T_END\n"
                  "SIGMA_F_BEGIN\n0 0.1\nSIGMA_F_END\n"
                  "PRODUCTION_MATRIX_BEGIN\nGPRIME_G_VAL 0 0 " +
                  nu_sigma_f +
                  "\nPRODUCTION_MATRIX_END\n"
                  "TRANSFER_MOMENTS_BEGIN\nM_GFROM_GTO_VAL 0 0 0 " +
                  sigma_s + "\nTRANSFER_MOMENTS_END\n");
  };
  return {Fuel("0.3", "0.7"), absorber, Fuel("0.1", "0.35")};
}

/// The slab of MakeThickAbsorberMaterials(), with an S4 quadrature.
std::shared_ptr<DiscreteOrdinatesProblem>
MakeThickAbsorberProblem(const std::shared_ptr<MultiGroupXS>& absorber)
{
  auto grid = BuildOrthogonalMesh({{0.0, 0.5, 1.0, 1.5, 2.0, 7.0, 9.0, 11.0}});
  for (auto& cell : grid->GetLocalCells())
    cell->block_id = cell->centroid.z < 2.0 ? 0 : (cell->centroid.z < 7.0 ? 1 : 2);
  return MakeSlabProblem(grid, MakeThickAbsorberMaterials(absorber), 1, 4);
}

/// The one-group problem of kEigenvalues: fuel with sigma_t 1, sigma_s 0.7, and nu sigma_f 0.33,
/// and a scatterer with sigma_t 1 and sigma_s 0.9.
std::shared_ptr<DiscreteOrdinatesProblem>
MakeTwoSlabProblem()
{
  const auto fuel = MakeXS("SIGMA_T_BEGIN\n0 1.0\nSIGMA_T_END\n"
                           "SIGMA_F_BEGIN\n0 0.132\nSIGMA_F_END\n"
                           "NU_PROMPT_BEGIN\n0 2.5\nNU_PROMPT_END\n"
                           "CHI_PROMPT_BEGIN\n0 1.0\nCHI_PROMPT_END\n"
                           "TRANSFER_MOMENTS_BEGIN\nM_GFROM_GTO_VAL 0 0 0 0.7\n"
                           "TRANSFER_MOMENTS_END\n");
  const auto scatterer = MakeXS("SIGMA_T_BEGIN\n0 1.0\nSIGMA_T_END\n"
                                "TRANSFER_MOMENTS_BEGIN\nM_GFROM_GTO_VAL 0 0 0 0.9\n"
                                "TRANSFER_MOMENTS_END\n");
  return MakeTwoSlabProblem(fuel, scatterer, 1);
}

/// Sets every node of the scalar flux to `value(z, g)` at its cell's centroid.
void
SetPhi(DiscreteOrdinatesProblem& problem,
       GroupsetBlockedVector& phi,
       const std::function<double(double, unsigned int)>& value)
{
  const auto data = phi.Data();
  const auto& views = problem.GetCellTransportViews();
  for (const auto& cell : problem.GetGrid()->GetLocalCells())
  {
    const auto& view = views[cell->local_id];
    for (int i = 0; i < view.GetNumNodes(); ++i)
      for (unsigned int g = 0; g < problem.GetNumGroups(); ++g)
        data[view.MapDOF(i, 0, g)] = value(cell->centroid.z, g);
  }
}

/// Sets every node of the scalar flux to `value(z)` at its cell's centroid, in every group.
void
SetPhi(DiscreteOrdinatesProblem& problem,
       GroupsetBlockedVector& phi,
       const std::function<double(double)>& value)
{
  SetPhi(problem, phi, [&value](const double z, unsigned int) { return value(z); });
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
                         const bool reset_phi0,
                         const int max_iters = 50)
{
  ParameterBlock params;
  params.AddParameter("problem", std::shared_ptr<Problem>(problem));
  params.AddParameter("max_iters", max_iters);
  params.AddParameter("k_tol", 1.0e-8);
  params.AddParameter("fission_source_tol", 1.0e-6);
  params.AddParameter("reset_phi0", reset_phi0);
  return PowerIterationKEigenSolver::Create(params);
}

/// Executes `solver` and returns what this rank logged.
std::string
CaptureExecution(Solver& solver)
{
  testing::internal::CaptureStdout();
  try
  {
    solver.Execute();
  }
  catch (...)
  {
    testing::internal::GetCapturedStdout();
    throw;
  }
  return testing::internal::GetCapturedStdout();
}

/// Runs PowerIterationKEigen() from a flat flux, as a solver does. `k_eff` holds the value given
/// to the helper on entry and its result afterwards. With `initial_k_eff`, the helper starts from
/// that eigenvalue.
class PowerIterationHelper : public DiscreteOrdinatesSolver
{
public:
  explicit PowerIterationHelper(const InputParameters& params) : DiscreteOrdinatesSolver(params) {}

  double k_eff = 1.0;
  std::optional<double> initial_k_eff;

protected:
  void CheckRequirements(std::vector<std::string>& /*errors*/) const override {}
  void InitializeSolver() override {}
  void ExecuteSolver() override
  {
    SetFlatFlux();
    const auto sweep_buffers = PrepareSweepBuffers();
    if (initial_k_eff)
      PowerIterationKEigen(*do_problem_, 1.0e-10, 200, *initial_k_eff, k_eff);
    else
      PowerIterationKEigen(*do_problem_, 1.0e-10, 200, k_eff);
  }
};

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

// The fuel has nu sigma_f = 0.33 and sigma_t - sigma_s = 0.3, so any part of it sustains at most
// k = 1.1. The scatterer does not fission, so it sustains nothing.
TEST(KEigenFundamentalModeTest, LargestEigenvalueCheck)
{
  auto problem = MakeTwoSlabProblem();
  auto& phi = problem->GetPhiNewLocal();
  const auto Check = [&](const double k_eff)
  { return CheckLargestKEigenvalue(*problem, phi.ConstBlocks(), k_eff); };

  SetPhi(*problem, phi, [](double) { return 1.0; });
  EXPECT_EQ(Check(0.1), LargestKEigenvalueCheck::PASSED);

  SetPhi(*problem,
         phi,
         [](const double z) { return z > kLeftFuelEnd and z < kRightFuelStart ? 0.0 : 1.0; });
  EXPECT_EQ(Check(0.1), LargestKEigenvalueCheck::PASSED);

  // The result does not depend on how small the negative or the vanishing part is. A k_eff that
  // equals the eigenvalue of that part must fail, whatever the round-off.
  for (const double right : {-0.9, -1.0e-9, 0.0, 1.0e-9})
  {
    SetPhi(*problem, phi, [right](const double z) { return z > kRightFuelStart ? right : 1.0; });
    EXPECT_EQ(Check(1.09), LargestKEigenvalueCheck::FAILED);
    EXPECT_EQ(Check(1.1), LargestKEigenvalueCheck::FAILED);
    EXPECT_EQ(Check(1.11),
              right < -0.1 ? LargestKEigenvalueCheck::PASSED_WITH_NEGATIVE_FLUX
                           : LargestKEigenvalueCheck::PASSED);
  }

  // A flux without a positive part resolves nothing.
  SetPhi(*problem, phi, [](double) { return -1.0; });
  EXPECT_EQ(Check(1.09), LargestKEigenvalueCheck::FAILED);
}

// In the fuel, group 1 fissions and emits into group 0. That sustains a chain reaction only if
// neutrons return from group 0 to group 1, here by scattering in the other material. No single cell
// contains the whole chain. The chain sustains k = 0.9 * 0.5 / (1 - 0.6) = 1.125 without leakage.
TEST(KEigenFundamentalModeTest, LargestEigenvalueCheckFollowsChainsAcrossCells)
{
  const auto fuel = MakeXS("SIGMA_T_BEGIN\n0 1.0\n1 1.0\nSIGMA_T_END\n"
                           "SIGMA_F_BEGIN\n0 0.0\n1 0.2\nSIGMA_F_END\n"
                           "PRODUCTION_MATRIX_BEGIN\nGPRIME_G_VAL 0 1 0.5\n"
                           "PRODUCTION_MATRIX_END\n"
                           "TRANSFER_MOMENTS_BEGIN\nM_GFROM_GTO_VAL 0 1 1 0.6\n"
                           "TRANSFER_MOMENTS_END\n",
                           2);
  for (const bool returns : {true, false})
  {
    const auto scatterer =
      MakeXS("SIGMA_T_BEGIN\n0 1.0\n1 1.0\nSIGMA_T_END\n"
             "TRANSFER_MOMENTS_BEGIN\nM_GFROM_GTO_VAL 0 0 " +
               std::string(returns ? "1" : "0") + " 0.9\nTRANSFER_MOMENTS_END\n",
             2);
    auto problem = MakeTwoSlabProblem(fuel, scatterer, 2);
    auto& phi = problem->GetPhiNewLocal();
    SetPhi(*problem, phi, [](const double z) { return z < kLeftFuelEnd ? 1.0 : 0.0; });
    const auto Check = [&](const double k_eff)
    { return CheckLargestKEigenvalue(*problem, phi.ConstBlocks(), k_eff); };
    EXPECT_EQ(Check(1.2), LargestKEigenvalueCheck::PASSED);
    EXPECT_EQ(Check(1.12),
              returns ? LargestKEigenvalueCheck::FAILED : LargestKEigenvalueCheck::PASSED);
    EXPECT_EQ(Check(0.1),
              returns ? LargestKEigenvalueCheck::FAILED : LargestKEigenvalueCheck::PASSED);
  }
}

// Fission in group 1 emits into group 0, which scatters into group 1. Group 1 has no fission
// source, but more neutrons scatter into it, 0.9 + 0.5, than its total cross section of 1. The
// chain sustains k = 0.5 * 0.9 / (1 - 0.5) = 0.9. A balance of each group alone, with equal fluxes,
// gives only 0.5 if it leaves out group 1 for its missing fission source.
TEST(KEigenFundamentalModeTest, LargestEigenvalueCheckCountsInScattering)
{
  const auto fuel = MakeXS("SIGMA_T_BEGIN\n0 1.0\n1 1.0\nSIGMA_T_END\n"
                           "SIGMA_F_BEGIN\n0 0.0\n1 0.2\nSIGMA_F_END\n"
                           "PRODUCTION_MATRIX_BEGIN\nGPRIME_G_VAL 0 1 0.5\n"
                           "PRODUCTION_MATRIX_END\n"
                           "TRANSFER_MOMENTS_BEGIN\nM_GFROM_GTO_VAL 0 0 1 0.9\n"
                           "M_GFROM_GTO_VAL 0 1 1 0.5\nTRANSFER_MOMENTS_END\n",
                           2);
  auto problem = MakeTwoSlabProblem(fuel, fuel, 2);
  auto& phi = problem->GetPhiNewLocal();
  SetPhi(*problem, phi, [](const double z) { return z < kLeftFuelEnd ? 1.0 : 0.0; });
  const auto Check = [&](const double k_eff)
  { return CheckLargestKEigenvalue(*problem, phi.ConstBlocks(), k_eff); };
  EXPECT_EQ(Check(0.7), LargestKEigenvalueCheck::FAILED);
  EXPECT_EQ(Check(0.89), LargestKEigenvalueCheck::FAILED);
  EXPECT_EQ(Check(0.95), LargestKEigenvalueCheck::PASSED);
}

// Group 1 only scatters. However little it absorbs, it sustains no chain reaction, also if fission
// neutrons reach it. A total scattering cross section can exceed the total one by the rounding of
// the data. If group 1 also fissions into itself, it sustains k = 1e-4 / 2e-4 = 0.5.
TEST(KEigenFundamentalModeTest, LargestEigenvalueCheckIgnoresScatteringGroups)
{
  const auto Check = [](const std::string& scattering, const std::string& into, const double k_eff)
  {
    const auto fuel = MakeXS("SIGMA_T_BEGIN\n0 1.0\n1 1.0\nSIGMA_T_END\n"
                             "SIGMA_F_BEGIN\n0 0.1\n1 0.00004\nSIGMA_F_END\n"
                             "PRODUCTION_MATRIX_BEGIN\nGPRIME_G_VAL 0 0 0.25\n" +
                               into +
                               "PRODUCTION_MATRIX_END\n"
                               "TRANSFER_MOMENTS_BEGIN\nM_GFROM_GTO_VAL 0 0 0 0.5\n"
                               "M_GFROM_GTO_VAL 0 1 1 " +
                               scattering + "\nTRANSFER_MOMENTS_END\n",
                             2);
    auto problem = MakeTwoSlabProblem(fuel, fuel, 2);
    auto& phi = problem->GetPhiNewLocal();
    SetPhi(*problem, phi, [](double, const unsigned int g) { return g == 0 ? 1.0 : 0.0; });
    return CheckLargestKEigenvalue(*problem, phi.ConstBlocks(), k_eff);
  };
  for (const std::string scattering : {"0.998", "0.9995", "0.9999999", "1.0", "1.000001"})
  {
    EXPECT_EQ(Check(scattering, "", 0.5), LargestKEigenvalueCheck::PASSED) << scattering;
    EXPECT_EQ(Check(scattering, "GPRIME_G_VAL 1 0 0.1\n", 0.5), LargestKEigenvalueCheck::PASSED)
      << scattering;
  }
  const std::string fission = "GPRIME_G_VAL 1 1 0.0001\n";
  EXPECT_EQ(Check("0.9998", fission, 0.51), LargestKEigenvalueCheck::PASSED);
  EXPECT_EQ(Check("0.9998", fission, 0.5), LargestKEigenvalueCheck::FAILED);
  EXPECT_EQ(Check("0.9998", fission, 0.49), LargestKEigenvalueCheck::FAILED);
  // The importance overflows within a few iterations.
  EXPECT_EQ(Check("0.9998", fission, 1.0e-12), LargestKEigenvalueCheck::FAILED);
  EXPECT_EQ(Check("0.9998", fission, 1.0e-300), LargestKEigenvalueCheck::FAILED);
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

// SetAdjoint() and ZeroPhi() leave a zero flux, from which the solver cannot continue. It then
// starts from a flat flux, as power iteration does.
TEST(KEigenFundamentalModeTest, NonlinearSolverReplacesZeroStart)
{
  auto problem = MakeTwoSlabProblem();
  problem->ZeroPhi();
  auto solver = MakeNonlinearSolver(problem, false);
  solver->Initialize();
  solver->Execute();
  EXPECT_TRUE(solver->IsConverged());
  EXPECT_NEAR(solver->GetEigenvalue(), kEigenvalues[0], 1.0e-8);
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

// The flux of the largest eigenvalue is negative behind the thick absorber, so 1.22% of its fission
// production has the opposite sign of the rest, more than the check of the fundamental mode allows.
// An unaccelerated power iteration from a fission source of one sign is not subject to that check.
// It converges to the largest eigenvalue whether it starts flat or continues from the positive
// solution with a thin absorber. The continued solve also runs the check of the largest eigenvalue.
// That check passes and must only warn that it is not a proof for a negative fission source. It
// must not report the solve as not converged. The flat start is not checked and does not warn.
TEST(KEigenFundamentalModeTest, LargestEigenvalueCheckDoesNotChangeStatus)
{
  const auto thin = MakeAbsorber("0.05");
  const auto thick = MakeAbsorber("1.0");
  for (const bool continued : {true, false})
  {
    auto problem = MakeThickAbsorberProblem(continued ? thin : thick);
    if (continued)
    {
      auto seed = MakePowerIterationSolver(problem, true, 500);
      seed->Initialize();
      seed->Execute();
      ASSERT_TRUE(seed->IsConverged());
      ASSERT_EQ(
        ComputeMinoritySignFissionFraction(*problem, problem->GetPhiNewLocal().ConstBlocks()), 0.0);
      const auto materials = MakeThickAbsorberMaterials(thick);
      problem->SetBlockID2XSMap({{0, materials[0]}, {1, materials[1]}, {2, materials[2]}});
    }
    auto solver = MakePowerIterationSolver(problem, not continued, 500);
    solver->Initialize();
    const auto text = CaptureExecution(*solver);
    EXPECT_TRUE(solver->IsConverged()) << text;
    EXPECT_NEAR(solver->GetEigenvalue(), kThickAbsorberEigenvalue, 1.0e-7) << text;
    EXPECT_NEAR(
      ComputeMinoritySignFissionFraction(*problem, problem->GetPhiNewLocal().ConstBlocks()),
      0.0122366,
      1.0e-6);
    const bool warns = continued and mpi_comm.rank() == 0;
    EXPECT_EQ(text.find("The fission source is negative in some cells") != std::string::npos, warns)
      << text;
    EXPECT_EQ(text.find("not converged"), std::string::npos) << text;
    EXPECT_EQ(text.find("may not be the largest eigenvalue"), std::string::npos) << text;
  }
}

// PowerIterationKEigen() without a starting eigenvalue starts from k_eff = 1 and only writes its
// output. A caller that does not initialize the output, or sets it to zero, gets the same result.
// The overload with a starting eigenvalue converges to the same eigenvalue from another start and
// rejects one that is not finite and positive.
TEST(KEigenFundamentalModeTest, PowerIterationHelperStartsFromOne)
{
  const auto Run = [](const double value_on_entry, const std::optional<double> initial_k_eff)
  {
    ParameterBlock params;
    params.AddParameter("name", std::string("PowerIterationHelper"));
    params.AddParameter("problem",
                        std::shared_ptr<Problem>(MakeThickAbsorberProblem(MakeAbsorber("1.0"))));
    const auto helper = CreateObject<PowerIterationHelper>("PowerIterationHelper", params);
    helper->k_eff = value_on_entry;
    helper->initial_k_eff = initial_k_eff;
    helper->Initialize();
    helper->Execute();
    return helper->k_eff;
  };
  constexpr double nan = std::numeric_limits<double>::quiet_NaN();
  constexpr double infinity = std::numeric_limits<double>::infinity();

  const double k_eff = Run(1.0, std::nullopt);
  EXPECT_NEAR(k_eff, kThickAbsorberEigenvalue, 1.0e-8);
  for (const double value_on_entry : {0.0, -3.0, nan, infinity})
    EXPECT_NEAR(Run(value_on_entry, std::nullopt), k_eff, 1.0e-12) << value_on_entry;

  EXPECT_NEAR(Run(0.0, 1.0), k_eff, 1.0e-12);
  EXPECT_NEAR(Run(0.0, 0.25), k_eff, 1.0e-8);
  for (const double invalid : {0.0, -1.0, nan, infinity})
    EXPECT_THROW(Run(1.0, invalid), std::invalid_argument) << invalid;
}

// Every group scatters into the next one, and the last group fissions into the first, so a chain
// of fissions passes through all 40 groups and no group sustains one on its own. A fission neutron
// reaches the last group with probability 0.95^39 and produces 2 neutrons there, so the chain
// sustains k = 2 * 0.95^39 = 0.2706 without leakage. The check must follow the chain through every
// group to find this, from the scattering and fission data of the material.
TEST(KEigenFundamentalModeTest, LargestEigenvalueCheckFollowsLongChains)
{
  constexpr unsigned int num_groups = 40;
  constexpr double scattering = 0.95;
  constexpr double production = 2.0;
  std::ostringstream blocks;
  blocks << "SIGMA_T_BEGIN\n";
  for (unsigned int g = 0; g < num_groups; ++g)
    blocks << g << " 1.0\n";
  blocks << "SIGMA_T_END\nSIGMA_F_BEGIN\n";
  for (unsigned int g = 0; g < num_groups; ++g)
    blocks << g << (g + 1 == num_groups ? " 0.8\n" : " 0.0\n");
  blocks << "SIGMA_F_END\nPRODUCTION_MATRIX_BEGIN\nGPRIME_G_VAL 0 " << num_groups - 1 << " "
         << production << "\nPRODUCTION_MATRIX_END\nTRANSFER_MOMENTS_BEGIN\n";
  for (unsigned int g = 0; g + 1 < num_groups; ++g)
    blocks << "M_GFROM_GTO_VAL 0 " << g << " " << g + 1 << " " << scattering << "\n";
  blocks << "TRANSFER_MOMENTS_END\n";
  const auto fuel = MakeXS(blocks.str(), num_groups);

  auto problem = MakeTwoSlabProblem(fuel, fuel, static_cast<int>(num_groups));
  auto& phi = problem->GetPhiNewLocal();
  SetPhi(*problem, phi, [](const double z) { return z < kLeftFuelEnd ? 1.0 : 0.0; });
  const auto Check = [&](const double k_eff)
  { return CheckLargestKEigenvalue(*problem, phi.ConstBlocks(), k_eff); };
  const double chain_k = production * std::pow(scattering, num_groups - 1);
  EXPECT_EQ(Check(1.01 * chain_k), LargestKEigenvalueCheck::PASSED);
  EXPECT_EQ(Check(0.99 * chain_k), LargestKEigenvalueCheck::FAILED);

  // Without the scattering from group 19 into group 20 the chain is broken, and no k_eff fails.
  std::string broken = blocks.str();
  const std::string link = "M_GFROM_GTO_VAL 0 19 20 0.95\n";
  ASSERT_NE(broken.find(link), std::string::npos);
  broken.erase(broken.find(link), link.size());
  const auto broken_fuel = MakeXS(broken, num_groups);
  auto broken_problem = MakeTwoSlabProblem(broken_fuel, broken_fuel, static_cast<int>(num_groups));
  auto& broken_phi = broken_problem->GetPhiNewLocal();
  SetPhi(*broken_problem, broken_phi, [](const double z) { return z < kLeftFuelEnd ? 1.0 : 0.0; });
  EXPECT_EQ(CheckLargestKEigenvalue(*broken_problem, broken_phi.ConstBlocks(), 1.0e-3 * chain_k),
            LargestKEigenvalueCheck::PASSED);
}
