// SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#include "test/unit/common/mesh_builders.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/discrete_ordinates_problem.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/solvers/transient_solver.h"
#include "framework/materials/multi_group_xs/multi_group_xs.h"
#include "framework/math/quadratures/angular/product_quadrature.h"
#include "framework/parameters/parameter_block.h"
#include "framework/runtime.h"
#include <hdf5.h>
#include <gtest/gtest.h>
#include <algorithm>
#include <chrono>
#include <cstdint>
#include <filesystem>
#include <fstream>
#include <iterator>
#include <memory>
#include <stdexcept>
#include <string>
#include <vector>

using namespace opensn;

namespace
{

/// A one-group 2D problem that writes restart data under `write_restart_stem`.
std::shared_ptr<DiscreteOrdinatesProblem>
MakeProblem(const std::string& write_restart_stem, bool write_angular_flux_to_restart = true)
{
  auto grid = BuildSquareMesh(1.0, 4, 0.0);
  grid->SetUniformBlockID(0);

  ParameterBlock groupset("0");
  groupset.AddParameter(ParameterBlock("groups_from_to", std::vector<int>{0, 0}));
  groupset.AddParameter(
    "angular_quadrature",
    std::shared_ptr<AngularQuadrature>(std::make_shared<GLCProductQuadrature2DXY>(2, 4, 0)));
  ParameterBlock groupsets("groupsets");
  groupsets.ChangeToArray();
  groupsets.AddParameter(groupset);

  ParameterBlock xs_entry("0");
  xs_entry.AddParameter(ParameterBlock("block_ids", std::vector<int>{0}));
  xs_entry.AddParameter(
    "xs", std::make_shared<MultiGroupXS>(MultiGroupXS::CreateSimpleOneGroup(1.0, 0.5, 1.0)));
  ParameterBlock xs_map("xs_map");
  xs_map.ChangeToArray();
  xs_map.AddParameter(xs_entry);

  ParameterBlock options("options");
  options.AddParameter("save_angular_flux", true);
  options.AddParameter("write_restart_path", write_restart_stem);
  options.AddParameter("write_angular_flux_to_restart", write_angular_flux_to_restart);

  ParameterBlock params;
  params.AddParameter("mesh", grid);
  params.AddParameter("num_groups", 1);
  params.AddParameter(groupsets);
  params.AddParameter(xs_map);
  params.AddParameter(options);
  return DiscreteOrdinatesProblem::Create(params);
}

/// A restart stem in the temporary directory, the same on every rank.
std::string
MakeRestartStem(const std::string& name)
{
  std::int64_t stamp = std::chrono::steady_clock::now().time_since_epoch().count();
  mpi_comm.broadcast(stamp, 0);
  return (std::filesystem::temp_directory_path() /
          ("opensn_" + name + "_" + std::to_string(stamp) + "_"))
    .string();
}

std::filesystem::path
RankRestartFile(const std::string& stem)
{
  return stem + std::to_string(mpi_comm.rank()) + ".restart.h5";
}

std::string
ReadFile(const std::filesystem::path& path)
{
  std::ifstream in(path, std::ios::binary);
  return {std::istreambuf_iterator<char>(in), std::istreambuf_iterator<char>()};
}

} // namespace

// A failed time step can leave the stored angular flux mixing two time levels. The problem must
// then refuse to write restart data, and refuse before it creates the file, so that an earlier
// restart at the same path survives. Replacing the angular flux (here with ZeroPsi) ends the mark,
// and the write succeeds again.
TEST(MixedAngularFluxRestartTest, WriteIsRefusedBeforeTheFileIsTruncated)
{
  std::int64_t stamp = std::chrono::steady_clock::now().time_since_epoch().count();
  mpi_comm.broadcast(stamp, 0);
  const auto stem = (std::filesystem::temp_directory_path() /
                     ("opensn_mixed_angular_flux_" + std::to_string(stamp) + "_"))
                      .string();
  const std::filesystem::path path = stem + std::to_string(mpi_comm.rank()) + ".restart.h5";

  auto problem = MakeProblem(stem);
  EXPECT_FALSE(problem->IsAngularFluxMixed());

  const std::string earlier_restart = "an earlier restart";
  {
    std::ofstream out(path, std::ios::binary);
    out << earlier_restart;
  }

  problem->MarkAngularFluxMixed();
  EXPECT_TRUE(problem->IsAngularFluxMixed());
  EXPECT_THROW(problem->WriteRestartData(), std::logic_error);
  EXPECT_EQ(ReadFile(path), earlier_restart);

  problem->ZeroPsi();
  EXPECT_FALSE(problem->IsAngularFluxMixed());
  EXPECT_TRUE(problem->WriteRestartData());
  EXPECT_GT(H5Fis_accessible(path.c_str(), H5P_DEFAULT), 0);

  std::filesystem::remove(path);
}

// A step can fail on some ranks only. The refusal to write restart data is collective: with the
// angular flux marked on rank 0 only, every rank refuses, and no rank truncates its earlier
// restart.
TEST(MixedAngularFluxRestartTest, WriteIsRefusedOnEveryRank)
{
  const auto stem = MakeRestartStem("mixed_angular_flux_one_rank");
  const auto path = RankRestartFile(stem);

  auto problem = MakeProblem(stem);
  const std::string earlier_restart = "an earlier restart";
  {
    std::ofstream out(path, std::ios::binary);
    out << earlier_restart;
  }

  if (mpi_comm.rank() == 0)
    problem->MarkAngularFluxMixed();
  EXPECT_EQ(problem->IsAngularFluxMixed(), mpi_comm.rank() == 0);
  EXPECT_TRUE(problem->IsAngularFluxMixedOnAnyRank());
  EXPECT_THROW(problem->WriteRestartData(), std::logic_error);
  EXPECT_EQ(ReadFile(path), earlier_restart);

  problem->ZeroPsi();
  EXPECT_FALSE(problem->IsAngularFluxMixedOnAnyRank());
  EXPECT_TRUE(problem->WriteRestartData());

  std::filesystem::remove(path);
}

// A time-dependent restart read into a time-dependent problem replaces the angular flux of every
// groupset, and so ends a mixed angular flux, whichever reading mode the caller asked for: the
// initial-condition mode takes the full time-dependent path for a time-dependent file.
TEST(MixedAngularFluxRestartTest, TimeDependentRestartReplacesMixedAngularFlux)
{
  const auto stem = MakeRestartStem("mixed_angular_flux_td_read");
  const auto path = RankRestartFile(stem);

  auto problem = MakeProblem(stem);
  problem->SetTimeDependentMode();
  ASSERT_TRUE(problem->WriteRestartData());
  // Every rank reads the header from the file of rank 0.
  mpi_comm.barrier();

  for (const bool allow_transient_initialization_from_steady : {false, true})
  {
    problem->MarkAngularFluxMixed();
    EXPECT_TRUE(problem->ReadRestartData({}, path, allow_transient_initialization_from_steady));
    EXPECT_FALSE(problem->IsAngularFluxMixed());
  }

  mpi_comm.barrier();
  std::filesystem::remove(path);
}

// The marker is cleared only when the whole restart is read on every rank. A time-dependent
// restart replaces the angular flux, but a solver's restart data that cannot be read on rank 0 only
// fails the read on every rank, and the angular flux stays marked on every rank. The same restart
// with readable solver data ends the mark.
TEST(MixedAngularFluxRestartTest, FailedSolverRestartDataKeepsMark)
{
  const auto stem = MakeRestartStem("mixed_angular_flux_solver_data");
  const auto path = RankRestartFile(stem);

  auto problem = MakeProblem(stem);
  problem->SetTimeDependentMode();
  ASSERT_TRUE(problem->WriteRestartData());
  // Every rank reads the header from the file of rank 0.
  mpi_comm.barrier();

  problem->MarkAngularFluxMixed();
  const auto fail_on_rank_zero = [](hid_t) { return mpi_comm.rank() != 0; };
  EXPECT_THROW(problem->ReadRestartData(fail_on_rank_zero, path), std::invalid_argument);
  EXPECT_TRUE(problem->IsAngularFluxMixed());

  const auto succeed = [](hid_t) { return true; };
  EXPECT_TRUE(problem->ReadRestartData(succeed, path));
  EXPECT_FALSE(problem->IsAngularFluxMixed());

  mpi_comm.barrier();
  std::filesystem::remove(path);
}

// A steady-state restart without the angular flux sets the stored angular flux to zero, so that it
// does not keep a state that does not match the loaded flux moments. That replaces a mixed angular
// flux, so the mark ends.
TEST(MixedAngularFluxRestartTest, RestartWithoutAngularFluxClearsIt)
{
  const auto stem = MakeRestartStem("mixed_angular_flux_ss_read");
  const auto path = RankRestartFile(stem);

  auto problem = MakeProblem(stem, false);
  ASSERT_TRUE(problem->WriteRestartData());
  // Every rank reads the header from the file of rank 0.
  mpi_comm.barrier();

  auto& psi = problem->GetPsiNewLocal();
  ASSERT_TRUE(psi.IsAllocated(0));
  psi.SetNodalVector(0, std::vector<double>(psi.Size(0), 1.0));
  problem->MarkAngularFluxMixed();
  EXPECT_TRUE(problem->ReadRestartData({}, path));
  EXPECT_FALSE(problem->IsAngularFluxMixed());
  const auto values = psi.GetNodalVector(0);
  EXPECT_TRUE(std::all_of(values.begin(), values.end(), [](double v) { return v == 0.0; }));

  mpi_comm.barrier();
  std::filesystem::remove(path);
}

// A solver whose steps converged refuses to step after another failure mixes the angular flux on
// rank 0 only. IsConverged() must then be false on every rank, because the problem no longer holds
// a converged state. A step after Initialize() makes it true again.
TEST(MixedAngularFluxTransientTest, RefusedStepIsNotConvergedOnAnyRank)
{
  auto problem = MakeProblem("");
  problem->SetTimeDependentMode();

  ParameterBlock params;
  params.AddParameter("problem", std::shared_ptr<Problem>(problem));
  params.AddParameter("dt", 0.1);
  params.AddParameter("stop_time", 0.2);
  params.AddParameter("initial_state", "zero");
  params.AddParameter("verbose", false);
  auto solver = TransientSolver::Create(params);

  solver->Initialize();
  EXPECT_FALSE(solver->IsConverged());
  solver->Advance();
  ASSERT_TRUE(solver->IsConverged());

  if (mpi_comm.rank() == 0)
    problem->MarkAngularFluxMixed();
  EXPECT_THROW(solver->Advance(), std::logic_error);
  EXPECT_FALSE(solver->IsConverged());

  solver->Initialize();
  solver->Advance();
  ASSERT_TRUE(solver->IsConverged());

  if (mpi_comm.rank() == 0)
    problem->MarkAngularFluxMixed();
  EXPECT_THROW(solver->Execute(), std::logic_error);
  EXPECT_FALSE(solver->IsConverged());
}
