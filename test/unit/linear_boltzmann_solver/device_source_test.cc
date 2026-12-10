// SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#include "test/unit/common/mesh_builders.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/discrete_ordinates_problem.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/solvers/steady_state_solver.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/iterative_methods/wgs_context.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/source_functions/device_source_plan.h"
#include "framework/materials/multi_group_xs/multi_group_xs.h"
#include "framework/math/quadratures/angular/product_quadrature.h"
#include "framework/runtime.h"
#include <gtest/gtest.h>
#include <algorithm>
#include <chrono>
#include <cstdint>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <string>
#include <string_view>
#include <utility>
#include <vector>

using namespace opensn;

namespace
{

std::shared_ptr<MultiGroupXS>
MakeScatteringXS(double scattering_scale = 1.0, bool fission = false)
{
  const auto now = std::chrono::steady_clock::now().time_since_epoch().count();
  const auto path = std::filesystem::temp_directory_path() /
                    ("opensn_device_source_r" + std::to_string(mpi_comm.rank()) + "_" +
                     std::to_string(now) + ".xs");
  {
    std::ofstream out(path);
    out << "NUM_GROUPS 3\nNUM_MOMENTS 1\n";
    if (fission)
      out << "NUM_PRECURSORS 1\n"
          << "SIGMA_F_BEGIN\n0 .25\n1 .25\n2 .25\nSIGMA_F_END\n"
          << "NU_PROMPT_BEGIN\n0 2.0\n1 2.0\n2 2.0\nNU_PROMPT_END\n"
          << "NU_DELAYED_BEGIN\n0 .4\n1 .8\n2 1.2\nNU_DELAYED_END\n"
          << "CHI_PROMPT_BEGIN\n0 .5\n1 .3\n2 .2\nCHI_PROMPT_END\n"
          << "PRECURSOR_DECAY_CONSTANTS_BEGIN\n0 .125\nPRECURSOR_DECAY_CONSTANTS_END\n"
          << "PRECURSOR_FRACTIONAL_YIELDS_BEGIN\n0 1\nPRECURSOR_FRACTIONAL_YIELDS_END\n"
          << "CHI_DELAYED_BEGIN\nG_PRECURSOR_VAL 0 0 .2\nG_PRECURSOR_VAL 1 0 .4\n"
          << "G_PRECURSOR_VAL 2 0 .4\nCHI_DELAYED_END\n";
    out << "SIGMA_T_BEGIN\n0 2.0\n1 3.0\n2 4.0\nSIGMA_T_END\n"
        << "TRANSFER_MOMENTS_BEGIN\n"
        << "M_GFROM_GTO_VAL 0 0 0 " << .5 * scattering_scale << "\n"
        << "M_GFROM_GTO_VAL 0 1 0 " << .125 * scattering_scale << "\n"
        << "M_GFROM_GTO_VAL 0 0 1 " << .25 * scattering_scale << "\n"
        << "M_GFROM_GTO_VAL 0 1 1 " << .75 * scattering_scale << "\n"
        << "M_GFROM_GTO_VAL 0 2 0 0.125\n"
        << "M_GFROM_GTO_VAL 0 1 2 0.25\n"
        << "TRANSFER_MOMENTS_END\n";
  }
  auto xs = std::make_shared<MultiGroupXS>(MultiGroupXS::LoadFromOpenSn(path.string()));
  std::filesystem::remove(path);
  return xs;
}

/**
 * A reflecting box of 2 x 2 x 2 hexahedra with two one-group groupsets. On GPUs the sweep is CBC.
 * `inner_method` is the inner linear method of both groupsets. With `deterministic`, the sweeps
 * are bitwise reproducible.
 */
std::shared_ptr<DiscreteOrdinatesProblem>
MakeProblem(bool fission = false,
            bool deterministic = false,
            const std::string& inner_method = "petsc_gmres",
            int gpu_workers = 1)
{
  auto grid = BuildBoxMesh(1.0, 2, 0.0);
  grid->SetUniformBlockID(0);
  const std::shared_ptr<AngularQuadrature> quadrature =
    std::make_shared<GLCProductQuadrature3DXYZ>(2, 4, 0);

  ParameterBlock groupsets("groupsets");
  groupsets.ChangeToArray();
  for (int g = 0; g < 2; ++g)
  {
    ParameterBlock gs(std::to_string(g));
    gs.AddParameter(ParameterBlock("groups_from_to", std::vector<int>{g, g}));
    gs.AddParameter("angular_quadrature", quadrature);
    gs.AddParameter("inner_linear_method", inner_method);
    gs.AddParameter("l_abs_tol", 1.0e-13);
    gs.AddParameter("l_max_its", 100);
    groupsets.AddParameter(gs);
  }

  ParameterBlock xs_entry("0");
  xs_entry.AddParameter(ParameterBlock("block_ids", std::vector<int>{0}));
  xs_entry.AddParameter("xs", MakeScatteringXS(1.0, fission));
  ParameterBlock xs_map("xs_map");
  xs_map.ChangeToArray();
  xs_map.AddParameter(xs_entry);

  ParameterBlock boundaries("boundary_conditions");
  boundaries.ChangeToArray();
  for (const auto* name : {"xmin", "xmax", "ymin", "ymax", "zmin", "zmax"})
  {
    ParameterBlock boundary(std::to_string(boundaries.GetNumParameters()));
    boundary.AddParameter("name", std::string(name));
    boundary.AddParameter("type", std::string("reflecting"));
    boundaries.AddParameter(boundary);
  }

  // The GPU gate explicitly selects this unit test and requests a device sweep.
  const auto* gpu = std::getenv("OPENSN_TEST_DEVICE_SOURCE_GPU"); // NOLINT(concurrency-mt-unsafe)
  const bool use_gpu = gpu and std::string_view(gpu) == "1";
  ParameterBlock params;
  params.AddParameter("use_gpus", use_gpu);
  // CBC keeps MPI calls on the initializing thread of the unit harness.
  if (use_gpu)
    params.AddParameter("sweep_type", std::string("CBC"));
  params.AddParameter("mesh", grid);
  params.AddParameter("num_groups", 2);
  params.AddParameter(groupsets);
  params.AddParameter(xs_map);
  params.AddParameter(boundaries);
  ParameterBlock options("options");
  options.AddParameter("use_source_moments", true);
  options.AddParameter("use_precursors", fission);
  options.AddParameter("deterministic_sweeps", deterministic);
  if (use_gpu)
    options.AddParameter("gpu_cbc_sweep_workers", gpu_workers);
  options.AddParameter("ags_tolerance", 1.0e-12);
  options.AddParameter("verbose_inner_iterations", false);
  options.AddParameter("verbose_outer_iterations", false);
  params.AddParameter(options);
  return DiscreteOrdinatesProblem::Create(params);
}

} // namespace

TEST(DeviceSourceTest, TransferRevisionFollowsMutations)
{
  auto xs = MakeScatteringXS();
  auto revision = xs->GetTransferRevision();
  xs->Scale(0.5);
  EXPECT_NE(xs->GetTransferRevision(), revision);
  revision = xs->GetTransferRevision();
  xs->SetAdjointMode(true);
  EXPECT_NE(xs->GetTransferRevision(), revision);

  revision = xs->GetTransferRevision();
  auto replacement = MakeScatteringXS();
  xs->ReplaceContents(std::move(*replacement));
  EXPECT_NE(xs->GetTransferRevision(), revision);
  EXPECT_TRUE(xs->GetAdjointMode());
}

TEST(DeviceSourceTest, FixedMomentsAndScatteringInReflectingMedium)
{
  auto problem = MakeProblem();
  ParameterBlock params;
  params.AddParameter("problem", std::shared_ptr<Problem>(problem));
  auto solver = SteadyStateSourceSolver::Create(params);
  solver->Initialize();
  const auto& layout = problem->GetFluxMomentLayout();
  const auto nodes = layout.GetNumLocalNodes();
  std::vector<double> fixed(layout.GetNumLocalDOFs());

  // A constant isotropic flux has zero streaming. On the represented groups, prescribe
  // q = (T - S) phi in forward mode and q = (T - S^T) phi in adjoint mode.
  // The XS carries a third group with nonzero coupling in both directions.
  const auto& xs = problem->GetBlockID2XSMap().at(0);
  double scatter = 1.0;
  double total = 1.0;
  for (const double scale : {1.0, 0.5, 0.25, 0.75, 1.25})
  {
    if (scale == 0.25)
    {
      scatter = 0.5;
      *xs = *MakeScatteringXS(scatter);
    }
    if (scale == 0.75)
    {
      xs->Scale(2.0); // In-place change to both the scattering and the sweep total XS.
      total *= 2.0;
      scatter *= 2.0;
    }
    if (scale == 1.25)
      problem->SetAdjoint(true);
    const bool adjoint = problem->IsAdjoint();
    const double q0 = (2.0 * total - (adjoint ? 1.0 : 0.75) * scatter) * scale;
    const double q1 = (6.0 * total - (adjoint ? 1.625 : 1.75) * scatter) * scale;
    for (std::uint64_t node = 0; node < nodes; ++node)
    {
      fixed.at(layout.MapDOF(node, 0, 0)) = q0;
      fixed.at(layout.MapDOF(node, 0, 1)) = q1;
    }
    problem->SetExtSrcMomentsFrom(fixed);
    solver->Execute();
    EXPECT_TRUE(solver->IsConverged());
    const auto phi = std::as_const(problem->GetPhiNewLocal()).Data();
    const auto balance = solver->ComputeBalanceTable();
    // This spatially constant exact solution has no truncation error. Allow 2e-10 for the inner
    // and outer stopping criteria and residual reflecting-trace error.
    for (std::uint64_t node = 0; node < nodes; ++node)
    {
      EXPECT_NEAR(phi[layout.MapDOF(node, 0, 0)], scale, 2.0e-10);
      EXPECT_NEAR(phi[layout.MapDOF(node, 0, 1)], 2.0 * scale, 2.0e-10);
    }
    EXPECT_NEAR(balance.absorption_rate, q0 + q1, 2.0e-10);
    EXPECT_NEAR(balance.balance, 0.0, 2.0e-10);
  }
}

TEST(DeviceSourceTest, DeferredOutflowSurvivesFailedPreparationAndRebuild)
{
  const auto* gpu = std::getenv("OPENSN_TEST_DEVICE_SOURCE_GPU"); // NOLINT(concurrency-mt-unsafe)
  if (not gpu or std::string_view(gpu) != "1")
    GTEST_SKIP() << "Requires device sweeps";
  auto problem = MakeProblem();

  auto& q = problem->GetQMomentsLocal();
  q.Fill(1.0);
  const auto q_values = [&q] { return std::vector<double>(q.Data().begin(), q.Data().end()); };
  auto& bank = problem->GetOutflowBank();
  // Keep a read-only pointer for this test to inspect the underlying allocation without invoking
  // an observer. The bank layout is unchanged by the sweeps or the angular-storage rebuild.
  const auto* host_storage = bank.GetOutflowData().data();
  const auto& views = problem->GetCellOutflowViews();
  const auto& cached = views.front();
  problem->GetWGSContext(0).ApplyInverseTransportOperator(ZERO_INCOMING_DELAYED_PSI);
  EXPECT_TRUE(std::all_of(
    host_storage, host_storage + bank.GetSize(), [](double value) { return value == 0.0; }));

  if (mpi_comm.size() > 1)
  {
    auto& second = problem->GetGroupset(1);
    const auto first_group = second.first_group;
    if (mpi_comm.rank() == 0)
      second.first_group = 0; // The endpoints stay in bounds, but disagree with the cached width.
    auto& context = problem->GetWGSContext(1);
    EXPECT_THROW(context.ApplyInverseTransportOperator(ZERO_INCOMING_DELAYED_PSI),
                 std::runtime_error);

    // A valid rank adds fixed moments to the nonzero host Q during RHS assembly. A failure on
    // the other rank must restore each solver's original scratch slice before a retry.
    const auto original_q = q_values();
    problem->SetExtSrcMomentsFrom(std::vector<double>(q.Size(), 1.0));
    EXPECT_THROW(problem->GetWGSSolver(1)->Solve(), std::runtime_error);
    EXPECT_EQ(q_values(), original_q);

    // The valid rank enters the fused source/clear path with a zero host source base. Its
    // completed first-group values must survive rejection by the source agreement as well.
    q.Fill(0.0);
    EXPECT_THROW(context.AssembleAndSweep(APPLY_WGS_SCATTER_SOURCES), std::runtime_error);
    q.Fill(1.0);
    second.first_group = first_group;
    EXPECT_THROW(problem->PublishOutflowForHost(), std::runtime_error);
    problem->SetSaveAngularFlux(true);
    EXPECT_THROW(problem->PublishOutflowForHost(), std::runtime_error);
  }
  problem->GetWGSContext(1).ApplyInverseTransportOperator(ZERO_INCOMING_DELAYED_PSI);
  for (std::size_t i = 1; i < bank.GetSize(); i += 2)
    EXPECT_EQ(host_storage[i], 0.0);

  // The failed publication can have downloaded the completed first group on the rank
  // that rejected the clear. Rebuild and retry must preserve the finished group.
  // The fixed source drives outgoing flux in both sweeps.
  problem->SetSaveAngularFlux(false);
  for (const auto& cell : problem->GetGrid()->GetLocalCells())
    for (std::size_t f = 0; f < cell->faces.size(); ++f)
      if (not cell->faces[f].has_neighbor)
      {
        EXPECT_GT(views.at(cell->local_id).Get(f, 0), 0.0);
        EXPECT_GT(views.at(cell->local_id).Get(f, 1), 0.0);
      }

  auto& first = problem->GetGroupset(0);
  problem->ZeroOutflowBalanceVars(first);
  EXPECT_EQ(cached.Get(0, 0), 0.0);
  const auto& observed = bank.GetOutflowData();
  for (std::size_t i = 0; i < observed.size(); i += 2)
  {
    EXPECT_EQ(observed[i], 0.0);
    EXPECT_GT(observed[i + 1], 0.0);
  }
}

TEST(DeviceSourceTest, ScaledFissionBaseUsesRepresentedProductionAndRefreshesXS)
{
  auto problem = MakeProblem(true);
  const auto& layout = problem->GetFluxMomentLayout();
  const auto nodes = layout.GetNumLocalNodes();
  const auto phi = problem->GetPhiOldLocal().Data();
  for (std::uint64_t node = 0; node < nodes; ++node)
  {
    phi[layout.MapDOF(node, 0, 0)] = 1.0;
    phi[layout.MapDOF(node, 0, 1)] = 2.0;
  }

  // Only the first two groups contribute. Prompt production is 1.5, delayed production
  // is 0.5, and their spectra are different. Scale the whole source by 1/k = 0.5.
  const auto& xs = problem->GetBlockID2XSMap().at(0);
  for (const double multiplier : {1.0, 0.5})
  {
    xs->Scale(multiplier);
    const auto base = problem->BeginPIFissionSource(phi, 0.5);
    const auto q = std::as_const(problem->GetQMomentsLocal()).Data();
    for (std::uint64_t node = 0; node < nodes; ++node)
    {
      EXPECT_NEAR(
        q[layout.MapDOF(node, 0, 0)], multiplier * 0.5 * (0.5 * 1.5 + 0.2 * 0.5), 1.0e-14);
      EXPECT_NEAR(
        q[layout.MapDOF(node, 0, 1)], multiplier * 0.5 * (0.3 * 1.5 + 0.4 * 0.5), 1.0e-14);
    }
  }
}

TEST(DeviceSourceTest, ExplicitUnitFissionScaleKeepsHostSourceScopesSeparate)
{
  auto problem = MakeProblem();
  auto& q = problem->GetQMomentsLocal();
  const auto& groupset = problem->GetGroupsets().front();
  const auto block = problem->GetFluxBlock(groupset);
  const auto source = [block](const LBSGroupset&,
                              const GroupsetBlockedSpan<double>& q,
                              const GroupsetBlockedSpan<const double>&,
                              SourceFlags flags)
  {
    const bool fission = flags & APPLY_WGS_FISSION_SOURCES;
    const bool scatter = flags & APPLY_WGS_SCATTER_SOURCES;
    EXPECT_NE(fission, scatter);
    if (fission)
      q.Block(block)[0] += 2.0;
    else
    {
      EXPECT_EQ(q.Block(block)[0], 2.0);
      q.Block(block)[0] += 3.0;
    }
  };
  problem->AssembleSourceForSweep(
    groupset,
    APPLY_WGS_FISSION_SOURCES | APPLY_WGS_SCATTER_SOURCES,
    source,
    false,
    true,
    [](bool) { return DiscreteOrdinatesProblem::DeviceSweepDestination{}; },
    true,
    1.0);
  EXPECT_EQ(std::as_const(q).Block(block)[0], 5.0);
}

TEST(DeviceSourceTest, NonzeroHostBaseAccumulatesInSweep)
{
  auto problem = MakeProblem();
  auto supplied = MakeProblem();
  const auto& layout = problem->GetFluxMomentLayout();
  const auto nodes = layout.GetNumLocalNodes();
  const auto q = problem->GetQMomentsLocal().Data();
  const auto reference_q = supplied->GetQMomentsLocal().Data();
  const auto phi = problem->GetPhiOldLocal().Data();
  for (std::uint64_t node = 0; node < nodes; ++node)
  {
    q[layout.MapDOF(node, 0, 0)] = 0.75;
    q[layout.MapDOF(node, 0, 1)] = 3.0;
    phi[layout.MapDOF(node, 0, 0)] = 2.0;
    reference_q[layout.MapDOF(node, 0, 0)] = 0.75 + 0.5 * 2.0;
  }
  problem->GetWGSContext(0).AssembleAndSweep(APPLY_WGS_SCATTER_SOURCES | ZERO_INCOMING_DELAYED_PSI);
  supplied->GetWGSContext(0).ApplyInverseTransportOperator(ZERO_INCOMING_DELAYED_PSI);
  const auto actual = std::as_const(problem->GetPhiNewLocal()).Data();
  const auto expected = std::as_const(supplied->GetPhiNewLocal()).Data();
  for (std::uint64_t node = 0; node < nodes; ++node)
  {
    const auto g0 = layout.MapDOF(node, 0, 0);
    EXPECT_NEAR(actual[g0], expected[g0], 1.0e-14);
    EXPECT_EQ(q[layout.MapDOF(node, 0, 1)], 3.0);
    if (problem->UseGPUs())
      EXPECT_EQ(q[g0], 0.75);
  }
}

// Reflecting faces and a constant isotropic flux cancel the streaming term. For phi = (1.25, 2)
// the exact source (Sigma_t - Sigma_s) phi is (1.625, 4.1875) using MakeScatteringXS. Every
// evaluation reaches both worker streams, so each record must have two waits. The moment
// tolerance allows accumulated roundoff and the 1e-13 inner and 1e-12 outer solve tolerances.
TEST(DeviceSourceTest, SweepStreamsWaitForTheSourceWithoutAHostWait)
{
  const auto* gpu = std::getenv("OPENSN_TEST_DEVICE_SOURCE_GPU"); // NOLINT(concurrency-mt-unsafe)
  if (not gpu or std::string_view(gpu) != "1")
    GTEST_SKIP() << "Requires device sweeps";

  auto problem = MakeProblem(false, true, "classic_richardson", 2);
  ParameterBlock params;
  params.AddParameter("problem", std::shared_ptr<Problem>(problem));
  auto solver = SteadyStateSourceSolver::Create(params);
  solver->Initialize();
  const auto& layout = problem->GetFluxMomentLayout();
  std::vector<double> fixed(layout.GetNumLocalDOFs());
  for (std::uint64_t node = 0; node < layout.GetNumLocalNodes(); ++node)
  {
    fixed.at(layout.MapDOF(node, 0, 0)) = 1.625;
    fixed.at(layout.MapDOF(node, 0, 1)) = 4.1875;
  }
  problem->SetExtSrcMomentsFrom(fixed);
  ResetDeviceSourceWaits();
  solver->Execute();
  ASSERT_TRUE(solver->IsConverged());

  for (const auto& groupset : problem->GetGroupsets())
    ASSERT_GT(groupset.angle_agg->GetNumAngleSets(), 1U);
  const auto records = GetDeviceSourceWaits(DeviceSourceWait::RECORD);
  EXPECT_GT(records, 0U);
  EXPECT_EQ(GetDeviceSourceWaits(DeviceSourceWait::STREAM), 2 * records);

  const auto phi = std::as_const(problem->GetPhiNewLocal()).Data();
  for (std::uint64_t node = 0; node < layout.GetNumLocalNodes(); ++node)
  {
    EXPECT_NEAR(phi[layout.MapDOF(node, 0, 0)], 1.25, 2.0e-12);
    EXPECT_NEAR(phi[layout.MapDOF(node, 0, 1)], 2.0, 2.0e-12);
  }
}
