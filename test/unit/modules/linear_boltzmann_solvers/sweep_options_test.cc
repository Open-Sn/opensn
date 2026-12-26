// SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#include "test/unit/common/mesh_builders.h"
#include "test/unit/common/single_cpu_affinity.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/discrete_ordinates_problem.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep/communicators/cbcd_async_comm.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep/fluds/cbc_fluds_common_data.h"
#ifdef __OPENSN_WITH_GPU__
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep/fluds/cbcd_fluds_common_data.h"
#endif
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep/spds/cbc.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep/sweep_runtime_builder.h"
#include "framework/gpu/device_binding.h"
#include "framework/materials/multi_group_xs/multi_group_xs.h"
#include "framework/math/quadratures/angular/product_quadrature.h"
#include "framework/mesh/mesh/mesh.h"
#include "framework/parameters/parameter_block.h"
#include "framework/runtime.h"
#include <gtest/gtest.h>
#include <algorithm>
#include <cstddef>
#include <filesystem>
#include <iostream>
#include <memory>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

using namespace opensn;

namespace
{

struct ProblemSettings
{
  std::string sweep_type = "AAH";
  bool use_gpus = false;
  int sweep_setup_threads = -2;
  int gpu_cbc_sweep_workers = -2;
};

std::shared_ptr<DiscreteOrdinatesProblem>
MakeProblem(const std::shared_ptr<Mesh>& grid, const ProblemSettings& settings)
{
  ParameterBlock groupset("0");
  groupset.AddParameter(ParameterBlock("groups_from_to", std::vector<int>{0, 0}));
  groupset.AddParameter(
    "angular_quadrature",
    std::shared_ptr<AngularQuadrature>(std::make_shared<GLCProductQuadrature3DXYZ>(2, 4, 0)));
  ParameterBlock groupsets("groupsets");
  groupsets.AddParameter(groupset);
  groupsets.ChangeToArray();

  ParameterBlock xs_entry("0");
  xs_entry.AddParameter(ParameterBlock("block_ids", std::vector<int>{0}));
  xs_entry.AddParameter(
    "xs", std::make_shared<MultiGroupXS>(MultiGroupXS::CreateSimpleOneGroup(1.0, 0.5)));
  ParameterBlock xs_map("xs_map");
  xs_map.AddParameter(xs_entry);
  xs_map.ChangeToArray();

  ParameterBlock options("options");
  options.AddParameter("verbose_inner_iterations", false);
  if (settings.sweep_setup_threads != -2)
    options.AddParameter("sweep_setup_threads", settings.sweep_setup_threads);
  if (settings.gpu_cbc_sweep_workers != -2)
    options.AddParameter("gpu_cbc_sweep_workers", settings.gpu_cbc_sweep_workers);

  ParameterBlock params;
  params.AddParameter("mesh", grid);
  params.AddParameter("num_groups", 1);
  params.AddParameter(groupsets);
  params.AddParameter(xs_map);
  params.AddParameter(options);
  params.AddParameter("sweep_type", settings.sweep_type);
  params.AddParameter("use_gpus", settings.use_gpus);
  return DiscreteOrdinatesProblem::Create(params);
}

std::shared_ptr<Mesh>
MakeBoxMesh()
{
  auto grid = BuildBoxMesh(1.0, 4, 0.0);
  grid->SetUniformBlockID(0);
  return grid;
}

std::shared_ptr<Mesh>
MakeTetMesh()
{
  auto grid = BuildMeshFromFile(std::filesystem::path(OPENSN_TEST_ROOT) / "assets" / "mesh" /
                                "gmsh_all_tets.vtu");
  grid->SetUniformBlockID(0);
  return grid;
}

std::vector<CellFaceNodalMapping>
MakeNodalMappings(const Mesh& grid)
{
  std::vector<CellFaceNodalMapping> mappings;
  for (const auto& cell : grid.GetLocalCells())
  {
    CellFaceNodalMapping cell_mapping;
    for (const auto& face : cell->faces)
    {
      std::vector<short> face_nodes;
      std::vector<short> cell_nodes;
      int adjacent_face = -1;
      if (face.has_neighbor)
      {
        grid.FindAssociatedVertices(face, face_nodes);
        grid.FindAssociatedCellVertices(face, cell_nodes);
        adjacent_face = face.GetNeighborAdjacentFaceIndex(&grid);
      }
      cell_mapping.emplace_back(adjacent_face, face_nodes, cell_nodes);
    }
    mappings.push_back(cell_mapping);
  }
  return mappings;
}

void
ExpectSameSPDS(const SPDS& a, const SPDS& b, bool expect_cbc)
{
  EXPECT_EQ(a.GetOmega().x, b.GetOmega().x);
  EXPECT_EQ(a.GetOmega().y, b.GetOmega().y);
  EXPECT_EQ(a.GetOmega().z, b.GetOmega().z);
  EXPECT_EQ(a.GetLocalSubgrid(), b.GetLocalSubgrid());
  EXPECT_EQ(a.GetLevelizedLocalSubgrid(), b.GetLevelizedLocalSubgrid());
  EXPECT_EQ(a.GetLocationDependencies(), b.GetLocationDependencies());
  EXPECT_EQ(a.GetLocationSuccessors(), b.GetLocationSuccessors());
  EXPECT_EQ(a.GetDelayedLocationDependencies(), b.GetDelayedLocationDependencies());
  EXPECT_EQ(a.GetDelayedLocationSuccessors(), b.GetDelayedLocationSuccessors());
  EXPECT_EQ(a.GetLocalSweepFAS(), b.GetLocalSweepFAS());
  EXPECT_EQ(a.GetCellFaceOrientations().GetOffsets(), b.GetCellFaceOrientations().GetOffsets());
  EXPECT_TRUE(
    std::ranges::equal(a.GetCellFaceOrientations().GetAll(), b.GetCellFaceOrientations().GetAll()));

  const auto* cbc_a = dynamic_cast<const CBC_SPDS*>(&a);
  const auto* cbc_b = dynamic_cast<const CBC_SPDS*>(&b);
  ASSERT_EQ(cbc_a != nullptr, expect_cbc);
  ASSERT_EQ(cbc_b != nullptr, expect_cbc);
  if (cbc_a == nullptr)
    return;
  EXPECT_EQ(cbc_a->GetId(), cbc_b->GetId());
  EXPECT_EQ(cbc_a->GetCellFaceOffsets(), cbc_b->GetCellFaceOffsets());
  EXPECT_EQ(cbc_a->GetInitialTaskDependencyCounts(), cbc_b->GetInitialTaskDependencyCounts());
  EXPECT_EQ(cbc_a->GetInitialReadyTasks(), cbc_b->GetInitialReadyTasks());
  EXPECT_TRUE(std::ranges::equal(cbc_a->GetRemoteCycleFaces(), cbc_b->GetRemoteCycleFaces()));
  const auto& graph_a = cbc_a->GetHostTaskGraph();
  const auto& graph_b = cbc_b->GetHostTaskGraph();
  EXPECT_EQ(graph_a.successor_offsets, graph_b.successor_offsets);
  EXPECT_EQ(graph_a.successors, graph_b.successors);
}

// Compare the types and, for host CBC, the layout. The other types expose no layout to compare.
void
ExpectSameFLUDSCommonData(const FLUDSCommonData& a,
                          const FLUDSCommonData& b,
                          const Mesh& grid,
                          bool expect_cbc,
                          bool use_gpus)
{
  const bool expect_host_cbc = expect_cbc and not use_gpus;
  const auto* cbc_a = dynamic_cast<const CBC_FLUDSCommonData*>(&a);
  const auto* cbc_b = dynamic_cast<const CBC_FLUDSCommonData*>(&b);
  ASSERT_EQ(cbc_a != nullptr, expect_host_cbc);
  ASSERT_EQ(cbc_b != nullptr, expect_host_cbc);
#ifdef __OPENSN_WITH_GPU__
  const bool expect_device_cbc = expect_cbc and use_gpus;
  EXPECT_EQ(dynamic_cast<const CBCD_FLUDSCommonData*>(&a) != nullptr, expect_device_cbc);
  EXPECT_EQ(dynamic_cast<const CBCD_FLUDSCommonData*>(&b) != nullptr, expect_device_cbc);
#endif
  if (cbc_a == nullptr)
    return;
  EXPECT_EQ(cbc_a->GetTotalOrdinaryFaceSlotNodes(), cbc_b->GetTotalOrdinaryFaceSlotNodes());
  EXPECT_EQ(cbc_a->GetDelayedLayoutIdentifier(1, 1), cbc_b->GetDelayedLayoutIdentifier(1, 1));
  for (const auto& cell : grid.GetLocalCells())
    for (unsigned int f = 0; f < cell->faces.size(); ++f)
    {
      const auto id = static_cast<std::uint32_t>(cell->local_id);
      EXPECT_EQ(cbc_a->GetFaceSlotNodeOffset(id, f), cbc_b->GetFaceSlotNodeOffset(id, f));
      EXPECT_EQ(cbc_a->IsDelayedNonlocalOutgoingFace(id, f),
                cbc_b->IsDelayedNonlocalOutgoingFace(id, f));
      EXPECT_EQ(cbc_a->IsDelayedLocalOutgoingFace(id, f), cbc_b->IsDelayedLocalOutgoingFace(id, f));
    }
}

/// Sets the OpenSn thread count for its lifetime.
class ScopedNumThreads
{
public:
  explicit ScopedNumThreads(unsigned int num_threads) : saved_(opensn_num_threads)
  {
    opensn_num_threads = num_threads;
  }
  ~ScopedNumThreads() { opensn_num_threads = saved_; }
  ScopedNumThreads(const ScopedNumThreads&) = delete;
  ScopedNumThreads& operator=(const ScopedNumThreads&) = delete;

private:
  unsigned int saved_;
};

void
ExpectSetupIndependentOfThreadCount(const DiscreteOrdinatesProblem& problem)
{
  const auto& grid = problem.GetGrid();
  const auto mappings = MakeNodalMappings(*grid);
  const auto Build = [&](std::size_t num_setup_threads)
  {
    return BuildSweepRuntime(problem.GetName(),
                             problem.GetGroupsets(),
                             grid,
                             problem.GetSweepType(),
                             problem.UseGPUs(),
                             problem.GetSpatialDiscretization(),
                             mappings,
                             num_setup_threads);
  };
  const auto serial = Build(1);
  const auto threaded = Build(4);
  const bool expect_cbc = problem.GetSweepType() == "CBC";

  const auto Compare = [&]
  {
    ASSERT_EQ(serial.quadrature_order, threaded.quadrature_order);
    for (const auto& quadrature : serial.quadrature_order)
    {
      const auto& spds_serial = serial.quadrature_spds_map.at(quadrature);
      const auto& spds_threaded = threaded.quadrature_spds_map.at(quadrature);
      ASSERT_EQ(spds_serial.size(), spds_threaded.size());
      ASSERT_GT(spds_serial.size(), 4U);
      for (std::size_t i = 0; i < spds_serial.size(); ++i)
        ExpectSameSPDS(*spds_serial[i], *spds_threaded[i], expect_cbc);

      const auto& fluds_serial = serial.quadrature_fluds_commondata_map.at(quadrature);
      const auto& fluds_threaded = threaded.quadrature_fluds_commondata_map.at(quadrature);
      ASSERT_EQ(fluds_serial.size(), spds_serial.size());
      ASSERT_EQ(fluds_threaded.size(), spds_serial.size());
      for (std::size_t i = 0; i < fluds_serial.size(); ++i)
      {
        EXPECT_EQ(&fluds_serial[i]->GetSPDS(), spds_serial[i].get());
        EXPECT_EQ(&fluds_threaded[i]->GetSPDS(), spds_threaded[i].get());
        ExpectSameFLUDSCommonData(
          *fluds_serial[i], *fluds_threaded[i], *grid, expect_cbc, problem.UseGPUs());
      }
    }
  };
  Compare();
  mpi_comm.barrier();
}

bool
HasGPU()
{
  return not GetVisibleGPUIDs().empty();
}

} // namespace

TEST(SweepSetupThreads, HostSetupDoesNotDependOnThreadCount)
{
  const auto grid = MakeBoxMesh();
  {
    const ScopedNumThreads num_threads(4);
    const auto automatic = MakeProblem(grid, {});
    EXPECT_EQ(automatic->GetOptions().sweep_setup_threads, 0U);
    EXPECT_EQ(automatic->GetSweepSetupThreads(), 4U);

    const auto fewer = MakeProblem(grid, {.sweep_setup_threads = 3});
    EXPECT_EQ(fewer->GetOptions().sweep_setup_threads, 3U);
    EXPECT_EQ(fewer->GetSweepSetupThreads(), 3U);

    // The OpenSn thread count caps the option.
    const auto more = MakeProblem(grid, {.sweep_setup_threads = 8});
    EXPECT_EQ(more->GetOptions().sweep_setup_threads, 8U);
    EXPECT_EQ(more->GetSweepSetupThreads(), 4U);
  }
  EXPECT_THROW(MakeProblem(grid, {.sweep_setup_threads = -1}), std::invalid_argument);
  for (const auto& grid : {grid, MakeTetMesh()})
    for (const std::string sweep_type : {"AAH", "CBC"})
    {
      SCOPED_TRACE(sweep_type + " on " + std::to_string(grid->GetGlobalNumberOfCells()) + " cells");
      ExpectSetupIndependentOfThreadCount(*MakeProblem(grid, {.sweep_type = sweep_type}));
    }
}

TEST(SweepSetupThreads, DeviceSetupDoesNotDependOnThreadCount)
{
  // Every rank must take the same path through the collective setup.
  int gpu_ranks = 0;
  mpi_comm.all_reduce(HasGPU() ? 1 : 0, gpu_ranks, mpi::op::sum<int>());
  if (gpu_ranks != mpi_comm.size())
    GTEST_SKIP() << "The device setup requires a GPU on every rank.";
  const auto grid = MakeBoxMesh();
  for (const std::string sweep_type : {"AAH", "CBC"})
  {
    SCOPED_TRACE(sweep_type);
    ExpectSetupIndependentOfThreadCount(
      *MakeProblem(grid, {.sweep_type = sweep_type, .use_gpus = true}));
  }
}

TEST(GPUCBCSweepWorkers, CountIsTheOptionLimitedByTheAngleSets)
{
  EXPECT_EQ(CBCD_NumSweepWorkers(8, 1), 1U);
  EXPECT_EQ(CBCD_NumSweepWorkers(8, 3), 3U);
  EXPECT_EQ(CBCD_NumSweepWorkers(8, 8), 8U);
  EXPECT_EQ(CBCD_NumSweepWorkers(2, 4), 2U);
  EXPECT_EQ(CBCD_NumSweepWorkers(1, 1), 1U);
}

TEST(GPUCBCSweepWorkers, DefaultIsEightWorkers)
{
  const auto grid = MakeBoxMesh();
  EXPECT_EQ(MakeProblem(grid, {.sweep_type = "CBC"})->GetGPUCBCSweepWorkers(), 8U);
  EXPECT_EQ(
    MakeProblem(grid, {.sweep_type = "CBC", .gpu_cbc_sweep_workers = 3})->GetGPUCBCSweepWorkers(),
    3U);
}

TEST(GPUCBCSweepWorkers, RejectsCountsBelowOne)
{
  const auto grid = MakeBoxMesh();
  for (const int workers : {0, -1})
    EXPECT_THROW(MakeProblem(grid, {.sweep_type = "CBC", .gpu_cbc_sweep_workers = workers}),
                 std::invalid_argument);
}

TEST(GPUCBCSweepWorkers, IgnoredWithoutGPUCBC)
{
  // The value differs between ranks.
  const int workers = 2 + mpi_comm.rank();
  const auto grid = MakeBoxMesh();
  for (const std::string sweep_type : {"AAH", "CBC"})
  {
    SCOPED_TRACE(sweep_type);
    EXPECT_NO_THROW(
      MakeProblem(grid, {.sweep_type = sweep_type, .gpu_cbc_sweep_workers = workers}));
  }
  int gpu_ranks = 0;
  mpi_comm.all_reduce(HasGPU() ? 1 : 0, gpu_ranks, mpi::op::sum<int>());
  if (gpu_ranks == mpi_comm.size())
  {
    EXPECT_NO_THROW(
      MakeProblem(grid, {.sweep_type = "AAH", .use_gpus = true, .gpu_cbc_sweep_workers = workers}));
  }
}

#ifdef __linux__
TEST(GPUCBCSweepWorkers, WarnsOnceWhenThreadsExceedCores)
{
  int gpu_ranks = 0;
  mpi_comm.all_reduce(HasGPU() ? 1 : 0, gpu_ranks, mpi::op::sum<int>());
  if (gpu_ranks != mpi_comm.size())
    GTEST_SKIP() << "GPU CBC requires a GPU on every rank.";
  const auto grid = MakeBoxMesh();
  const SingleCPUAffinity affinity;
  int restricted_ranks = 0;
  mpi_comm.all_reduce(affinity.IsActive() ? 1 : 0, restricted_ranks, mpi::op::sum<int>());
  if (restricted_ranks != mpi_comm.size())
    GTEST_SKIP() << "The CPU affinity of a rank cannot be changed.";

  const auto CountWarnings = [&grid](const ProblemSettings& settings)
  {
    std::ostringstream captured;
    auto* const cout_buffer = std::cout.rdbuf(captured.rdbuf());
    std::string error;
    try
    {
      MakeProblem(grid, settings);
    }
    catch (const std::exception& e)
    {
      error = e.what();
    }
    std::cout.rdbuf(cout_buffer);
    EXPECT_TRUE(error.empty()) << error;
    const auto output = captured.str();
    const std::string warning = "gpu_cbc_sweep_workers";
    int count = 0;
    for (auto pos = output.find(warning); pos != std::string::npos;
         pos = output.find(warning, pos + 1))
      ++count;
    return count;
  };

  const int on_root = mpi_comm.rank() == 0 ? 1 : 0;
  EXPECT_EQ(CountWarnings({.sweep_type = "CBC", .use_gpus = true, .gpu_cbc_sweep_workers = 2}),
            on_root);
  // One worker fits on one core unless the rank also runs the progress thread.
  EXPECT_EQ(CountWarnings({.sweep_type = "CBC", .use_gpus = true, .gpu_cbc_sweep_workers = 1}),
            mpi_comm.size() > 1 ? on_root : 0);
  // Only GPU CBC uses these workers.
  EXPECT_EQ(CountWarnings({.sweep_type = "AAH", .use_gpus = true, .gpu_cbc_sweep_workers = 2}), 0);
  EXPECT_EQ(CountWarnings({.sweep_type = "CBC", .gpu_cbc_sweep_workers = 2}), 0);
}
#endif
