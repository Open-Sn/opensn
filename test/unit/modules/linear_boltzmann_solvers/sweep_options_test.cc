// SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#include "test/unit/common/mesh_builders.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/discrete_ordinates_problem.h"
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
#include <memory>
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
ExpectSameSPDS(const SPDS& a, const SPDS& b)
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
  const auto build = [&](std::size_t num_setup_threads)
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
  const auto serial = build(1);
  const auto threaded = build(4);

  ASSERT_EQ(serial.quadrature_order, threaded.quadrature_order);
  for (const auto& quadrature : serial.quadrature_order)
  {
    const auto& spds_serial = serial.quadrature_spds_map.at(quadrature);
    const auto& spds_threaded = threaded.quadrature_spds_map.at(quadrature);
    ASSERT_EQ(spds_serial.size(), spds_threaded.size());
    ASSERT_GT(spds_serial.size(), 4U);
    for (std::size_t i = 0; i < spds_serial.size(); ++i)
      ExpectSameSPDS(*spds_serial[i], *spds_threaded[i]);

    const auto& fluds_serial = serial.quadrature_fluds_commondata_map.at(quadrature);
    const auto& fluds_threaded = threaded.quadrature_fluds_commondata_map.at(quadrature);
    ASSERT_EQ(fluds_serial.size(), spds_serial.size());
    ASSERT_EQ(fluds_threaded.size(), spds_serial.size());
    for (std::size_t i = 0; i < fluds_serial.size(); ++i)
    {
      EXPECT_EQ(&fluds_serial[i]->GetSPDS(), spds_serial[i].get());
      EXPECT_EQ(&fluds_threaded[i]->GetSPDS(), spds_threaded[i].get());
    }
  }
}

bool
HasGPU()
{
  return not GetVisibleGPUIDs().empty();
}

} // namespace

TEST(SweepSetupThreads, DefaultUsesTheOpenSnThreadCount)
{
  const auto grid = MakeBoxMesh();
  const auto automatic = MakeProblem(grid, {});
  EXPECT_EQ(automatic->GetOptions().sweep_setup_threads, 0U);
  EXPECT_EQ(automatic->GetSweepSetupThreads(), std::max(1U, opensn_num_threads));

  const auto three = MakeProblem(grid, {.sweep_setup_threads = 3});
  EXPECT_EQ(three->GetSweepSetupThreads(), 3U);
}

TEST(SweepSetupThreads, RejectsNegativeCounts)
{
  const auto grid = MakeBoxMesh();
  EXPECT_THROW(MakeProblem(grid, {.sweep_setup_threads = -1}), std::invalid_argument);
}

TEST(SweepSetupThreads, HostSetupDoesNotDependOnThreadCount)
{
  for (const auto& grid : {MakeBoxMesh(), MakeTetMesh()})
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
