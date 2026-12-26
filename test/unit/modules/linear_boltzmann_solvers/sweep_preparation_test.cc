// SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#include "test/unit/common/mesh_builders.h"
#include "framework/math/quadratures/angular/product_quadrature.h"
#include "framework/math/spatial_discretization/finite_element/piecewise_linear/piecewise_linear_discontinuous.h"
#include "framework/runtime.h"
#include "framework/materials/multi_group_xs/multi_group_xs.h"
#include "framework/parameters/parameter_block.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/discrete_ordinates_problem.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/solvers/solver_scheme.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep/scheduler/sweep_scheduler.h"
#include "gtest/gtest.h"
#include <array>
#include <cstdint>
#include <map>
#include <memory>
#include <optional>
#include <span>
#include <stdexcept>
#include <string>
#include <vector>

using namespace opensn;

// A chunk factory that rejects its input raises its own exception type from the solver setup.
TEST(SweepPreparationTest, ChunkConstructionErrorKeepsItsType)
{
  auto mesh = BuildLineMesh(1.0, static_cast<unsigned int>(mpi_comm.size()), 0.0);
  mesh->SetUniformBlockID(0);
  ParameterBlock groupset("0");
  groupset.AddParameter(ParameterBlock("groups_from_to", std::vector<int>{0, 0}));
  const std::shared_ptr<AngularQuadrature> quadrature =
    std::make_shared<GLProductQuadrature1DSlab>(4, 0);
  groupset.AddParameter("angular_quadrature", quadrature);
  ParameterBlock groupsets("groupsets");
  groupsets.AddParameter(groupset);
  groupsets.ChangeToArray();
  ParameterBlock xs_entry("0");
  xs_entry.AddParameter(ParameterBlock("block_ids", std::vector<int>{0}));
  xs_entry.AddParameter(
    "xs", std::make_shared<MultiGroupXS>(MultiGroupXS::CreateSimpleOneGroup(1.0, 0.0)));
  ParameterBlock xs_map("xs_map");
  xs_map.AddParameter(xs_entry);
  xs_map.ChangeToArray();
  ParameterBlock params;
  params.AddParameter("mesh", mesh);
  params.AddParameter("num_groups", 1);
  params.AddParameter(groupsets);
  params.AddParameter(xs_map);
  const auto problem = DiscreteOrdinatesProblem::Create(params);

  const auto factory = [](LBSGroupset&) -> std::shared_ptr<SweepChunk>
  { throw std::invalid_argument("Unsupported quadrature."); };
  try
  {
    BuildSolvers(*problem, {}, factory);
    FAIL() << "The factory error was lost.";
  }
  catch (const std::invalid_argument& error)
  {
    EXPECT_NE(std::string(error.what()).find("Unsupported quadrature."), std::string::npos);
  }
}

// After a failed preparation, the same scheduler can prepare and sweep.
TEST(SweepPreparationTest, RecoversFromPreparationFailure)
{
  auto mesh = BuildLineMesh(1.0, static_cast<unsigned int>(mpi_comm.size()), 0.0);
  const auto discretization = PieceWiseLinearDiscontinuous::New(mesh);
  LBSGroupset groupset(0);
  groupset.size = 1;
  groupset.quadrature = std::make_shared<GLProductQuadrature1DSlab>(4, 0);
  std::map<std::uint64_t, std::shared_ptr<SweepBoundary>> boundaries;
  AngleAggregation angles(groupset, boundaries, groupset.quadrature, mesh, false);
  GroupsetBlockedVector destination_phi({1});
  const GroupsetBlockedVector source({1});
  auto psi = MakePsiLocalStorage(false);
  const std::vector<UnitCellMatrices> matrices;
  const std::vector<CellLBSView> transport;
  std::vector<CellOutflowView> outflows;
  const BlockID2XSMap xs;
  SweepChunk chunk(destination_phi,
                   *psi,
                   mesh,
                   *discretization,
                   matrices,
                   transport,
                   outflows,
                   source,
                   0,
                   groupset,
                   xs,
                   1,
                   2,
                   2);

  for (const auto algorithm :
       {SchedulingAlgorithm::FIRST_IN_FIRST_OUT, SchedulingAlgorithm::DEPTH_OF_GRAPH})
  {
    SCOPED_TRACE(static_cast<int>(algorithm));
    SweepScheduler scheduler(algorithm, angles, chunk, false);
    const std::array<double, 1> read_only{0.0};
    std::optional<GroupsetBlockedVector::ScopedBlockOverride> redirect;
    redirect.emplace(destination_phi, 0, std::span<const double>(read_only));
    EXPECT_THROW(scheduler.PrepareForSolve(), std::logic_error);
    // With several ranks, a failed preparation in Sweep() aborts the job instead of throwing.
    if (mpi_comm.size() == 1)
    {
      EXPECT_THROW(scheduler.Sweep(), std::logic_error);
    }
    redirect.reset();
    EXPECT_NO_THROW(scheduler.PrepareForSolve());
    EXPECT_NO_THROW(scheduler.Sweep());
  }
}
