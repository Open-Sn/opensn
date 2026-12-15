// SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#include "test/unit/common/mesh_builders.h"
#include "framework/math/quadratures/angular/product_quadrature.h"
#include "framework/math/spatial_discretization/finite_element/piecewise_linear/piecewise_linear_discontinuous.h"
#include "framework/runtime.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep/scheduler/sweep_scheduler.h"
#include "gtest/gtest.h"
#include <array>
#include <cstdint>
#include <map>
#include <memory>
#include <optional>
#include <span>
#include <stdexcept>
#include <vector>

using namespace opensn;

TEST(SweepPreparationTest, ReportsFailureOnEveryRank)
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
    for (const bool all_fail : {true, false})
    {
      SCOPED_TRACE(all_fail);
      const std::array<double, 1> read_only{0.0};
      std::optional<GroupsetBlockedVector::ScopedBlockOverride> redirect;
      if (all_fail or mpi_comm.rank() == mpi_comm.size() - 1)
        redirect.emplace(destination_phi, 0, std::span<const double>(read_only));
      EXPECT_THROW(scheduler.PrepareForSolve(), std::logic_error);
      redirect.reset();
      EXPECT_NO_THROW(scheduler.PrepareForSolve());
      EXPECT_NO_THROW(scheduler.Sweep());
    }
  }
}
