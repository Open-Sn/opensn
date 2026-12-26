// SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#include "gmock/gmock.h"
#include "test/unit/common/mesh_builders.h"

#include "framework/math/spatial_discretization/finite_element/piecewise_linear/piecewise_linear_continuous.h"
#include "framework/math/spatial_discretization/finite_element/piecewise_linear/piecewise_linear_discontinuous.h"
#include "framework/mesh/mesh/mesh.h"
#include "framework/runtime.h"

#include <cstdint>
#include <filesystem>
#include <memory>
#include <vector>

using namespace opensn;

// A triangle fills the notch of a non-convex pentagon, so the two cells share two edges. Every node
// connects to the 3 + 5 nodes of the two cells with PWLD. Counting the neighbor once per shared
// edge would give more entries than the matrix has columns, which PETSc rejects. The five nodes of
// PWLC all belong to the pentagon, so each connects to all five.
TEST(SparsityPattern, NeighborThatSharesTwoFacesCountsOnce)
{
  // The mesh has two cells, and every rank must own at least one.
  if (opensn::mpi_comm.size() > 2)
    GTEST_SKIP() << "The mesh has two cells, so it needs at most two ranks.";

  auto grid = BuildMeshFromFile(std::filesystem::path(OPENSN_TEST_ROOT) / "python" / "modules" /
                                "linear_boltzmann_solvers" / "transport_steady" /
                                "cbc_distributed_cycle.obj");
  ASSERT_EQ(grid->GetGlobalNumberOfCells(), 2);

  const auto check = [](const SpatialDiscretization& sdm, int64_t num_connections)
  {
    std::vector<int64_t> in_diag, off_diag;
    sdm.BuildSparsityPattern(in_diag, off_diag, sdm.UNITARY_UNKNOWN_MANAGER);
    const auto num_local = static_cast<int64_t>(sdm.GetNumLocalDOFs(sdm.UNITARY_UNKNOWN_MANAGER));
    ASSERT_EQ(in_diag.size(), num_local);
    ASSERT_EQ(off_diag.size(), num_local);
    for (int64_t i = 0; i < num_local; ++i)
    {
      EXPECT_EQ(in_diag[i], num_local);
      EXPECT_EQ(in_diag[i] + off_diag[i], num_connections);
    }
  };
  check(*PieceWiseLinearDiscontinuous::New(grid), 8);
  check(*PieceWiseLinearContinuous::New(grid), 5);
}
