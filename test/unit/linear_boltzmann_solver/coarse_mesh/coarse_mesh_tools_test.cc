// SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/acceleration/coarse_mesh_tools.h"
#include "framework/runtime.h"
#include "gtest/gtest.h"
#include <vector>

using namespace opensn;

namespace
{

/**
 * Two groups: removal 1 and 2, scattering 0.5 from group 0 to group 1, and production 1 and 3 into
 * group 0 per unit flux in groups 0 and 1. Diffusion coefficients 1/3 and 1/6.
 */
CoarseCellXS
TwoGroupCell()
{
  CoarseCellXS xs;
  xs.diffusion = {1.0 / 3.0, 1.0 / 6.0};
  xs.removal = {1.0, 2.0};
  xs.scattering = {0.0, 0.0, 0.5, 0.0};
  xs.production = {1.0, 3.0, 0.0, 0.0};
  return xs;
}

} // namespace

TEST(CoarseMeshTools, FlatFluxFissionSourceSumsOverRanksWithoutCoarseCells)
{
  // Only rank 0 holds a coarse cell, of volume 2. The sum is collective, so every rank, including
  // those without coarse cells, must take part with the same number of groups.
  CoarseMeshXS xs;
  xs.num_groups = 2;
  if (mpi_comm.rank() == 0)
  {
    xs.cells.push_back(TwoGroupCell());
    xs.volumes.push_back(2.0);
  }
  const auto source = FlatFluxFissionSource(xs);
  ASSERT_EQ(source.size(), 2U);
  EXPECT_DOUBLE_EQ(source[0], 2.0 * (1.0 + 3.0));
  EXPECT_DOUBLE_EQ(source[1], 0.0);
}

TEST(CoarseMeshTools, InfiniteMediumSpectrumSolvesTheCellBalance)
{
  // (T - S) xi = s with s = (1, 0): xi_0 = 1 / 1 and xi_1 = 0.5 xi_0 / 2.
  const auto xi = InfiniteMediumSpectrum(TwoGroupCell(), {1.0, 0.0});
  ASSERT_EQ(xi.size(), 2U);
  EXPECT_DOUBLE_EQ(xi[0], 1.0);
  EXPECT_DOUBLE_EQ(xi[1], 0.25);

  // A group without removal and without outscattering makes T - S singular.
  auto singular = TwoGroupCell();
  singular.removal[1] = 0.0;
  EXPECT_TRUE(InfiniteMediumSpectrum(singular, {1.0, 0.0}).empty());
}

TEST(CoarseMeshTools, CollapseWeightsByTheNormalizedSpectrum)
{
  // Every rank holds one cell. The fission source of a flat flux is (4 P, 0) with P ranks, so the
  // spectrum is proportional to (1, 0.25) and normalizes to (0.8, 0.2) in one coarse group.
  CoarseMeshXS xs;
  xs.num_groups = 2;
  xs.cells.push_back(TwoGroupCell());
  xs.volumes.push_back(1.0);
  const auto collapsed = CollapseCoarseMeshXS(xs, 2, "test");
  ASSERT_EQ(collapsed.cells.size(), 1U);
  ASSERT_EQ(collapsed.spectra.size(), 1U);
  EXPECT_DOUBLE_EQ(collapsed.spectra[0][0], 0.8);
  EXPECT_DOUBLE_EQ(collapsed.spectra[0][1], 0.2);
  const auto& cx = collapsed.cells[0];
  ASSERT_EQ(cx.removal.size(), 1U);
  EXPECT_DOUBLE_EQ(cx.diffusion[0], 0.8 / 3.0 + 0.2 / 6.0);
  // In-group scattering of the coarse group leaves its removal: 0.8 + 0.4 - 0.5 * 0.8.
  EXPECT_DOUBLE_EQ(cx.removal[0], 0.8 * 1.0 + 0.2 * 2.0 - 0.5 * 0.8);
  EXPECT_DOUBLE_EQ(cx.production[0], 1.0 * 0.8 + 3.0 * 0.2);

  // One group per coarse group keeps the coefficients and gives unit spectra.
  const auto kept = CollapseCoarseMeshXS(xs, 1, "test");
  EXPECT_EQ(kept.cells[0].removal, xs.cells[0].removal);
  EXPECT_EQ(kept.spectra[0], std::vector<double>({1.0, 1.0}));
}
