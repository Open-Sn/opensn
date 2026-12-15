// SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep/angle_set/cbcd_angle_set.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep/fluds/cbcd_delayed_flux.h"
#include "gtest/gtest.h"
#include <array>
#include <cstdint>

namespace opensn::test
{

TEST(CBCDArrivalChain, ReflectingLeadersMustFitInByteCount)
{
  constexpr std::array initial{253U, 255U, 254U};
  constexpr std::array<std::uint32_t, 4> overflow{0, 0, 0, 2};
  constexpr std::array<std::uint32_t, 3> at_limit{0, 0, 2};
  EXPECT_FALSE(CBCD_AngleSet::CellDependenciesFit(initial, overflow));
  EXPECT_TRUE(CBCD_AngleSet::CellDependenciesFit(initial, at_limit));
  EXPECT_FALSE(CBCD_AngleSet::CellDependenciesFit(std::array{256U}, {}));
  EXPECT_FALSE(CBCD_AngleSet::CellDependenciesFit({}, std::array<std::uint32_t, 1>{0}));
  EXPECT_FALSE(CBCD_AngleSet::CellDependenciesFit(initial, std::array<std::uint32_t, 1>{3}));
}

TEST(CBCDArrivalChain, DelayedFluxRequiresMatchingAngleSetCount)
{
  EXPECT_THROW(CBCD_DelayedFlux({}, {nullptr}), std::invalid_argument);
}

} // namespace opensn::test
