// SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/iterative_methods/anderson_mixer.h"
#include "framework/runtime.h"
#include <gtest/gtest.h>
#include <cmath>
#include <vector>

using namespace opensn;

namespace
{

// Linear fixed-point map G(x) = M x + (1 - M) 1 with a diagonal M, so that the fixed point is the
// vector of ones on every rank. Each rank holds the same three entries.
const std::vector<double> kEigenvalues = {0.99, 0.5, -0.3};

std::vector<double>
Apply(const std::vector<double>& x)
{
  std::vector<double> g(x.size());
  for (std::size_t i = 0; i < x.size(); ++i)
    g[i] = kEigenvalues[i] * x[i] + (1.0 - kEigenvalues[i]);
  return g;
}

double
GlobalError(const std::vector<double>& x)
{
  double local = 0.0;
  for (const double value : x)
    local = std::max(local, std::fabs(value - 1.0));
  double global = 0.0;
  mpi_comm.all_reduce(local, global, mpi::op::max<double>());
  return global;
}

} // namespace

TEST(AndersonMixerTest, SolvesLinearMapInFewIterations)
{
  // Plain iteration reduces the error by only 0.99 per step. A type II Anderson iteration with
  // depth at least the number of distinct eigenvalues reaches the fixed point after a few steps.
  AndersonMixer mixer(3);
  std::vector<double> x = {0.0, 3.0, -2.0};
  for (int k = 0; k < 6; ++k)
    x = mixer.Mix(x, Apply(x));
  EXPECT_LT(GlobalError(x), 1.0e-9);

  std::vector<double> plain = {0.0, 3.0, -2.0};
  for (int k = 0; k < 6; ++k)
    plain = Apply(plain);
  EXPECT_GT(GlobalError(plain), 0.9);
}

TEST(AndersonMixerTest, DepthOneRemovesSingleSlowMode)
{
  // Only the slow eigenvalue 0.99 is excited, so one difference determines the fixed point.
  AndersonMixer mixer(1);
  std::vector<double> x = {0.0, 1.0, 1.0};
  for (int k = 0; k < 3; ++k)
    x = mixer.Mix(x, Apply(x));
  // The regularization of the normal equations (1e-12 relative) limits the accuracy.
  EXPECT_LT(GlobalError(x), 1.0e-10);
  EXPECT_EQ(mixer.LastDepth(), 1U);
}

TEST(AndersonMixerTest, FirstCallAndStationaryStateReturnImage)
{
  AndersonMixer mixer(2);
  const std::vector<double> x = {1.0, 1.0, 1.0};
  // Without history the image is returned unchanged.
  EXPECT_EQ(mixer.Mix(x, x), x);
  EXPECT_EQ(mixer.LastDepth(), 0U);
  // A zero residual difference makes the least-squares problem singular, so the mixer discards its
  // history and returns the image.
  EXPECT_EQ(mixer.Mix(x, x), x);
  EXPECT_EQ(mixer.LastDepth(), 0U);
}

TEST(AndersonMixerTest, RankDistinctStatesUseGlobalLeastSquares)
{
  // Each rank holds one entry, with a different state on rank 0 than on the other P - 1 ranks.
  // With x = 0 in both calls, f = g and dF = dG = d, where d = g1 - g0 is -1 on rank 0 and +1
  // elsewhere. The global least-squares coefficient is gamma = sum(d g1) / sum(d d)
  // = (-1 + 3 (P - 1)) / P = (3 P - 4) / P, so the next iterate g1 - gamma d is 4 (P - 1) / P on
  // rank 0 and 4 / P elsewhere. A rank-local solve gives gamma = -1 on rank 0 and 3 elsewhere,
  // hence 0 on every rank, which differs from the global result for P >= 2.
  const auto num_ranks = static_cast<double>(mpi_comm.size());
  const bool first = mpi_comm.rank() == 0;
  AndersonMixer mixer(1);
  const std::vector<double> zero = {0.0};
  const std::vector<double> g0 = {2.0};
  const std::vector<double> g1 = {first ? 1.0 : 3.0};
  EXPECT_EQ(mixer.Mix(zero, g0), g0);
  // The residual norm sqrt(9 P - 8) is below twice the first one, 2 sqrt(P), so the mixer keeps
  // its history.
  const auto next = mixer.Mix(zero, g1);
  ASSERT_EQ(next.size(), 1U);
  EXPECT_EQ(mixer.LastDepth(), 1U);
  // The values are O(1) and pass through a few roundings.
  const double tolerance = 1.0e-13;
  EXPECT_NEAR(mixer.LastResidualNorm(), std::sqrt(9.0 * num_ranks - 8.0), tolerance);
  EXPECT_NEAR(mixer.LastGammaNorm(), std::fabs(3.0 * num_ranks - 4.0) / num_ranks, tolerance);
  const double expected = first ? 4.0 * (num_ranks - 1.0) / num_ranks : 4.0 / num_ranks;
  EXPECT_NEAR(next[0], expected, tolerance);
}

TEST(AndersonMixerTest, RankWithEmptyStateJoinsReductions)
{
  // With more than one rank, the last rank holds no entries. It must still enter every reduction,
  // and the other ranks must reach the fixed point as in SolvesLinearMapInFewIterations.
  const bool empty = mpi_comm.size() > 1 and mpi_comm.rank() == mpi_comm.size() - 1;
  AndersonMixer mixer(3);
  std::vector<double> x = empty ? std::vector<double>{} : std::vector<double>{0.0, 3.0, -2.0};
  for (int k = 0; k < 6; ++k)
    x = mixer.Mix(x, Apply(x));
  EXPECT_EQ(x.size(), empty ? 0U : 3U);
  EXPECT_LT(GlobalError(x), 1.0e-9);
}
