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
