// SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#include "scoped_xs_file.h"
#include "modules/linear_boltzmann_solvers/lbs_problem/device/carrier/material_source_plan.h"
#include "framework/materials/multi_group_xs/multi_group_xs.h"
#include "framework/runtime.h"
#include <gtest/gtest.h>
#include <chrono>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <limits>
#include <sstream>
#include <stdexcept>
#include <vector>

using namespace opensn;

namespace
{

std::shared_ptr<MultiGroupXS>
LoadXS(const std::string& text)
{
  const auto now = std::chrono::steady_clock::now().time_since_epoch().count();
  const auto path = std::filesystem::temp_directory_path() /
                    ("opensn_device_source_plan_r" + std::to_string(mpi_comm.rank()) + "_" +
                     std::to_string(now) + ".xs");
  const opensn::test::ScopedXSFile cleanup(path);
  {
    std::ofstream out(path);
    out << text;
  }
  return std::make_shared<MultiGroupXS>(MultiGroupXS::LoadFromOpenSn(path.string()));
}

constexpr double unit_roundoff = std::numeric_limits<double>::epsilon() / 2.0;

} // namespace

TEST(DeviceSourcePlanTest, RejectsMissingCrossSections)
{
  EXPECT_THROW(PackDeviceSourceTransferRows({nullptr}, 1, 1, {{0, 0}}, false), std::logic_error);
}

// Rows are packed with sorted columns, and the ranges split each row into the parts that the
// within-groupset and across-groupset terms read, with the diagonal entry marked.
TEST(DeviceSourcePlanTest, TransferRowRangesSplitAtGroupsetBounds)
{
  // Four groups in groupsets {0, 1} and {2, 3}. The entries of each row are given with
  // decreasing source group, so packing must sort them.
  std::ostringstream text;
  text << "NUM_GROUPS 4\nNUM_MOMENTS 1\nSIGMA_T_BEGIN\n0 1\n1 1\n2 1\n3 1\nSIGMA_T_END\n"
       << "TRANSFER_MOMENTS_BEGIN\n";
  for (int gp = 3; gp >= 0; --gp)
    for (int g = 0; g < 4; ++g)
      if (g != 0 or gp != 2) // Row 0 has no entry from group 2.
        text << "M_GFROM_GTO_VAL 0 " << gp << " " << g << " " << 1 + 4 * g + gp << "\n";
  text << "TRANSFER_MOMENTS_END\n";
  const auto xs = LoadXS(text.str());

  const auto rows = PackDeviceSourceTransferRows({xs.get()}, 1, 4, {{0, 1}, {2, 3}}, false);
  // Splitting into single groups exposes the missing 2 -> 0 edge. The adjoint reverses it.
  const std::vector<std::pair<unsigned int, unsigned int>> single{{0, 0}, {1, 1}, {2, 2}, {3, 3}};
  const auto forward = PackDeviceSourceTransferRows({xs.get()}, 1, 4, single, false);
  xs->SetAdjointMode(true);
  const auto reverse = PackDeviceSourceTransferRows({xs.get()}, 1, 4, single, true);
  ASSERT_EQ(forward.scatter_inputs.size(), 4U);
  ASSERT_EQ(reverse.scatter_inputs.size(), 4U);
  EXPECT_EQ(forward.scatter_inputs[0], (std::vector<std::size_t>{0, 1, 3}));
  EXPECT_EQ(reverse.scatter_inputs[2], (std::vector<std::size_t>{1, 2, 3}));
  ASSERT_EQ(rows.offsets.size(), 5U);
  ASSERT_EQ(rows.ranges.size(), 4U);
  for (unsigned int g = 0; g < 4; ++g)
  {
    const auto begin = rows.offsets[g];
    const auto end = rows.offsets[g + 1];
    for (auto e = begin; e + 1 < end; ++e)
      EXPECT_LT(rows.columns[e], rows.columns[e + 1]);
    for (auto e = begin; e < end; ++e)
      EXPECT_EQ(rows.values[e], 1.0 + 4.0 * g + rows.columns[e]);

    const auto& r = rows.ranges[g];
    const unsigned int first = g < 2 ? 0 : 2;
    const unsigned int last = g < 2 ? 1 : 3;
    for (unsigned int e = 0; e < end - begin; ++e)
    {
      const auto gp = rows.columns[begin + e];
      EXPECT_EQ(e >= r.within_begin and e < r.within_end, gp >= first and gp <= last);
      EXPECT_EQ(e >= r.diagonal_begin and e < r.diagonal_end, gp == g);
    }
  }
  // Row 0 has 3 entries: groups 0 and 1 within, group 3 across.
  EXPECT_EQ(rows.offsets[1], 3U);
  EXPECT_EQ(rows.within_entries[0], 4U); // Rows 0 and 1: 2 + 2.
  EXPECT_EQ(rows.across_entries[0], 3U); // Rows 0 and 1: 1 + 2.
  EXPECT_EQ(rows.within_entries[1], 4U);
  EXPECT_EQ(rows.across_entries[1], 4U);

  EXPECT_THROW(PackDeviceSourceTransferRows({xs.get()}, 1, 4, {{0, 1}, {3, 3}}, false),
               std::logic_error);
}

// Production matrices from chi and nu_sigma_f factor within the derived tolerance; a rank-two
// matrix, a perturbed entry, a missing entry, or a non-finite entry does not.
TEST(DeviceSourcePlanTest, ProductionFactorIsExactRankOne)
{
  const unsigned int groups = 4;
  const std::vector<double> chi{0.6, 0.3, 0.1, 0.0};
  const std::vector<double> nu_sigma_f{0.31, 0.47, 1.3, 2.9};
  std::vector<double> matrix(std::size_t{groups} * groups);
  for (unsigned int g = 0; g < groups; ++g)
    for (unsigned int gp = 0; gp < groups; ++gp)
      matrix[g * groups + gp] = 0.7 * (chi[g] * nu_sigma_f[gp]); // Two roundings, as with a scale.
  std::vector<double> a(groups), b(groups);
  ASSERT_TRUE(FactorProductionMatrix(matrix, groups, a, b));
  for (unsigned int g = 0; g < groups; ++g)
    for (unsigned int gp = 0; gp < groups; ++gp)
    {
      const auto entry = matrix[g * groups + gp];
      EXPECT_LE(std::abs(entry - a[g] * b[gp]), 16.0 * unit_roundoff * std::abs(entry));
      if (entry == 0.0)
      {
        EXPECT_EQ(a[g] * b[gp], 0.0);
      }
    }

  // A prompt part plus a delayed part with another spectrum has rank two.
  const std::vector<double> chi_delayed{0.1, 0.2, 0.3, 0.4};
  const std::vector<double> nu_delayed{0.01, 0.02, 0.01, 0.03};
  auto rank_two = matrix;
  for (unsigned int g = 0; g < groups; ++g)
    for (unsigned int gp = 0; gp < groups; ++gp)
      rank_two[g * groups + gp] += chi_delayed[g] * nu_delayed[gp];
  EXPECT_FALSE(FactorProductionMatrix(rank_two, groups, a, b));

  // The same delayed spectrum keeps rank one.
  auto same_spectrum = matrix;
  for (unsigned int g = 0; g < groups; ++g)
    for (unsigned int gp = 0; gp < groups; ++gp)
      same_spectrum[g * groups + gp] += chi[g] * nu_delayed[gp];
  EXPECT_TRUE(FactorProductionMatrix(same_spectrum, groups, a, b));

  // A relative change of 1e-12 is far above round-off and must be rejected.
  auto perturbed = matrix;
  perturbed[1 * groups + 2] *= 1.0 + 1.0e-12;
  EXPECT_FALSE(FactorProductionMatrix(perturbed, groups, a, b));
  // One unit in the last place of one entry is round-off.
  auto last_place = matrix;
  last_place[1 * groups + 2] = std::nextafter(last_place[1 * groups + 2], 10.0);
  EXPECT_TRUE(FactorProductionMatrix(last_place, groups, a, b));

  auto missing = matrix;
  missing[0 * groups + 1] = 0.0;
  EXPECT_FALSE(FactorProductionMatrix(missing, groups, a, b));
  auto not_finite = matrix;
  not_finite[5] = std::numeric_limits<double>::quiet_NaN();
  EXPECT_FALSE(FactorProductionMatrix(not_finite, groups, a, b));

  std::vector<double> zero(std::size_t{groups} * groups, 0.0);
  ASSERT_TRUE(FactorProductionMatrix(zero, groups, a, b));
  for (unsigned int g = 0; g < groups; ++g)
    EXPECT_EQ(a[g] * b[g], 0.0);

  std::vector<double> one{2.5}, a1(1), b1(1);
  ASSERT_TRUE(FactorProductionMatrix(one, 1, a1, b1));
  EXPECT_EQ(a1[0] * b1[0], 2.5);
}

TEST(DeviceSourcePlanTest, TileNodesFollowSharedMemoryAndWarp)
{
  // Arguments: shared bytes, doubles per node, warp, block.
  EXPECT_EQ(DeviceSourceTileNodes(32768, 8, 64, 256), 256U);  // 512 fit, capped by the block.
  EXPECT_EQ(DeviceSourceTileNodes(32768, 174, 64, 256), 16U); // 23 fit, below one warp.
  EXPECT_EQ(DeviceSourceTileNodes(49152, 174, 32, 256), 32U); // 35 fit, one warp of 32.
  EXPECT_EQ(DeviceSourceTileNodes(65536, 62, 32, 256), 128U); // 132 fit, four warps.
  EXPECT_EQ(DeviceSourceTileNodes(48, 2, 32, 256), 2U);       // 3 fit, a power of two.
  EXPECT_EQ(DeviceSourceTileNodes(16, 2, 32, 256), 0U);       // 1 fits, no sharing.
  EXPECT_THROW(DeviceSourceTileNodes(16, 0, 32, 256), std::logic_error);
}

TEST(DeviceSourcePlanTest, RoundedSubnormalProductionNeedsDenseRows)
{
  const double d = std::numeric_limits<double>::denorm_min();
  // Rounding 0.75*d to d conceals a 25% coefficient error. With flux [0, 4],
  // the represented dense row gives 4*d, while the factors would give 3*d.
  const double matrix[] = {1.0, 0.75, d, d};
  double spectrum[2], weights[2];
  EXPECT_FALSE(FactorProductionMatrix(matrix, 2, spectrum, weights));

  // The corresponding rank-one matrix at normal scale still takes the factored path.
  const double normal[] = {1.0, 0.75, 0.5, 0.375};
  EXPECT_TRUE(FactorProductionMatrix(normal, 2, spectrum, weights));
}
