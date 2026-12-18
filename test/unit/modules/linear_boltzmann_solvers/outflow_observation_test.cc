// SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#include "modules/linear_boltzmann_solvers/lbs_problem/outflow/outflow_bank.h"
#include "test/unit/common/mesh_builders.h"
#include <gtest/gtest.h>
#include <utility>

namespace opensn
{
TEST(OutflowObservation, CachedViewsObserveReadsAndWritesAcrossBankMove)
{
  const auto mesh = BuildLineMesh(1.0, 4, 0.0);
  OutflowBank original(*mesh, 3, true);
  auto views = original.GetCellOutflowViews();
  ASSERT_FALSE(views.empty());
  views.front().SetHostAccessCallback(original.GetHostAccessCallback().get());
  const auto& cached = views.front();
  auto moved = std::move(original);
  auto& data = moved.GetOutflowData();
  const auto offset = moved.GetOffset(0, 0);
  bool pending = true;
  unsigned int observations = 0;
  bool last_access_writable = false;
  auto token = moved.GetHostAccessCallback();
  *token = [&](OutflowHostAccess access)
  {
    last_access_writable = access != OutflowHostAccess::READ;
    if (pending and access == OutflowHostAccess::OVERWRITE)
      pending = false;
    if (pending)
    {
      data[offset + 1] = 7.0;
      pending = false;
      ++observations;
    }
  };
  EXPECT_EQ(cached.Get(0, 1), 7.0);
  EXPECT_FALSE(last_access_writable);
  EXPECT_EQ(observations, 1);
  auto writable = cached;
  writable.Add(0, 1, 2.0);
  EXPECT_TRUE(last_access_writable);
  EXPECT_EQ(writable.Get(0, 1), 9.0);
  pending = true;
  writable.Zero(0, 1);
  EXPECT_EQ(writable.Get(0, 1), 0.0);
  EXPECT_EQ(observations, 2);
  pending = true;
  EXPECT_EQ(moved.GetOutflowData()[offset + 1], 7.0);
  EXPECT_TRUE(last_access_writable);
  EXPECT_EQ(observations, 3);
  pending = true;
  writable.Scale(0, 1, 2.0);
  EXPECT_TRUE(last_access_writable);
  EXPECT_EQ(observations, 4);
  EXPECT_EQ(writable.Get(0, 1), 14.0);
  pending = true;
  const std::vector<double> snapshot(moved.GetSize(), 3.0);
  moved.OverwriteOutflowData(snapshot);
  EXPECT_FALSE(pending);
  EXPECT_EQ(observations, 4);
  EXPECT_EQ(writable.Get(0, 1), 3.0);
  *token = {};
  EXPECT_NO_THROW(writable.Add(0, 1, 1.0));
  EXPECT_EQ(writable.Get(0, 1), 4.0);
}

TEST(OutflowObservation, RetiredLayoutTokenDoesNotAddressReplacement)
{
  const auto mesh = BuildLineMesh(1.0, 4, 0.0);
  OutflowBank bank(*mesh, 3, true);
  auto old_token = bank.GetHostAccessCallback();
  *old_token = [](OutflowHostAccess) { FAIL() << "A retired callback must not run"; };
  bank = OutflowBank(*mesh, 2, false);
  EXPECT_NE(old_token, bank.GetHostAccessCallback());
  *old_token = {};
  unsigned int observations = 0;
  *bank.GetHostAccessCallback() = [&](OutflowHostAccess) { ++observations; };
  EXPECT_NO_THROW(bank.GetOutflowData());
  EXPECT_EQ(observations, 1);
}
} // namespace opensn
