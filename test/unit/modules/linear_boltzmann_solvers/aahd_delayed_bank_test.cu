// SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep/fluds/aahd_fluds.h"
#include "modules/linear_boltzmann_solvers/lbs_problem/lbs_problem.h"
#include "framework/gpu/device_binding.h"
#include "gtest/gtest.h"
#include <algorithm>
#include <array>
#include <span>

namespace opensn::test
{

// A sweep can write a delayed local face before it reads it. The read must give the value of the
// previous sweep.
TEST(AAHDDelayedLocalBank, NewValuesDoNotReplaceOldValues)
{
  if (GetVisibleGPUIDs().empty())
    GTEST_SKIP() << "This test requires a GPU.";

  const std::array<double, 4> old_values{3.0, 4.0, 5.0, 6.0};
  const std::array<double, 4> new_values{11.0, 12.0, 13.0, 14.0};

  AAHD_DelayedLocalBank bank(2, 2);
  std::span<double> new_view;
  std::span<double> old_view;
  bank.UpdateViews(new_view, old_view);
  ASSERT_EQ(old_view.size(), old_values.size());
  std::ranges::copy(old_values, old_view.begin());
  if (not LBSProblem::HasIntegratedMemory())
  {
    crb::Stream stream = crb::Stream::get_null_stream();
    bank.UploadOldToDevice(stream);
    stream.synchronize();
  }

  // Write the new values as the sweep does, then read the old values as it does.
  crb::copy(bank.device_storage.get(), new_values);
  std::array<double, 4> read{};
  crb::copy(read, bank.GetOldDeviceStorage());
  EXPECT_EQ(read, old_values);
  crb::copy(read, bank.device_storage.get());
  EXPECT_EQ(read, new_values);
}

} // namespace opensn::test
