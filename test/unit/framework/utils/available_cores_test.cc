// SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#include "framework/utils/utils.h"
#include "test/unit/common/single_cpu_affinity.h"
#include <gtest/gtest.h>

using namespace opensn;

#ifdef __linux__

TEST(GetNumAvailableCores, FollowsTheAffinityOfTheThread)
{
  const auto before = GetNumAvailableCores();
  ASSERT_TRUE(before.has_value());
  EXPECT_GE(before.value_or(0), 1U);
  {
    const SingleCPUAffinity affinity;
    if (not affinity.IsActive())
      GTEST_SKIP() << "The CPU affinity of this thread cannot be changed.";
    EXPECT_EQ(GetNumAvailableCores(), 1U);
  }
  EXPECT_EQ(GetNumAvailableCores(), before);
}

#else

TEST(GetNumAvailableCores, HasNoValueOutsideLinux)
{
  EXPECT_FALSE(GetNumAvailableCores().has_value());
}

#endif
