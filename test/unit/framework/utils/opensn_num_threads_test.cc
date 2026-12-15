// SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#include "framework/runtime.h"
#include <gtest/gtest.h>
#include <limits>
#include <string>

using namespace opensn;

TEST(ParseOpenSnNumThreads, AcceptsPositiveIntegers)
{
  EXPECT_EQ(ParseOpenSnNumThreads("1"), 1U);
  EXPECT_EQ(ParseOpenSnNumThreads("8"), 8U);
  EXPECT_EQ(ParseOpenSnNumThreads("016"), 16U);

  const auto max_value = std::numeric_limits<unsigned int>::max();
  EXPECT_EQ(ParseOpenSnNumThreads(std::to_string(max_value).c_str()), max_value);
}

TEST(ParseOpenSnNumThreads, UnsetGivesOneThread)
{
  EXPECT_EQ(ParseOpenSnNumThreads(nullptr), 1U);
}

TEST(ParseOpenSnNumThreads, InvalidValuesGiveOneThread)
{
  for (const char* value :
       {"", "0", "00", "-1", "-8", "+8", " 8", "8 ", "8abc", "abc", "8.5", "0x8"})
    EXPECT_EQ(ParseOpenSnNumThreads(value), 1U) << "value: \"" << value << "\"";

  const auto too_large = std::to_string(
    static_cast<unsigned long long>(std::numeric_limits<unsigned int>::max()) + 1ULL);
  EXPECT_EQ(ParseOpenSnNumThreads(too_large.c_str()), 1U);
}
