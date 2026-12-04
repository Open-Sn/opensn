// SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#include "framework/utils/timer.h"
#include <gtest/gtest.h>

using namespace opensn;

TEST(TimerTest, FormatTimeSplitsHoursMinutesSeconds)
{
  EXPECT_EQ(Timer::FormatTime(0.0), "00:00:00.0");
  EXPECT_EQ(Timer::FormatTime(59900.0), "00:00:59.9");
  EXPECT_EQ(Timer::FormatTime(3723400.0), "01:02:03.4");
}

TEST(TimerTest, FormatTimeRoundsToTenths)
{
  EXPECT_EQ(Timer::FormatTime(49.0), "00:00:00.0");
  EXPECT_EQ(Timer::FormatTime(51.0), "00:00:00.1");
  EXPECT_EQ(Timer::FormatTime(59949.0), "00:00:59.9");
}

TEST(TimerTest, FormatTimeCarriesRoundedSeconds)
{
  EXPECT_EQ(Timer::FormatTime(59960.0), "00:01:00.0");
  EXPECT_EQ(Timer::FormatTime(119999.0), "00:02:00.0");
  EXPECT_EQ(Timer::FormatTime(3599960.0), "01:00:00.0");
}

TEST(TimerTest, FormatTimeWidensHours)
{
  EXPECT_EQ(Timer::FormatTime(360000000.0), "100:00:00.0");
}
