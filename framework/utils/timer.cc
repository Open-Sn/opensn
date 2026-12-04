// SPDX-FileCopyrightText: 2024 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#include "framework/utils/timer.h"
#include <cmath>
#include <ctime>
#include <iomanip>
#include <sstream>
#include <thread>

namespace opensn
{

Timer::Timer() noexcept
{
  start_time_ = std::chrono::steady_clock::now();
}

void
Timer::Reset()
{
  start_time_ = std::chrono::steady_clock::now();
}

double
Timer::GetTime() const
{
  using namespace std::chrono;

  steady_clock::time_point newTime = std::chrono::steady_clock::now();
  auto time_span = duration_cast<duration<double>>(newTime - start_time_);

  return time_span.count() * 1000.0;
}

std::string
Timer::GetTimeString() const
{
  return FormatTime(GetTime());
}

std::string
Timer::FormatTime(double milliseconds)
{
  // Round the total before splitting it, so that 59.96 s carries into the minutes.
  const long long tenths = std::llround(milliseconds / 100.0);
  const long long hours = tenths / 36000;
  const long long minutes = tenths / 600 % 60;
  const long long seconds = tenths / 10 % 60;

  std::ostringstream oss;
  oss << std::setfill('0') << std::setw(2) << hours << ':' << std::setw(2) << minutes << ':'
      << std::setw(2) << seconds << '.' << tenths % 10;

  return oss.str();
}

std::string
Timer::GetLocalDateTimeString()
{
  using namespace std::chrono;
  std::time_t now = system_clock::to_time_t(system_clock::now());

  char s[30];
  size_t end = std::strftime(s, 30, "%Y-%m-%d %H:%M:%S", std::localtime(&now)); // NOLINT
  s[29] = '\0';
  if (end < 30)
    s[end] = '\0';
  return s;
}

void
Sleep(std::chrono::duration<double> time)
{
  std::this_thread::sleep_for(time);
}

} // namespace opensn
