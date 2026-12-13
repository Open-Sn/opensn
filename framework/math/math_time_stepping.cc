// SPDX-FileCopyrightText: 2024 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#include "framework/math/math_time_stepping.h"
#include "framework/utils/error.h"
#include <algorithm>
#include <cmath>
#include <stdexcept>

namespace opensn
{

#pragma GCC diagnostic push
#pragma GCC diagnostic error "-Wswitch-enum"

std::string
SteppingMethodStringName(SteppingMethod method)
{
  switch (method)
  {
    case SteppingMethod::NONE:
      return "none";
    case SteppingMethod::EXPLICIT_EULER:
      return "explicit_euler";
    case SteppingMethod::IMPLICIT_EULER:
      return "implicit_euler";
    case SteppingMethod::CRANK_NICOLSON:
      return "crank_nicholson";
    case SteppingMethod::THETA_SCHEME:
      return "theta_scheme";
    default:
      OpenSnInternalError("Unknown time-stepping method " +
                          std::to_string(static_cast<int>(method)) + ".");
  }
}
#pragma GCC diagnostic pop

bool
IsTimeInWindow(const double time, const double start_time, const double end_time)
{
  constexpr double rel_tol = 1.0e-12;
  const auto tol = [time](const double bound)
  {
    const double scale =
      std::isfinite(bound) ? std::max(std::abs(time), std::abs(bound)) : std::abs(time);
    return rel_tol * scale;
  };
  return time >= start_time - tol(start_time) and time <= end_time + tol(end_time);
}

BDF2StepCoefficients
ComputeBDF2StepCoefficients(const double dt, const double dt_prev)
{
  OpenSnInvalidArgumentIf(
    not(dt > 0.0) or not(dt_prev >= 0.0) or not std::isfinite(dt) or not std::isfinite(dt_prev),
    "BDF2 time step: dt (" + ValueStr(dt) + ") must be positive and finite, and the previous dt (" +
      ValueStr(dt_prev) + ") must be non-negative and finite.");
  const double omega = dt_prev > 0.0 ? dt / dt_prev : 0.0;
  const double denominator = 1.0 + 2.0 * omega;
  return {(1.0 + omega) / denominator, omega * omega / denominator};
}

} // namespace opensn
