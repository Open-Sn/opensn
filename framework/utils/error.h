// SPDX-FileCopyrightText: 2024 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#pragma once

#include <string>
#include <stdexcept>

namespace opensn
{
[[noreturn]] void ThrowMPIError(int ierr, const char* expr, const char* file, int line);
[[noreturn]] void ThrowPETScError(int ierr, const char* expr, const char* file, int line);

inline void
CheckMPICall(int ierr, const char* expr, const char* file, int line)
{
  const bool failed =
#if defined(__GNUC__) || defined(__clang__)
    __builtin_expect(ierr != 0, 0);
#else
    ierr != 0;
#endif
  if (failed)
    ThrowMPIError(ierr, expr, file, line);
}

inline void
CheckPETScCall(int ierr, const char* expr, const char* file, int line)
{
  const bool failed =
#if defined(__GNUC__) || defined(__clang__)
    __builtin_expect(ierr != 0, 0);
#else
    ierr != 0;
#endif
  if (failed)
    ThrowPETScError(ierr, expr, file, line);
}
} // namespace opensn

// Error messages describe the error in the terms of the input, so they do not name the C++ function
// that detected it.
// A conditional macro evaluates its message only on failure and acts as one statement.
#define OpenSnInvalidArgumentIf(condition, message)                                                \
  do /* NOLINT(cppcoreguidelines-avoid-do-while) */                                                \
  {                                                                                                \
    if (condition)                                                                                 \
      throw std::invalid_argument(std::string(message));                                           \
  } while (false)

#define OpenSnInvalidArgument(message) throw std::invalid_argument(std::string(message))

#define OpenSnLogicalErrorIf(condition, message)                                                   \
  do /* NOLINT(cppcoreguidelines-avoid-do-while) */                                                \
  {                                                                                                \
    if (condition)                                                                                 \
      throw std::logic_error(std::string(message));                                                \
  } while (false)

#define OpenSnLogicalError(message) throw std::logic_error(std::string(message))

#define OpenSnMPICall(expr) ::opensn::CheckMPICall((expr), #expr, __FILE__, __LINE__)
#define OpenSnPETScCall(expr) ::opensn::CheckPETScCall((expr), #expr, __FILE__, __LINE__)
