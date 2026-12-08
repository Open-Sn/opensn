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

// Each conditional macro below is one statement: a do-while loop that runs once, which the
// semicolon of the caller ends. Thus an else after a call cannot bind to an if in the macro, and a
// compiler gives no dangling-else warning when the call is the body of an if. The form "if (not(c))
// {} else throw" is also one statement, but clang warns about a dangling else in that case. The
// message is evaluated only when the condition is true.
#define OpenSnInvalidArgumentIf(condition, message)                                                \
  do /* NOLINT(cppcoreguidelines-avoid-do-while) */                                                \
  {                                                                                                \
    if (condition)                                                                                 \
      throw std::invalid_argument(std::string(__PRETTY_FUNCTION__) + ": " + (message));            \
  } while (false)

#define OpenSnInvalidArgument(message)                                                             \
  throw std::invalid_argument(std::string(__PRETTY_FUNCTION__) + ": " + (message))

#define OpenSnLogicalErrorIf(condition, message)                                                   \
  do /* NOLINT(cppcoreguidelines-avoid-do-while) */                                                \
  {                                                                                                \
    if (condition)                                                                                 \
      throw std::logic_error(std::string(__PRETTY_FUNCTION__) + ": " + (message));                 \
  } while (false)

#define OpenSnLogicalError(message)                                                                \
  throw std::logic_error(std::string(__PRETTY_FUNCTION__) + ": " + (message))

#define OpenSnMPICall(expr) ::opensn::CheckMPICall((expr), #expr, __FILE__, __LINE__)
#define OpenSnPETScCall(expr) ::opensn::CheckPETScCall((expr), #expr, __FILE__, __LINE__)
