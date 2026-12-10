// SPDX-FileCopyrightText: 2024 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#pragma once

#include <format>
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
/// Formats a value for an error message, numbers in their shortest exact form, such as "0.1".
template <typename T>
std::string
ValueStr(const T& value)
{
  return std::format("{}", value);
}
} // namespace opensn

// Errors are raised with these macros. A message states the problem in the terms of the input, as
// "<context>: <problem>." (see "Errors" in doc/source/devguide/coding_standard.rst).

// Input that is not valid. Python raises ValueError.
#define OpenSnInvalidArgumentIf(condition, message)                                                \
  if (condition)                                                                                   \
  throw std::invalid_argument(std::string(message))

#define OpenSnInvalidArgument(message) throw std::invalid_argument(std::string(message))

// A call or state that is not valid. Python raises RuntimeError.
#define OpenSnLogicalErrorIf(condition, message)                                                   \
  if (condition)                                                                                   \
  throw std::logic_error(std::string(message))

#define OpenSnLogicalError(message) throw std::logic_error(std::string(message))

// A failure while doing work, such as I/O or an external library. Python raises RuntimeError.
#define OpenSnRuntimeErrorIf(condition, message)                                                   \
  if (condition)                                                                                   \
  throw std::runtime_error(std::string(message))

#define OpenSnRuntimeError(message) throw std::runtime_error(std::string(message))

// An index outside the valid range. Python raises IndexError.
#define OpenSnOutOfRangeIf(condition, message)                                                     \
  if (condition)                                                                                   \
  throw std::out_of_range(std::string(message))

#define OpenSnOutOfRange(message) throw std::out_of_range(std::string(message))

// A broken internal invariant that no input should cause, which is a bug in OpenSn. The message is
// prefixed with "Internal error: ". Python raises RuntimeError.
#define OpenSnInternalErrorIf(condition, message)                                                  \
  if (condition)                                                                                   \
  throw std::logic_error("Internal error: " + std::string(message))

#define OpenSnInternalError(message)                                                               \
  throw std::logic_error("Internal error: " + std::string(message))

#define OpenSnMPICall(expr) ::opensn::CheckMPICall((expr), #expr, __FILE__, __LINE__)
#define OpenSnPETScCall(expr) ::opensn::CheckPETScCall((expr), #expr, __FILE__, __LINE__)
