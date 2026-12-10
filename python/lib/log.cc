// SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#include "python/lib/py_wrappers.h"
#include "framework/logging/log.h"
#include <stdexcept>
#include <string>

namespace opensn
{

// Wrap the logging functions
void
WrapLog(py::module& module)
{
  // clang-format off
  module.def(
    "Log",
    [](const std::string& message, unsigned int verbosity, bool all_ranks)
    {
      OpenSnInvalidArgumentIf(verbosity > 2,
                              "Log: verbosity (" + std::to_string(verbosity) +
                                ") must be 0, 1, or 2.");
      static constexpr Logger::LOG_LVL root_levels[] = {
        Logger::LOG_0VERBOSE_0, Logger::LOG_0VERBOSE_1, Logger::LOG_0VERBOSE_2};
      static constexpr Logger::LOG_LVL all_levels[] = {
        Logger::LOG_ALLVERBOSE_0, Logger::LOG_ALLVERBOSE_1, Logger::LOG_ALLVERBOSE_2};
      log.Log(all_ranks ? all_levels[verbosity] : root_levels[verbosity]) << message;
    },
    R"(
    Write a message to the OpenSn log.

    Each line of the message starts with the rank and the elapsed program time, as in
    ``[0]  00:00:01.3  message``. A message is printed only when the verbosity level, set with
    ``-v`` on the console command line or with :func:`pyopensn.context.SetVerbosityLevel`, is at
    least ``verbosity``. This call is not collective.

    A single-sentence message does not end with a period. A message with more than one sentence
    ends every sentence, including the last, with a period.

    Parameters
    ----------
    message: str
        The message. Each line of a message that contains newlines is prefixed.
    verbosity: int, default=0
        The verbosity level, 0, 1, or 2, at which the message is printed.
    all_ranks: bool, default=False
        If True, every rank that calls this function prints the message. Otherwise, only rank 0
        prints it.

    Raises
    ------
    ValueError
        If ``verbosity`` is greater than 2.
    )",
    py::arg("message"),
    py::arg("verbosity") = 0,
    py::arg("all_ranks") = false
  );
  module.def(
    "LogWarning",
    [](const std::string& message, bool all_ranks)
    {
      log.Log(all_ranks ? Logger::LOG_ALLWARNING : Logger::LOG_0WARNING) << message;
    },
    R"(
    Write a warning to the OpenSn log.

    The message is printed after the rank, the elapsed program time, and a warning label. This call
    is not collective.

    Parameters
    ----------
    message: str
        The warning.
    all_ranks: bool, default=False
        If True, every rank that calls this function prints the warning. Otherwise, only rank 0
        prints it.
    )",
    py::arg("message"),
    py::arg("all_ranks") = false
  );
  module.def(
    "LogError",
    [](const std::string& message, bool all_ranks)
    {
      log.Log(all_ranks ? Logger::LOG_ALLERROR : Logger::LOG_0ERROR) << message;
    },
    R"(
    Write an error message to the OpenSn log on standard error.

    The message is printed after the rank, the elapsed program time, and an error label. This call
    only prints the message. It does not raise an exception or stop the run. This call is not
    collective.

    Parameters
    ----------
    message: str
        The error message.
    all_ranks: bool, default=False
        If True, every rank that calls this function prints the message. Otherwise, only rank 0
        prints it.
    )",
    py::arg("message"),
    py::arg("all_ranks") = false
  );
  // clang-format on
}

} // namespace opensn
