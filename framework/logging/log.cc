// SPDX-FileCopyrightText: 2024 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#include "framework/logging/log.h"
#include "framework/logging/stringstream_color.h"
#include "framework/utils/timer.h"
#include "framework/runtime.h"
#include <sstream>

namespace opensn
{

Logger& log = Logger::GetInstance();

LogStream
Logger::Log(LOG_LVL level)
{
  int rank = opensn::mpi_comm.rank();
  LogStream::Header header;
  std::ostream* stream = nullptr;
  bool use_dummy = false;
  bool use_color = false;
  auto color = [this](StringStreamColorCode code)
  { return color_enabled_ ? StringStreamColor(code) : std::string{}; };
  auto set_header = [&](std::string label = "", std::string color_code = std::string{})
  {
    header = {"", std::move(label), std::move(color_code)};
    use_color = color_enabled_ and not header.color.empty();
  };

  switch (level)
  {
    case LOG_0:
    case LOG_0VERBOSE_0:
    {
      if (rank == 0)
      {
        set_header();
        stream = &std::cout;
      }
      else
        use_dummy = true;
      break;
    }
    case LOG_0WARNING:
    {
      if (rank == 0)
      {
        set_header("*** WARNING ***  ", color(FG_YELLOW));
        stream = &std::cout;
      }
      else
        use_dummy = true;
      break;
    }
    case LOG_0ERROR:
    {
      if (rank == 0)
      {
        set_header("**** ERROR ****  ", color(FG_RED));
        stream = &std::cerr;
      }
      else
        use_dummy = true;
      break;
    }
    case LOG_0VERBOSE_1:
    {
      if (rank == 0 and verbosity_ >= 1)
      {
        set_header("", color(FG_CYAN));
        stream = &std::cout;
      }
      else
        use_dummy = true;
      break;
    }
    case LOG_0VERBOSE_2:
    {
      if (rank == 0 and verbosity_ >= 2)
      {
        set_header("", color(FG_MAGENTA));
        stream = &std::cout;
      }
      else
        use_dummy = true;
      break;
    }
    case LOG_ALL:
    case LOG_ALLVERBOSE_0:
    {
      set_header();
      stream = &std::cout;
      break;
    }
    case LOG_ALLWARNING:
    {
      set_header("*** WARNING ***  ", color(FG_YELLOW));
      stream = &std::cout;
      break;
    }
    case LOG_ALLERROR:
    {
      set_header("**** ERROR ****  ", color(FG_RED));
      stream = &std::cerr;
      break;
    }
    case LOG_ALLVERBOSE_1:
    {
      if (verbosity_ >= 1)
      {
        set_header("", color(FG_CYAN));
        stream = &std::cout;
      }
      else
        use_dummy = true;
      break;
    }
    case LOG_ALLVERBOSE_2:
    {
      if (verbosity_ >= 2)
      {
        set_header("", color(FG_MAGENTA));
        stream = &std::cout;
      }
      else
        use_dummy = true;
      break;
    }
    default:
      use_dummy = true;
      break;
  }

  if (use_dummy)
    return {&dummy_stream_, " ", true};

  // Every line starts with the rank and the elapsed program time. The time is formatted only for
  // a message that is printed.
  header.prefix = "[" + std::to_string(rank) + "]  " + program_timer.GetTimeString() + "  ";
  return {stream, header, false, use_color};
}

} // namespace opensn
