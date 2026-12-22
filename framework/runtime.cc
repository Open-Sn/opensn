// SPDX-FileCopyrightText: 2024 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#include "framework/runtime.h"
#include "framework/logging/log.h"
#include "framework/math/math.h"
#include "framework/utils/memory.h"
#include "framework/utils/timer.h"
#include "caliper/cali.h"
#include "hdf5.h"
#include <charconv>
#include <chrono>
#include <cstdio>
#include <cstdlib>
#include <iostream>
#include <string_view>
#include <system_error>
#include <thread>

namespace opensn
{
namespace
{

unsigned int
ResolveOpenSnNumThreads()
{
  // OpenSn reads this once during runtime initialization before any internal
  // worker threads are created.
  return ParseOpenSnNumThreads(std::getenv("OPENSN_NUM_THREADS")); // NOLINT(concurrency-mt-unsafe)
}

} // namespace

// Global variables
mpi::Communicator mpi_comm;
bool use_caliper = false;
std::string cali_config("runtime-report(calc.inclusive=true),max_column_width=80");
cali::ConfigManager cali_mgr;
Timer program_timer;
std::filesystem::path input_path;
unsigned int opensn_num_threads = 1;

namespace
{

// Check for the necessary services to support Caliper memory usage stats
std::string
SanitizeMemHighwatermarkOption(const cali::ConfigManager& mgr, std::string config)
{
  static const std::string option = "mem.highwatermark";

  const auto pos = config.find(option);
  if (pos == std::string::npos)
    return config; // not requested

  if (mgr.check(config.c_str()).empty())
    return config; // requested and supported on this build

  auto begin = pos;
  auto end = pos + option.size();
  if (begin > 0 and config[begin - 1] == ',')
    --begin;
  else if (end < config.size() and config[end] == ',')
    ++end;
  config.erase(begin, end - begin);

  log.Log() << "Note: \"mem.highwatermark\" was requested in the Caliper config, but is "
               "not available in this build";

  return config;
}

} // namespace

unsigned int
ParseOpenSnNumThreads(const char* value)
{
  if (value == nullptr)
    return 1;

  const std::string_view text(value);
  unsigned int num_threads = 0;
  const auto [end, error] = std::from_chars(text.data(), text.data() + text.size(), num_threads);
  if (error != std::errc() or end != text.data() + text.size() or num_threads == 0)
    return 1;
  return num_threads;
}

int
Initialize()
{
  opensn_num_threads = ResolveOpenSnNumThreads();

  if (use_caliper)
  {
    cali_config = SanitizeMemHighwatermarkOption(cali_mgr, cali_config);
    cali_mgr.add(cali_config.c_str());
    cali_set_global_string_byname("opensn.version", GetVersionStr().c_str());
    cali_set_global_string_byname("opensn.input", input_path.c_str());
    cali_mgr.start();
  }

  CALI_MARK_PHASE_BEGIN(opensn::program.c_str());

  // Disable internal HDF error reporting
  H5Eset_auto2(H5E_DEFAULT, nullptr, nullptr);

  return 0;
}

void
Finalize()
{
  // Flush standard streams
  std::cout.flush();
  std::cerr.flush();
  std::clog.flush();

  opensn::mpi_comm.barrier();

  // This must be set after CALI_MARK_PHASE_END to avoid spurious output in
  // the Caliper report
  CALI_MARK_PHASE_END(opensn::program.c_str());

  if (use_caliper)
  {
    if (const auto peak_bytes = GetPeakMemoryUsageBytes())
      cali_set_global_uint_byname("opensn.memory.highwatermark_bytes", *peak_bytes);
    if (const auto peak_bytes = GetPeakDeviceMemoryUsageBytes())
      cali_set_global_uint_byname("opensn.memory.device.highwatermark_bytes", *peak_bytes);
  }
}

void
AbortRun(int exit_code) noexcept
{
  std::cout.flush();
  std::cerr.flush();
  std::clog.flush();
  std::fflush(nullptr);
  std::this_thread::sleep_for(std::chrono::seconds(1));
  mpi::Communicator().abort(exit_code);
}

} // namespace opensn
