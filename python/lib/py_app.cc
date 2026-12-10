// SPDX-FileCopyrightText: 2025 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#include "python/lib/py_app.h"
#include "python/lib/console.h"
#include "python/lib/startup.h"
#include "framework/logging/log.h"
#include "framework/utils/utils.h"
#include "framework/utils/memory.h"
#include "framework/utils/timer.h"
#include "framework/runtime.h"
#include "cxxopts/cxxopts.h"
#include <filesystem>
#include <sstream>
#include <string>
#include <system_error>

using namespace opensn;

namespace opensnpy
{

PyApp::PyApp(const mpi::Communicator& comm)
{
  opensn::mpi_comm = comm;

  console.DefineLegacyNames();
}

int
PyApp::Run(int argc, char** argv)
{
  opensn::log.Log() << no_prefix << opensn::program << " version " << GetVersionStr() << "\n"
                    << Timer::GetLocalDateTimeString() << " Running " << opensn::program << " with "
                    << opensn::mpi_comm.size() << " processes\n"
                    << "MPI library: " << OpenSnMPILibrary() << "\n"
                    << opensn::program << " number of arguments supplied: " << argc - 1 << "\n\n";

  // Every rank parses the same arguments, so every rank gets the same result.
  const auto arguments = ProcessArguments(argc, argv);
  if (arguments == ArgumentResult::HELP)
    return EXIT_SUCCESS;
  if (arguments == ArgumentResult::ERROR)
    return EXIT_FAILURE;

  // The ranks may not see the same files, for example on node-local storage. They count the ranks
  // that cannot find the input, so that every rank stops if one cannot run it, and rank 0 reports
  // it once. The error_code overload returns false for a path that cannot be inspected, such as a
  // symbolic link loop, instead of throwing on this rank alone.
  std::error_code inspect_error;
  const bool input_found = std::filesystem::is_regular_file(input_path, inspect_error);
  int num_ranks_missing_input = 0;
  opensn::mpi_comm.all_reduce(input_found ? 0 : 1, num_ranks_missing_input, mpi::op::sum<int>());
  if (num_ranks_missing_input > 0)
  {
    if (num_ranks_missing_input == opensn::mpi_comm.size())
      opensn::log.Log0Error() << no_prefix << "Invalid input file: " << input_path.string();
    else
      opensn::log.Log0Error() << no_prefix << "Invalid input file on " << num_ranks_missing_input
                              << " of " << opensn::mpi_comm.size()
                              << " ranks: " << input_path.string();
    return EXIT_FAILURE;
  }

  opensn::Initialize();
  console.InitConsole();
  console.ExecuteFile(opensn::input_path.string());
  opensn::Finalize();

  cali_mgr.flush();
  if (opensn::use_caliper)
    opensn::log.Log() << no_prefix << "\n";

  std::ostringstream summary;
  summary << "\n";
  if (const auto total_peak_bytes = GetTotalPeakMemoryUsageBytes())
    summary << "Total peak host memory usage: " << static_cast<double>(*total_peak_bytes) / 1.0e9
            << " GB\n";
  // terminal-output-ok: the end-of-run summary prints the run time without the log prefix.
  summary << "Elapsed execution time: " << program_timer.GetTimeString() << "\n"
          << Timer::GetLocalDateTimeString() << " " << opensn::program << " finished execution";
  opensn::log.Log() << no_prefix << summary.str();

  return EXIT_SUCCESS;
}

PyApp::ArgumentResult
PyApp::ProcessArguments(int argc, char** argv)
{
  cxxopts::Options options(LowerCase(opensn::program), "");

  try
  {
    /* clang-format off */
    options.add_options("User")
    ("h,help",                      "Help message")
    ("c,suppress-color",            "Suppress color output")
    ("v,verbose",                   "Verbosity level (0 to 3). Default is 0.", cxxopts::value<unsigned int>())
    ("caliper",                     "Enable Caliper reporting",
      cxxopts::value<std::string>()->implicit_value("runtime-report(calc.inclusive=true),max_column_width=80"))
    ("i,input",                     "Input file", cxxopts::value<std::string>())
    ("p,py",                        "Python expression", cxxopts::value<std::string>());
    /* clang-format on */

    auto result = options.parse(argc, argv);

    if (result.count("help"))
    {
      opensn::log.Log() << no_prefix << no_wrap << options.help({"User"});
      return ArgumentResult::HELP;
    }

    OpenSnInvalidArgumentIf(not result.unmatched().empty(),
                            "Unexpected argument \"" + result.unmatched().front() +
                              "\". Use -p or --py for Python expressions.");

    if (result.count("verbose"))
    {
      auto verbosity = result["verbose"].as<unsigned int>();
      opensn::log.SetVerbosity(verbosity);
    }

    if (result.count("suppress-color"))
      opensn::log.SetColorEnabled(false);

    if (result.count("caliper"))
    {
      opensn::use_caliper = true;
      opensn::cali_config = result["caliper"].as<std::string>();
    }

    // Parse each occurrence as a whole string. Commas can be part of a Python expression.
    for (const auto& option : result.arguments())
      if (option.key() == "py")
        console.GetCommandBuffer().push_back(option.value());

    opensn::input_path = result["input"].as<std::string>();
  }
  catch (const std::exception& e)
  {
    opensn::log.Log0Error() << no_prefix << e.what();
    opensn::log.Log() << no_prefix << no_wrap << options.help({"User"});
    return ArgumentResult::ERROR;
  }

  return ArgumentResult::RUN;
}

} // namespace opensnpy
