// SPDX-FileCopyrightText: 2025 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#include "python/lib/py_app.h"
#include "python/lib/console.h"
#include "python/lib/startup.h"
#include "python/lib/py_wrappers.h"
#include "framework/logging/log.h"
#include "framework/utils/utils.h"
#include "framework/utils/memory.h"
#include "framework/utils/timer.h"
#include "framework/runtime.h"
#include "cxxopts/cxxopts.h"
#include <sstream>
#include <string>

using namespace opensn;
namespace py = pybind11;

namespace opensnpy
{

PyApp::PyApp(const mpi::Communicator& comm)
{
  opensn::mpi_comm = comm;

  py::exec("opensn_console = True");

  Console::BindModule(WrapLog);
  Console::BindModule(WrapYlm);
  Console::BindModule(WrapVector3);
  Console::BindModule(WrapFunctors);

  Console::BindModule(WrapQuadraturePointPhiTheta);
  Console::BindModule(WrapHarmonicIndices);
  Console::BindModule(WrapQuadrature);
  Console::BindModule(WrapProductQuadrature);
  Console::BindModule(WrapTriangularQuadrature);
  Console::BindModule(WrapCurvilinearProductQuadrature);
  Console::BindModule(WrapSLDFEsqQuadrature);
  Console::BindModule(WrapLebedevQuadrature);

  Console::BindModule(WrapMesh);
  Console::BindModule(WrapMeshGenerator);
  Console::BindModule(WrapGraphPartitioner);

  Console::BindModule(WrapLogicalVolume);

  Console::BindModule(WrapPointSource);
  Console::BindModule(WrapVolumetricSource);

  Console::BindModule(WrapMultiGroupXS);

  Console::BindModule(WrapFieldFunction);
  Console::BindModule(WrapFieldFunctionGridBased);
  Console::BindModule(WrapFieldFunctionInterpolation);

#ifdef OPENSN_WITH_PRECICE
  Console::BindModule(WrapPreciceAdapter);
#endif

  Console::BindModule(WrapResEval);

  Console::BindModule(WrapProblem);
  Console::BindModule(WrapSolver);
  Console::BindModule(WrapLBS);
  Console::BindModule(WrapUncollidedSolver);
  Console::BindModule(WrapSteadyState);
  Console::BindModule(WrapTransient);
#ifdef OPENSN_WITH_SLEPC
  Console::BindModule(WrapSLEPcKEigen);
#endif
  Console::BindModule(WrapNLKEigen);
  Console::BindModule(WrapPIteration);
  Console::BindModule(WrapDiscreteOrdinatesKEigenAcceleration);
  Console::BindModule(WrapPostprocessors);
}

int
PyApp::Run(int argc, char** argv)
{
  opensn::log.Log() << no_prefix << opensn::program << " version " << GetVersionStr() << "\n"
                    << Timer::GetLocalDateTimeString() << " Running " << opensn::program << " with "
                    << opensn::mpi_comm.size() << " processes\n"
                    << "MPI library: " << OpenSnMPILibrary() << "\n"
                    << opensn::program << " number of arguments supplied: " << argc - 1 << "\n\n";

  if (ProcessArguments(argc, argv))
  {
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
  }
  else
    return EXIT_FAILURE;

  return EXIT_SUCCESS;
}

bool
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
    ("p,py",                        "Python expression", cxxopts::value<std::vector<std::string>>());
    /* clang-format on */

    auto result = options.parse(argc, argv);

    if (result.count("help"))
    {
      opensn::log.Log() << no_prefix << no_wrap << options.help({"User"});
      return false;
    }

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

    if (result.count("py"))
    {
      for (const auto& pyarg : result["py"].as<std::vector<std::string>>())
        console.GetCommandBuffer().push_back(pyarg);
    }

    opensn::input_path = result["input"].as<std::string>();
    if (not std::filesystem::exists(input_path) or not std::filesystem::is_regular_file(input_path))
    {
      opensn::log.Log0Error() << no_prefix << "Invalid input file: " << input_path.string();
      return false;
    }
  }
  catch (const std::exception& e)
  {
    opensn::log.Log0Error() << no_prefix << e.what();
    opensn::log.Log() << no_prefix << no_wrap << options.help({"User"});
    return false;
  }

  return true;
}

} // namespace opensnpy
