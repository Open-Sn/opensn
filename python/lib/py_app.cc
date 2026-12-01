// SPDX-FileCopyrightText: 2025 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#include "python/lib/py_app.h"
#include "python/lib/console.h"
#include "python/lib/mpi4py_check.h"
#include "python/lib/py_wrappers.h"
#include "framework/logging/log.h"
#include "framework/utils/utils.h"
#include "framework/utils/memory.h"
#include "framework/utils/timer.h"
#include "framework/runtime.h"
#include "cxxopts/cxxopts.h"
#include <iostream>
#include <string>

using namespace opensn;
namespace py = pybind11;

namespace opensnpy
{

namespace
{

/**
 * Tells mpi4py, if it is installed, that the console initializes and finalizes MPI, and checks that
 * mpi4py uses the MPI library that OpenSn uses. Returns an error message, or an empty string if
 * mpi4py is usable or not installed. Every rank returns the same result.
 */
std::string
ConfigureMPI4Py()
{
  py::module_ mpi4py;
  try
  {
    mpi4py = py::module_::import("mpi4py");
    py::object rc = mpi4py.attr("rc");
    rc.attr("initialize") = false;
    rc.attr("finalize") = false;
  }
  catch (const py::error_already_set& error)
  {
    // An input that imports mpi4py reports why it cannot.
    if (error.matches(PyExc_ImportError))
      return {};
    return std::string("Importing mpi4py failed: ") + error.what();
  }
  const auto path = mpi4py.attr("__file__").cast<std::string>();
  // Shown before the import, in case an mpi4py built with another MPI library crashes it.
  if (opensn::mpi_comm.rank() == 0)
    std::cout << "mpi4py: " << path << std::endl;
  py::module_ mpi;
  try
  {
    mpi = py::module_::import("mpi4py.MPI");
  }
  catch (const py::error_already_set& error)
  {
    if (error.matches(PyExc_ImportError))
      return {};
    // The executable links OpenSn's MPI library, so mpi4py's MPI calls reach that library. With
    // the handles of another MPI library, the calls that importing mpi4py.MPI makes fail.
    return MPI4PyMismatchMessage("Importing mpi4py.MPI (" + path +
                                 ") failed: " + py::str(error.value()).cast<std::string>() +
                                 "\nmpi4py was probably built with a different MPI library than "
                                 "OpenSn");
  }
  // An mpi4py built with an MPI library of another ABI has other handles. One built with another
  // library of the same ABI may load that library, which nobody initialized.
  if (MPI4PyUsesOpenSnMPI(mpi) and mpi.attr("Is_initialized")().cast<bool>())
    return {};
  return MPI4PyMismatchMessage("mpi4py (" + path +
                               ") was built with a different MPI library than OpenSn");
}

} // namespace

PyApp::PyApp(const mpi::Communicator& comm)
{
  opensn::mpi_comm = comm;

  py::exec("opensn_console = True");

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
  Console::BindModule(WrapNLKEigen);
  Console::BindModule(WrapPIteration);
  Console::BindModule(WrapDiscreteOrdinatesKEigenAcceleration);
  Console::BindModule(WrapPostprocessors);
}

int
PyApp::Run(int argc, char** argv)
{
  if (opensn::mpi_comm.rank() == 0)
  {
    std::cout << opensn::program << " version " << GetVersionStr() << "\n"
              << Timer::GetLocalDateTimeString() << " Running " << opensn::program << " with "
              << opensn::mpi_comm.size() << " processes.\n"
              << "MPI library: " << OpenSnMPILibrary() << "\n"
              << opensn::program << " number of arguments supplied: " << argc - 1 << "\n"
              << std::endl;
  }

  if (ProcessArguments(argc, argv))
  {
    if (const auto error = ConfigureMPI4Py(); not error.empty())
    {
      if (opensn::mpi_comm.rank() == 0)
        std::cerr << error << std::endl;
      return EXIT_FAILURE;
    }
    opensn::Initialize();
    console.InitConsole();
    console.ExecuteFile(opensn::input_path.string());
    opensn::Finalize();

    cali_mgr.flush();
    if (opensn::use_caliper and opensn::mpi_comm.rank() == 0)
      std::cout << std::endl;

    const auto total_peak_bytes = GetTotalPeakMemoryUsageBytes();
    if (opensn::mpi_comm.rank() == 0)
    {
      std::cout << "\n";
      if (total_peak_bytes)
        std::cout << "Total peak host memory usage: "
                  << static_cast<double>(*total_peak_bytes) / 1.0e9 << " GB" << std::endl;
    }

    if (opensn::mpi_comm.rank() == 0)
    {
      std::cout << "Elapsed execution time: " << program_timer.GetTimeString() << "\n"
                << Timer::GetLocalDateTimeString() << " " << opensn::program
                << " finished execution." << std::endl;
    }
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
      if (opensn::mpi_comm.rank() == 0)
        std::cout << options.help({"User"}) << std::endl;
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
      if (opensn::mpi_comm.rank() == 0)
        std::cerr << "Invalid input file: " << input_path.string() << "\n" << std::endl;
      return false;
    }
  }
  catch (const std::exception& e)
  {
    if (opensn::mpi_comm.rank() == 0)
      std::cerr << e.what() << "\n" << options.help({"User"}) << std::endl;
    return false;
  }

  return true;
}

} // namespace opensnpy
