#include <gtest/gtest.h>
#include "framework/runtime.h"
#include "framework/gpu/device_binding.h"
#include "test/unit/mpi_env.h"
#include "mpicpp-lite/mpicpp-lite.h"
#include "petsc.h"
#ifdef OPENSN_WITH_SLEPC
#include "slepcsys.h"
#endif

int
main(int argc, char** argv)
{
  mpicpp_lite::Environment mpi_env;
  opensn::mpi_comm = MPI_COMM_WORLD;

  opensn::BindDevice(MPI_COMM_WORLD);
#ifdef OPENSN_WITH_SLEPC
  // SLEPc initializes PETSc, and SlepcFinalize finalizes it.
  SlepcInitialize(nullptr, nullptr, nullptr, nullptr);
#else
  PetscInitialize(nullptr, nullptr, nullptr, nullptr);
#endif

  testing::InitGoogleTest(&argc, argv);
  // GoogleTest takes ownership of the environment.
  ::testing::AddGlobalTestEnvironment(
    new MPIEnvironment()); // NOLINT(cppcoreguidelines-owning-memory)
  const auto exit_code = RUN_ALL_TESTS();

#ifdef OPENSN_WITH_SLEPC
  SlepcFinalize();
#else
  PetscFinalize();
#endif

  return exit_code;
}
