#include <gtest/gtest.h>
#include "framework/runtime.h"
#include "framework/gpu/device_binding.h"
#include "test/unit/mpi_env.h"
#include "mpicpp-lite/mpicpp-lite.h"
#include "petsc.h"

int
main(int argc, char** argv)
{
#ifdef __OPENSN_WITH_GPU__
  mpicpp_lite::Environment mpi_env(argc, argv, mpicpp_lite::ThreadSupport::MULTIPLE);
#else
  mpicpp_lite::Environment mpi_env;
#endif
  opensn::mpi_comm = MPI_COMM_WORLD;

  opensn::BindDevice(MPI_COMM_WORLD);
  PetscInitialize(nullptr, nullptr, nullptr, nullptr);

  testing::InitGoogleTest(&argc, argv);
  // GoogleTest takes ownership of the environment.
  ::testing::AddGlobalTestEnvironment(
    new MPIEnvironment()); // NOLINT(cppcoreguidelines-owning-memory)
  const auto exit_code = RUN_ALL_TESTS();

  PetscFinalize();

  return exit_code;
}
