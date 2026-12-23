// SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/iterative_methods/device_krylov.h"
#include "framework/runtime.h"
#include <gtest/gtest.h>
#include <array>
#include <algorithm>
#include <string_view>

namespace opensn
{
TEST(DeviceKrylovTest, LocalMomentAndDelayedEntries)
{
  EXPECT_FALSE(UseDeviceKrylovVectors(false));
  const bool device = UseDeviceKrylovVectors(true);
  Vec x = nullptr;
  Mat shell = nullptr;
  const PetscInt n = mpi_comm.rank() == 0 ? 3 : 0;
  if (device)
  {
    x = CreateDeviceVector(n, 3);
    OpenSnPETScCall(MatCreateShell(mpi_comm, n, n, 3, 3, nullptr, &shell));
    SetDeviceVectorType(shell);
    VecType type = nullptr;
    OpenSnPETScCall(MatGetVecType(shell, &type));
    EXPECT_TRUE(std::string_view(type) == VECCUDA or std::string_view(type) == VECHIP);
  }
  else
    OpenSnPETScCall(VecCreateMPI(mpi_comm, n, 3, &x));

  const std::array<double, 3> input{1.0, -3.0, 5.0};
  std::array<double, 3> result{};
  const auto in = std::span(input).first(n);
  auto out = std::span(result).first(n);
  const std::size_t moments = n == 0 ? 0 : 2;
  CopyHostToVec(in.first(moments), in.subspan(moments), x);
  CopyVecToHost(x, out.first(moments), out.subspan(moments));
  EXPECT_TRUE(std::ranges::equal(in, out));
  EXPECT_THROW(CopyVecToHost(x, result, result), std::logic_error);
  OpenSnPETScCall(MatDestroy(&shell));
  OpenSnPETScCall(VecDestroy(&x));
}
} // namespace opensn
