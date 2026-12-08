// SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#pragma once

#include "modules/linear_boltzmann_solvers/lbs_problem/lbs_problem.h"
#include <cstddef>
#include <memory>
#include <type_traits>

namespace opensn::detail
{

struct CBCD_DirectMPI
{
  struct ReceiveOffset
  {
    explicit ReceiveOffset(std::size_t /*offset*/ = 0) {}
  };

  void Allocate(std::size_t /*size*/) const {}
  double* GetData(double* device) const { return device; }
  void PrepareSend(const double* /*device*/, std::size_t /*offset*/, std::size_t /*count*/) const {}
  void FinishReceive(double* /*device*/, ReceiveOffset /*offset*/, std::size_t /*count*/) const {}
};

/// A pinned copy of a remote bank. MPI uses the same offsets as the device bank.
class CBCD_StagedMPI
{
public:
  using ReceiveOffset = std::size_t;

  CBCD_StagedMPI();
  ~CBCD_StagedMPI();

  void Allocate(std::size_t size);
  double* GetData(double* /*device*/) const;
  void PrepareSend(const double* device, std::size_t offset, std::size_t count);
  void FinishReceive(double* device, ReceiveOffset offset, std::size_t count);

private:
  struct Storage;
  std::unique_ptr<Storage> storage_;
};

using CBCD_MPIBuffer =
  std::conditional_t<LBSProblem::use_gpu_aware_mpi, CBCD_DirectMPI, CBCD_StagedMPI>;

} // namespace opensn::detail
