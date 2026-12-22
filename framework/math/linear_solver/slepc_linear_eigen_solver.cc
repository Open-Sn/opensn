// SPDX-FileCopyrightText: 2025 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#include "framework/math/linear_solver/slepc_linear_eigen_solver.h"
#include "framework/utils/error.h"
#include "framework/runtime.h"
#include <stdexcept>

namespace opensn
{

SLEPcLinearEigenSolver::SLEPcLinearEigenSolver(IterativeMethod method,
                                               std::shared_ptr<LinearEigenContext> context_ptr)
  : LinearEigenSolver(method, std::move(context_ptr))
{
}

SLEPcLinearEigenSolver::~SLEPcLinearEigenSolver()
{
  ReleaseSystem();
}

void
SLEPcLinearEigenSolver::ReleaseSystem() noexcept
{
  MatDestroy(&A_);
  VecDestroy(&x_);
  EPSDestroy(&eps_);
}

void
SLEPcLinearEigenSolver::SetEPSType(const std::string& type)
{
  if (type == "power")
    method_ = IterativeMethod::POWER;
  else if (type == "subspace")
    method_ = IterativeMethod::SUBSPACE;
  else if (type == "arnoldi")
    method_ = IterativeMethod::ARNOLDI;
  else if (type == "krylovschur")
    method_ = IterativeMethod::KRYLOV_SCHUR;
  else
    throw std::invalid_argument("Invalid SLEPc EPS type \"" + type + "\"");
  eps_type_ = type;
}

void
SLEPcLinearEigenSolver::Setup()
{
  if (IsSystemSet())
    return;

  // A setup that threw part way can leave some of the handles. Release them before creating new
  // ones.
  ReleaseSystem();
  OpenSnPETScCall(EPSCreate(opensn::mpi_comm, &eps_));
  SetMonitor();
  SetSystemSize();
  SetSystem();

  system_set_ = true;
}

} // namespace opensn
