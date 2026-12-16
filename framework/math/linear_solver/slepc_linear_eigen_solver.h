// SPDX-FileCopyrightText: 2025 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#pragma once

#include "framework/math/linear_solver/linear_eigen_solver.h"
#include "framework/math/linear_solver/linear_solver_context.h"
#include <slepceps.h>
#include <cstdint>
#include <memory>
#include <string>

namespace opensn
{

/// Base class of eigenvalue solvers that use a SLEPc EPS on a shell operator.
class SLEPcLinearEigenSolver : public LinearEigenSolver
{
public:
  struct ToleranceOptions
  {
    double residual_tolerance = 1.0e-6;
    int maximum_iterations = 100;
    /// Largest dimension of the subspace (EPS ncv). Zero leaves the choice to SLEPc.
    int subspace_dimension = 0;
  };

  SLEPcLinearEigenSolver(IterativeMethod method, std::shared_ptr<LinearEigenContext> context_ptr);

  ~SLEPcLinearEigenSolver() override;

  SLEPcLinearEigenSolver(const SLEPcLinearEigenSolver&) = delete;
  SLEPcLinearEigenSolver& operator=(const SLEPcLinearEigenSolver&) = delete;

  ToleranceOptions& GetToleranceOptions() { return tolerance_options_; }

  const std::string& GetEPSType() const { return eps_type_; }

  /// Sets the EPS type: "krylovschur", "arnoldi", "subspace", or "power".
  void SetEPSType(const std::string& type);

  /// Creates the EPS and the shell operator. Does nothing if they exist.
  void Setup() override;

protected:
  bool IsSystemSet() const { return system_set_; }
  virtual void SetMonitor() {}
  virtual void SetSystemSize() = 0;
  virtual void SetSystem() = 0;
  virtual void SetInitialGuess() = 0;

  ToleranceOptions tolerance_options_;
  Mat A_ = nullptr;
  Vec x_ = nullptr;
  EPS eps_ = nullptr;
  std::string eps_type_ = "krylovschur";
  int64_t num_local_dofs_ = 0;
  int64_t num_global_dofs_ = 0;

private:
  /// Destroys the operator, the initial vector, and the EPS, and sets their handles to null.
  void ReleaseSystem() noexcept;

  bool system_set_ = false;
};

} // namespace opensn
