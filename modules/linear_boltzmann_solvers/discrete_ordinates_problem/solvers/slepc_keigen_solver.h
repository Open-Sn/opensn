// SPDX-FileCopyrightText: 2025 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#pragma once

#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/solvers/discrete_ordinates_solver.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/iterative_methods/slepc_linear_keigen_solver.h"
#include "modules/linear_boltzmann_solvers/lbs_problem/compute/lbs_compute.h"
#include <memory>

namespace opensn
{

class PowerIterationKEigenSolver;

/**
 * k-eigenvalue solver that finds the dominant eigenpair of the transport k-eigenvalue operator with
 * a SLEPc EPS. With an acceleration method, an accelerated power iteration to a loose tolerance
 * gives the EPS its initial vector.
 */
class SLEPcKEigenSolver : public DiscreteOrdinatesSolver
{
public:
  explicit SLEPcKEigenSolver(const InputParameters& params);

  /// Return the k-eigenvalue.
  double GetEigenvalue() const;

  /**
   * Return true if the EPS of the last Execute() converged an eigenpair with converged inner solves
   * and the fission production of its flux passed the fundamental-mode check.
   */
  bool IsConverged() const { return converged_; }

  /// Return the number of power iterations of the warm start of the last Execute().
  unsigned int GetNumWarmStartIterations() const;

  BalanceTable ComputeBalanceTable() const;

protected:
  void CheckRequirements(std::vector<std::string>& errors) const override;
  void InitializeSolver() override;
  void ExecuteSolver() override;

private:
  std::shared_ptr<SLEPcLinearKEigenContext> context_;
  SLEPcLinearKEigenSolver solver_;
  /// Accelerated power iteration that gives the EPS its initial vector. Null without acceleration.
  std::shared_ptr<PowerIterationKEigenSolver> warm_start_;
  bool reset_phi0_;
  /// True if a warm-start parameter was given, which requires acceleration.
  bool warm_start_options_given_ = false;
  bool converged_ = false;

public:
  static InputParameters GetInputParameters();
  static std::shared_ptr<SLEPcKEigenSolver> Create(const ParameterBlock& params);
};

} // namespace opensn
