// SPDX-FileCopyrightText: 2025 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/acceleration/discrete_ordinates_keigen_acceleration.h"

namespace opensn
{

class DiffusionSolver;
class SpatialDiscretization;
class LinearSolver;
struct WGSContext;

class SCDSAAcceleration : public DiscreteOrdinatesKEigenAcceleration
{
public:
  explicit SCDSAAcceleration(const InputParameters& params);

  void CheckRequirements(std::vector<std::string>& errors) const override;
  void Initialize() final;
  void PreExecute() final;
  void PrePowerIteration() final;
  double PostPowerIteration() final;

private:
  /// Spatial discretization method, from parameters
  const std::string sdm_;
  /// Absolute residual tolerance of the diffusion solves, from parameters
  const double l_abs_tol_;
  /// Maximum diffusion solve iterations, from parameters
  const unsigned int max_iters_;
  /// Maximum inner power iteration count, from parameters
  const int pi_max_its_;
  /// k-eigenvalue tolerance for inner power iterations, from parameters
  const double pi_k_tol_;

  /// Front groupset WGS solver from the LBSProblem
  std::shared_ptr<LinearSolver> front_wgs_solver_;
  /// Front groupset WGSContext from the LBSProblem
  std::shared_ptr<WGSContext> front_wgs_context_;

  /// Whether or not an extra sweep is required, set during PreExecute()
  bool extra_sweep_ = false;

  /**
   * Work vectors
   */
  ///@{
  std::vector<double> phi_temp_;
  std::vector<double> Sf_ell_;
  std::vector<double> Sf0_ell_;
  /// Transport flux (all moments) before and after the last transport update.
  std::vector<double> phi_ell_;
  std::vector<double> phi_star_;
  std::vector<double> Ss0_res_;
  std::vector<double> epsilon_k_;
  std::vector<double> epsilon_kp1_;
  std::vector<double> Sf0_aux_;
  std::vector<double> Ss0_;
  ///@}

public:
  static InputParameters GetInputParameters();

  static std::shared_ptr<SCDSAAcceleration> Create(const ParameterBlock& params);
};

} // namespace opensn
