// SPDX-FileCopyrightText: 2025 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#pragma once

#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/acceleration/discrete_ordinates_keigen_acceleration.h"
#include <petscksp.h>
#include <map>
#include <memory>
#include <span>
#include <string>
#include <utility>
#include <vector>

namespace opensn
{

class PETScOptionsDatabase;

/**
 * Diffusion synthetic acceleration (SCDSA) of the k-eigenvalue power iteration.
 *
 * After each transport update phi*, the correction e and the eigenvalue 1/mu solve the diffusion
 * eigenproblem of the corrected flux on the transport mesh's own nodes (MIP on the PWLD nodes):
 * (L - mu F) e = mu F phi* + M r, with r the scattering residual of the last transport pass minus
 * the fission source it used, and the fission production of e zero. L is the diffusion operator
 * with removal minus the scattering between (coarse) groups, F the fission production, and M the
 * mass matrix. Energy groups can be collapsed into coarse groups with each material's
 * infinite-medium spectrum. The correction is found by bordered Newton iterations. The first
 * update starts from the dominant eigenvector of the diffusion problem F x = k L x, computed once
 * per solve; later updates continue from the transport iterate.
 */
class SCDSAAcceleration : public DiscreteOrdinatesKEigenAcceleration
{
public:
  explicit SCDSAAcceleration(const InputParameters& params);
  ~SCDSAAcceleration() override;
  SCDSAAcceleration(const SCDSAAcceleration&) = delete;
  SCDSAAcceleration& operator=(const SCDSAAcceleration&) = delete;
  SCDSAAcceleration(SCDSAAcceleration&&) = delete;
  SCDSAAcceleration& operator=(SCDSAAcceleration&&) = delete;

  void CheckRequirements(std::vector<std::string>& errors) const override;
  void Initialize() final;
  void PreExecute() final;
  void PrePowerIteration() final;
  double PostPowerIteration() final;
  bool UsesSweepsPerUpdate() const override { return true; }
  bool AllowsPowerIterationConvergence() const override { return last_update_allows_convergence_; }
  void ResetConvergenceHistory() override;
  std::string GetPowerIterationConvergenceInfo() const override;

  /// Number of corrections applied in the last Execute().
  size_t GetNumAppliedCorrections() const { return num_applied_corrections_; }
  /// Number of corrections skipped in the last Execute().
  size_t GetNumSkippedCorrections() const { return num_skipped_corrections_; }

private:
  /// Per-material data of the collapse (see BuildCollapse).
  struct MaterialData
  {
    /// Infinite-medium spectrum, normalized within each coarse group, per transport group.
    std::vector<double> spectrum;
    /// Fission production into group g from group g', prompt and delayed, G x G row major.
    std::vector<double> production;
    /// Collapsed scattering between different coarse groups and fission production, Gc x Gc.
    std::vector<double> coarse_scattering;
    std::vector<double> coarse_production;
  };

  /// Sets the within-group iterations of every groupset's transport pass.
  void ConfigureTransportSolve(unsigned int max_iterations) const;
  /**
   * Sweeps every groupset once, in order, with the update's fission source and the scattering
   * source of the newest flux, as a Gauss-Seidel pass over the groupsets. Collective.
   */
  void SweepOnce();
  /// Groupset indices in the order in which the owning solver's transport pass solves them.
  std::vector<std::size_t> GetGroupsetOrder() const;
  /**
   * Computes each material's infinite-medium spectrum and the Galerkin collapse of its cross
   * sections into coarse groups. Returns the collapsed diffusion coefficients and removal of each
   * material, for the diffusion operator. Collective.
   */
  std::map<unsigned int, std::pair<std::vector<double>, std::vector<double>>> BuildCollapse();
  /// Zeroth moments of a flux-moment vector, node major with all transport groups.
  std::vector<double> ExtractPhi0(std::span<const double> phi) const;
  /// Adds a node-major vector of all transport groups to the zeroth moments of `phi`.
  void AddPhi0(const std::vector<double>& phi0, std::span<double> phi) const;
  /// Fission source of a node-major flux, node major.
  std::vector<double> FissionSource(const std::vector<double>& phi0) const;
  /// Sums the transport groups of each coarse group, into the diffusion solver's local layout.
  std::vector<double> Restrict(const std::vector<double>& full) const;
  /// Spreads coarse-group values over their transport groups with the material spectra.
  std::vector<double> Prolong(const std::vector<double>& coarse) const;
  /**
   * The inward partial current of every cell and group through the lagged angular fluxes (opposing
   * reflecting boundaries and broken sweep cycles), integrated over the cell's faces.
   */
  std::vector<double> LaggedInflow() const;

  /**
   * Builds the operators of the correction on the diffusion unknowns, all with one extra border
   * unknown: L = A - M S (the diffusion operator with removal, minus the scattering between coarse
   * groups), F (the fission production), M (the mass matrix), the bordered Newton matrix J, and
   * p = F^T 1, and sets up their solvers. Collective.
   */
  void BuildNewtonOperators();
  /// Sets up `ksp` for `matrix`: LU within the memory budget, otherwise FGMRES with ASM.
  /// Collective.
  void ConfigureSolver(KSP ksp, Mat matrix, bool bordered, const std::string& solver_prefix);
  /// Sets J = [[L - mu F, column], [p^T, 0]]. Collective.
  void AssembleJacobian(double mu, Vec column);
  /**
   * Whether x solves `op` x = b to the tolerances of `ksp`, the solver that computed it: its
   * normwise backward error |r| / (|op|_F |x| + |b|) is at most the relative tolerance, or |r| at
   * most the absolute one. Collective.
   */
  static bool LinearSolveAccepted(KSP ksp, Mat op, Vec b, Vec x);
  /**
   * Dominant eigenpair of F x = k L x with the chosen solver. It releases that solver, L_sub_ and
   * F_sub_, so it can be called once after BuildNewtonOperators. Collective.
   */
  bool SolveDominantMode(Vec x, double& k);
  /**
   * Newton's method for the correction e and mu = 1 / k of (L - mu F) e = mu f* + rhs with
   * p^T e = 0, from the given e and mu. It stops when the flux step is at most step_tolerance and
   * the 1/k step at most step_tolerance / scale times 1/k. Sets `reason` when it fails. Collective.
   */
  bool SolveCorrection(double scale,
                       double step_tolerance,
                       Vec rhs,
                       Vec f_star,
                       Vec e,
                       double& mu,
                       std::string& reason);
  /// Copies a vector in the diffusion solver's local layout into a bordered PETSc vector.
  void ToBordered(const std::vector<double>& local, Vec out) const;
  /// Copies the diffusion unknowns of a bordered PETSc vector into the local layout.
  void FromBordered(Vec in, std::vector<double>& local) const;
  void DestroyNewtonOperators();

  /// Spatial discretization of the diffusion correction, from parameters.
  const std::string sdm_;
  /// Largest number of coarse groups, from parameters; 0 selects it automatically.
  const unsigned int coarse_groups_parameter_;

  unsigned int num_groups_ = 0;
  unsigned int num_coarse_groups_ = 0;
  unsigned int group_aggregation_size_ = 1;
  std::map<unsigned int, MaterialData> materials_;
  /// First node of each local cell in the node-major layout, and the number of local nodes.
  std::vector<size_t> node_offsets_;
  size_t num_local_nodes_ = 0;

  unsigned int sweeps_per_update_ = 1;
  /// Whether SCDSA sweeps every groupset once more after the owning solver's transport pass,
  /// because that pass was not a single plain sweep per groupset.
  bool own_residual_pass_ = false;
  /// The source moments of the update (its fission source), for SCDSA's own sweep.
  std::vector<double> update_source_;
  size_t outer_iteration_ = 0;
  size_t num_applied_corrections_ = 0;
  size_t num_skipped_corrections_ = 0;
  size_t consecutive_applied_corrections_ = 0;
  size_t consecutive_skipped_corrections_ = 0;
  bool warned_persistent_skips_ = false;
  bool last_update_allows_convergence_ = true;
  std::string last_skip_reason_;
  /// Fission production of the flux the update started from.
  double production_before_ = 0.0;
  /// Zeroth moments, node major: the fission source the update used and the flux before its last
  /// pass. Lagged inflow before the last pass.
  std::vector<double> fission_source0_;
  std::vector<double> phi0_before_last_pass_;
  std::vector<double> lagged_inflow_before_;

  /// Global index of each local diffusion unknown.
  std::vector<PetscInt> local_to_global_;
  /// Number of global diffusion unknowns; the border unknown has this index.
  PetscInt num_unknowns_ = 0;
  Mat L_ = nullptr;
  Mat F_ = nullptr;
  Mat M_ = nullptr;
  Mat J_ = nullptr;
  Vec p_ = nullptr;
  KSP ksp_ = nullptr;
  /// L and F without the border, the index set of the diffusion unknowns, and a solver of L. The
  /// matrices and the solver exist only until the dominant mode is computed.
  Mat L_sub_ = nullptr;
  Mat F_sub_ = nullptr;
  IS unknowns_ = nullptr;
  KSP l_solver_ = nullptr;
  /// PETSc options from petsc_options, in the global database only while a scope exists.
  std::unique_ptr<PETScOptionsDatabase> petsc_options_db_;
  /// Description of the Newton linear solver.
  std::string solver_description_;

  /// The dominant diffusion eigenpair, in the bordered layout, computed once per solve.
  Vec dominant_x_ = nullptr;
  double dominant_k_ = 0.0;
  bool has_dominant_mode_ = false;
  int dominant_iterations_ = 0;
  /// Whether ksp_ holds a factorization of J, and the mu it was assembled with.
  bool factor_valid_ = false;
  double factor_mu_ = 0.0;
  /// 1/k of the last converged correction, the next Newton start; 0 before the first.
  double last_mu_ = 0.0;
  size_t num_factorizations_ = 0;
  int last_newton_iterations_ = 0;

public:
  static InputParameters GetInputParameters();

  static std::shared_ptr<SCDSAAcceleration> Create(const ParameterBlock& params);
};

} // namespace opensn
