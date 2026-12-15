// SPDX-FileCopyrightText: 2025 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#pragma once

#include "framework/parameters/input_parameters.h"
#include "modules/linear_boltzmann_solvers/lbs_problem/groupset_blocked_vector.h"
#include <span>
#include <string>
#include <vector>

namespace opensn
{
class DiffusionSolver;
class DiscreteOrdinatesProblem;
class LBSGroupset;
class PowerIterationKEigenSolver;
class SpatialDiscretization;
class UnknownManager;
class VectorGhostCommunicator;

/**
 * Base class for LBS acceleration methods.
 */
class DiscreteOrdinatesKEigenAcceleration
{
public:
  explicit DiscreteOrdinatesKEigenAcceleration(const InputParameters& params);

  virtual ~DiscreteOrdinatesKEigenAcceleration() = default;

  /**
   * Public initialize method, called by the power iteration solver at the start of each
   * Execute(). Builds the acceleration data from the problem's current runtime objects, so it must
   * support repeated calls.
   *
   * Calls the internal Initialize() method.
   */
  void Initialize(PowerIterationKEigenSolver& solver);

  /**
   * Appends one message for each requirement of this acceleration method that the problem
   * violates. The owning solver calls it from its CheckRequirements, so it runs collectively before
   * Initialize() and before each execution. The default has no requirements.
   */
  virtual void CheckRequirements(std::vector<std::string>& errors) const;

  /// The problem this acceleration method was created for.
  const DiscreteOrdinatesProblem& GetProblem() const { return do_problem_; }

  /**
   * Initialization method for derived classes. Must be overridden.
   *
   * Called by the other Initialize() method that takes a solver.
   */
  virtual void Initialize() = 0;

  /**
   * Pre-execute method for derived classes. Must be overridden.
   *
   * Called by the owning solver at the beginning of its Execute().
   */
  virtual void PreExecute() = 0;

  /**
   * Pre-power iteration method for derived classes. Must be overridden.
   *
   * Called by the owning solver at the beginning of the power iteration loop
   * after the fission source is set and the local moments are scaled.
   */
  virtual void PrePowerIteration() = 0;

  /**
   * Post-power iteration method for derived classes. Must be overridden.
   *
   * Called by the owning solver at the end of the power iteration loop
   * after transport is solved.
   *
   * Returns the k-eigenvalue from the acceleration solve.
   */
  virtual double PostPowerIteration() = 0;

  /**
   * Return whether the most recent acceleration update permits the owning power iteration solver
   * to declare convergence. Acceleration schemes can override this when a guarded or rejected
   * update should force at least one additional transport iteration.
   */
  virtual bool AllowsPowerIterationConvergence() const { return true; }

  /**
   * Called by the owning solver when it continues from an iterate that it computed without this
   * acceleration, such as the update of a failed check without acceleration. A method whose
   * convergence gate counts its recent updates starts that count again.
   */
  virtual void ResetConvergenceHistory() {}

  /**
   * Optional compact convergence information appended to the owning power iteration
   * status line. Acceleration schemes that gate convergence should expose the active
   * gate here so users can tell why PI is still iterating.
   */
  virtual std::string GetPowerIterationConvergenceInfo() const { return {}; }

  /**
   * Return whether this method runs the owning solver's sweeps_per_update transport sweeps
   * between its corrections. Methods that return false ignore that setting.
   */
  virtual bool UsesSweepsPerUpdate() const { return false; }

  const std::string& GetName() const { return name_; }

protected:
  struct GhostInfo
  {
    std::shared_ptr<VectorGhostCommunicator> vector_ghost_communicator = nullptr;
    std::map<uint64_t, uint64_t> ghost_global_id_2_local_map;
  };

  /**
   * Takes an input vector that is the local version of a PWLD discrete space and then
   * makes it continuous by applying nodal averages.
   */
  void NodallyAveragedPWLDVector(std::span<const double> input, std::vector<double>& output) const;

  /// Copies only the scalar moments from a whole lbs primary flux moments vector.
  void CopyOnlyPhi0(std::span<const double> phi_in, std::vector<double>& phi_local);

  /**
   * Copies back only the scalar moments to a lbs primary flux vector, sized to the flux-moment
   * layout first if it is empty.
   */
  void ProjectBackPhi0(const std::vector<double>& input, std::vector<double>& output) const;

  /// Copies back only the scalar moments to a whole lbs primary flux vector.
  void ProjectBackPhi0(const std::vector<double>& input, std::span<double> output) const;

  /**
   * Append an error if a groupset sets one sweep per iteration and requires more sweeps.
   *
   * This check always rejects one sweep for AAH. For CBC, it rejects one sweep if delayed angular
   * degrees of freedom exist on any rank in the groupset. All ranks call this check for CBC.
   *
   * \param errors List to which the check appends errors.
   */
  void RequireMultipleSweeps(std::vector<std::string>& errors) const;

  /// Appends an error if the problem has more than one groupset.
  void RequireSingleGroupset(std::vector<std::string>& errors) const;

  /// The associated DiscreteOrdinatesProblem problem
  DiscreteOrdinatesProblem& do_problem_;

  /// Verbosity flag from parameters
  const bool verbose_;
  /// PETSc options from parameters
  const std::string petsc_options_;

  /// Groupsets from the LBSProblem
  const std::vector<LBSGroupset>& groupsets_;
  /// Front groupset from the LBSProblem
  LBSGroupset& front_gs_;
  /// Source moments vector from the LBSProblem
  GroupsetBlockedVector& q_moments_local_;
  /// Last updated flux vector from the LBSProblem
  GroupsetBlockedVector& phi_old_local_;
  /// Newest updated flux vector from the LBSProblem
  GroupsetBlockedVector& phi_new_local_;

  /// Associated PI solver, filled during Initialize()
  PowerIterationKEigenSolver* solver_;

  /// Underlying continuous discretization, if needed
  std::shared_ptr<SpatialDiscretization> pwlc_ptr_ = nullptr;
  /// Ghost information, needed with a continuous discretization
  GhostInfo ghost_info_;

  /// Underlying diffusion solver
  std::shared_ptr<DiffusionSolver> diffusion_solver_ = nullptr;

private:
  const std::string name_;

  /**
   * Work vectors
   */
  ///@{
  std::vector<double> copy_only_phi0_tmp_;
  ///@}

public:
  static InputParameters GetInputParameters();

protected:
  /**
   * Adds the iteration controls of an accelerator that solves its diffusion problem with an inner
   * power iteration: l_abs_tol, max_iters, pi_max_its and pi_k_tol.
   */
  static void AddDiffusionIterationParameters(InputParameters& params);

  static std::vector<uint64_t> MakePWLDGhostIndices(const SpatialDiscretization& pwld,
                                                    const UnknownManager& uk_man);

  static GhostInfo MakePWLDGhostInfo(const SpatialDiscretization& pwld,
                                     const UnknownManager& uk_man);
};

} // namespace opensn
