// SPDX-FileCopyrightText: 2024 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#pragma once

#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/acceleration/acceleration.h"
#include "framework/math/unknown_manager/unknown_manager.h"
#include "framework/math/petsc_utils/petsc_utils.h"
#include "modules/diffusion/superlu_dist_grid_workaround.h"
#include "mpicpp-lite/mpicpp-lite.h"
#include "petscksp.h"
#include <memory>

namespace mpi = mpicpp_lite;

namespace opensn
{
class Mesh;
class Cell;
struct Vector3;
class SpatialDiscretization;
struct UnitCellMatrices;
struct Multigroup_D_and_sigR;

/// Generic diffusion solver for acceleration.
class DiffusionSolver
{
protected:
  using MatID2XSMap = std::map<unsigned int, Multigroup_D_and_sigR>;

public:
  struct Options
  {
    /// Residual tol. relative to rhs
    double residual_tolerance = 1.0e-4;
    /// Maximum iterations
    unsigned int max_iters = 100;
    /// Verbosity flag
    bool verbose = false;
    /// For debugging only (very expensive)
    bool perform_symmetry_check = false;
    std::string solver_policy = "auto";
    PetscInt direct_solve_threshold = 20000;
    std::string additional_options_string;
    double penalty_factor = 4.0;
    /**
     * Penalty length h_perp of the interior-penalty terms. "cell" (OpenSn's original, the default
     * of this solver) uses the cell-wide values 3V/S (tet), V/S (hex), 6V/S (other polyhedra), S
     * the total surface area, with an extra factor 2 on polyhedra, and the face-dependent polygon
     * lengths without that factor. "face_side" uses, on polygons and polyhedra, the face-dependent
     * orthogonal length (FaceOrthogonalLength: 3V/A_f tet, V/A_f hex, 2V/A_f triangle, V/A_f quad,
     * 2dV/S other) capped by 2 FaceSideLength, which is four times the smallest height of the
     * face's PWLD side simplices, with the factor 2 on interior and boundary faces. The cap leaves
     * the penalty unchanged on tetrahedra (where it equals the face length) and cubes (twice the
     * face length; the penalty is 2 penalty_factor D/h on a cube of side h, a sixth of the "cell"
     * penalty); on a face with a skinny side simplex it raises the penalty to what PWLD's exact
     * trace inequality requires, which keeps the operator positive definite on strongly distorted
     * cells.
     */
    std::string h_perp_convention = "cell";
    /// Switch point s0 (in mean free paths) of the CLOSURE_R blend, 1 + p/2 with p = 1 for PWLD.
    double closure_r_s0 = 1.5;
  } options;

public:
  /**
   * Creates the solver. `name` identifies the solver in messages, and `name` followed by `_` is the
   * options prefix of its PETSc solver.
   */
  DiffusionSolver(std::string name,
                  const SpatialDiscretization& sdm,
                  const UnknownManager& uk_man,
                  std::map<uint64_t, BoundaryCondition> bcs,
                  MatID2XSMap map_mat_id_2_xs,
                  const std::vector<UnitCellMatrices>& unit_cell_matrices,
                  bool suppress_bcs,
                  bool requires_ghosts,
                  bool verbose);

  /// Returns the assigned name.
  std::string GetName() const;

  /// Returns the right-hand side petsc vector.
  const Vec& GetRHS() const;

  /// Returns the assembled system matrix (null before Initialize).
  const Mat& GetSystemMatrix() const { return A_; }

  /// Returns the assigned unknown structure.
  const std::map<uint64_t, BoundaryCondition>& GetBCS() const { return bcs_; }

  const UnknownManager& GetUnknownStructure() const;

  /// Returns the associated spatial discretization.
  const class SpatialDiscretization& GetSpatialDiscretization() const;

  std::pair<std::uint64_t, std::uint64_t> GetNumPhiIterativeUnknowns();

  virtual ~DiffusionSolver();

  /**
   * Initializes the diffusion solver. This involves creating the sparse matrix with the appropriate
   * sparsity pattern. Creating the RHS vector. Creating the KSP solver. Setting the very
   * specialized parameters for Hypre's BooomerAMG. Note: `PCSetFromOptions` and `KSPSetFromOptions`
   * are called at the end, with the options of PETSC_OPTIONS and the .petscrc files, then the
   * BoomerAMG parameters, then `options.additional_options_string`, whose options are given without
   * the options prefix. The options are in the global database only while this solver uses them, so
   * they do not reach other solvers. The KSP tolerances and iteration limit are set from
   * `options.residual_tolerance` and `options.max_iters` before `KSPSetFromOptions`, so PETSc
   * options replace them. Changes to these two options after this call have no effect.
   */
  void Initialize();

  virtual void AssembleAand_b(const std::vector<double>& q_vector) = 0;
  virtual void Assemble_b(const std::vector<double>& q_vector) = 0;
  virtual void Assemble_b(Vec petsc_q_vector) = 0;

  /// Adds to the right-hand side without applying spatial discretization.
  void AddToRHS(const std::vector<double>& values);

  /**
   * Adds values to matrix entries without applying the spatial discretization. Not collective: a
   * rank may call it any number of times, with any number of entries, or not at all. PETSc holds
   * the values for rows owned by another rank until the next assembly. After its last call, every
   * rank calls FlushMatrixAssembly() once, also a rank that added nothing.
   *
   * \param rows Global row index of each entry.
   * \param cols Global column index of each entry.
   * \param vals Value added to each entry.
   * \throw std::invalid_argument If the three vectors differ in size.
   */
  void AddToMatrix(const std::vector<PetscInt>& rows,
                   const std::vector<PetscInt>& cols,
                   const std::vector<double>& vals);

  /**
   * Flush-assembles the matrix, which sends the values added through AddToMatrix() for rows owned
   * by other ranks to their owners. Collective: every rank must call it, also a rank that added
   * nothing. Values can still be added to the matrix afterwards, as AssembleAand_b() does.
   */
  void FlushMatrixAssembly();

  /**
   * Solves the system and stores the local solution in the vector provide.
   *
   * \param solution Vector in to which the solution will be parsed.
   * \param use_initial_guess bool [Default:False] Flag, when set, will
   *                 use the values of the output solution as initial guess.
   */
  void Solve(std::vector<double>& solution, bool use_initial_guess = false);

  /**
   * Solves the system and stores the local solution in the vector provide.
   *
   * \param petsc_solution Vector in to which the solution will be parsed.
   * \param use_initial_guess bool [Default:False] Flag, when set, will
   *                 use the values of the output solution as initial guess.
   */
  void Solve(Vec petsc_solution, bool use_initial_guess = false);

protected:
  /**
   * Logs the nonzeros used and allocated and the mallocs of the assembled matrix, if the solver is
   * verbose. Collective over the solver's communicator.
   */
  void LogMatrixAssembly() const;

  const std::string name_;
  const std::shared_ptr<Mesh> grid_;
  const class SpatialDiscretization& sdm_;
  const UnknownManager uk_man_;

  const std::map<uint64_t, BoundaryCondition> bcs_;

  const MatID2XSMap mat_id_2_xs_map_;

  const std::vector<UnitCellMatrices>& unit_cell_matrices_;

  const PetscInt num_local_dofs_;
  const PetscInt num_global_dofs_;

  /// Communicator of A_ and ksp_. See superlu_dist_grid_workaround.h.
  FactorizationCommunicator factorization_comm_;
  Mat A_ = nullptr;
  Vec rhs_ = nullptr;
  Vec x_ = nullptr;
  KSP ksp_ = nullptr;
  /// Options of this solver, which are in the global database only while the solver uses them.
  std::unique_ptr<PETScOptionsDatabase> petsc_options_;

  const bool requires_ghosts_;
  const bool suppress_bcs_;
};

} // namespace opensn
