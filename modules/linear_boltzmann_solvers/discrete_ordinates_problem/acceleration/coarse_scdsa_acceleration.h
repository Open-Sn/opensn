// SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#pragma once

#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/acceleration/discrete_ordinates_keigen_acceleration.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/acceleration/coarse_mesh.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/acceleration/coarse_mesh_spec.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/acceleration/coarse_mesh_prolongation.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/acceleration/coarse_mesh_tools.h"
#include "framework/math/petsc_utils/petsc_utils.h"
#include <petscksp.h>
#include <memory>
#include <string>
#include <vector>

namespace opensn
{

/**
 * Source-corrected diffusion synthetic acceleration of power iteration, with the diffusion problem
 * of the error solved on a coarse mesh.
 *
 * After each transport update the scattering residual of the last sweep and the fission source of
 * the update are restricted to the coarse cells. The coarse problem
 * `(L - S_x - mu F) eps - mu R F phi* = R (r - f)`, `p^T eps = 0` is solved for the correction
 * `eps` and `mu = 1 / k` by Newton's method on the bordered system. L is a two-point diffusion
 * operator with volume-homogenized cross sections, harmonic face coupling, Marshak vacuum faces and
 * natural reflecting faces. The correction is added to the scalar flux through a continuous
 * partition-of-unity prolongation (CoarseMeshProlongation). It never divides by a coarse flux, and
 * the coarse operator is fixed for an Execute(). The transport fixed point is preserved for any
 * coarse mesh.
 *
 * The last transport pass of each update is one Gauss-Seidel pass of one classic-Richardson sweep
 * per groupset, so that its scattering source is known: with sweeps_per_update = m > 1 the owning
 * solver's pass does m - 1 sweeps per groupset and this method runs the last pass itself. Angular
 * fluxes that the sweep lags (opposing reflecting boundaries, broken cycles) add the change of
 * their inward current over the pass as a surface source of the residual, and the correction is
 * added to them.
 */
class CoarseSCDSAAcceleration : public DiscreteOrdinatesKEigenAcceleration
{
public:
  explicit CoarseSCDSAAcceleration(const InputParameters& params);
  ~CoarseSCDSAAcceleration() override;

  void CheckRequirements(std::vector<std::string>& errors) const override;
  void Initialize() final;
  void PreExecute() final;
  void PrePowerIteration() final;
  double PostPowerIteration() final;
  /**
   * True when the last correction was applied and is at most 100 times the power iteration's
   * tolerance (fission_source_tol, or k_tol without it, but at least 1e-12) relative to the coarse
   * flux. The fixed point of a correction that does not vanish is not a transport eigenpair, even
   * when k and the fission source no longer change. Called by the power iteration only when its own
   * tests pass.
   */
  bool AllowsPowerIterationConvergence() const final;
  /**
   * True when the last coarse correction was skipped. A correction that does not yet vanish was
   * still applied.
   */
  bool LastCorrectionSkipped() const final { return not last_correction_applied_; }
  bool UsesSweepsPerUpdate() const final { return true; }
  bool SupportsAndersonMixing() const final { return true; }

  /// Global number of coarse cells. Zero before Initialize().
  std::size_t GetNumCoarseCells() const { return coarse_mesh_.NumGlobalCells(); }
  /**
   * Number of corrections skipped in the last Execute(): the coarse solve failed, the positivity
   * guard would have shortened the correction below 1% of its length, or the corrected flux had no
   * positive finite fission production.
   */
  unsigned int GetNumSkippedCorrections() const { return num_skipped_corrections_; }
  /// Number of factorizations of the coarse Newton matrix in the last Execute().
  unsigned int GetNumFactorizations() const { return num_factorizations_; }
  /// Number of corrections in the last Execute() shortened to keep the coarse flux positive.
  unsigned int GetNumShortenedCorrections() const { return num_shortened_corrections_; }

  static InputParameters GetInputParameters();
  static std::shared_ptr<CoarseSCDSAAcceleration> Create(const ParameterBlock& params);

private:
  /**
   * Numbers the coarse unknowns by rank, and fetches the diffusion coefficients and unknown numbers
   * of the face neighbors owned by other ranks. Collective.
   */
  void NumberUnknowns();
  /// Two-point coupling of a coarse face, or of a boundary face (Marshak, or zero if reflecting).
  double FaceCoupling(const CoarseCell& coarse_cell, const CoarseFace& face, unsigned int g) const;
  std::vector<std::vector<CoarseProlongationSite>> BuildBoundarySites() const;
  void CreateLinearSystem();
  /// Sets the operator rows L - S_x and F, and the pattern of the bordered matrix. Collective.
  void AssembleOperators();
  /// Fills J = L - S_x - mu F with the border column `column` and the border row p. Collective.
  void AssembleBorderedMatrix(double mu, Vec column);
  void ConfigureTransportSolve(unsigned int max_iterations) const;
  /// The unknown of group g of a local coarse cell or of a face neighbor on another rank.
  PetscInt MapDOF(uint64_t coarse_cell_global_id, unsigned int g) const;
  /// Zeroth moments of a flux-moment vector, indexed by `(node offset + node) * G + g`.
  std::vector<double> ExtractPhi0(const std::vector<double>& phi) const;
  /// Writes zeroth moments into a flux-moment vector of the problem's size. Other moments are kept.
  void SetPhi0(const std::vector<double>& phi0, std::vector<double>& phi) const;
  /**
   * Inward partial current of the lagged angular fluxes, integrated over the faces through which
   * each local transport cell reads them, indexed by `cell local id * G + g`. Lagged fluxes are
   * those of opposing reflecting boundaries and of broken sweep cycles. Not collective.
   */
  std::vector<double> LaggedInflow() const;
  /// Restricts the zeroth moments of a flux-moment vector to coarse-cell integrals, in a Vec.
  void RestrictToVec(const std::vector<double>& phi, Vec out) const;
  /**
   * Solves the coarse problem. Without a shift, Newton starts from e = 0 and 1 / k. With a shift
   * k_shift > 0, shifted inverse iteration first finds the eigenpair whose k is nearest k_shift and
   * Newton then refines it. Returns false if the solve does not converge. Collective.
   */
  bool SolveCorrection(
    double k, double scale, double& mu, std::vector<double>& eps, double k_shift = 0.0);
  /**
   * Solves the bordered coarse problem (L - S_x) e - mu (F e + f*) = rhs, p^T e = 0 for e and mu by
   * Newton's method, reusing the factored Newton matrix while it contracts. Newton starts from
   * e = 0 and mu = 1 / k, or from the given e and mu if from_guess is true. The other vectors are
   * work space. Collective.
   */
  bool SolveBordered(double k,
                     double scale,
                     Vec rhs,
                     Vec e,
                     Vec le,
                     Vec fe,
                     Vec r,
                     Vec d,
                     Vec unit,
                     double& mu,
                     int& iterations,
                     bool from_guess = false);
  /**
   * Shifted inverse iteration on the pencil of the bordered problem, (A - mu_s B) z_new = B z with
   * z = (e, 1), A z = ((L - S_x) e - rhs, p^T e), B z = (F e + f*, 0) and mu_s = 1 / k_shift. It
   * converges to the eigenpair whose 1 / k is nearest mu_s, which is the fundamental mode when
   * k_shift lies above the midpoint of the two largest k. Stops at the tolerance `tolerance` of
   * the correction relative to scale. Returns e and mu. Collective.
   */
  bool InverseIterate(double k_shift,
                      double scale,
                      double tolerance,
                      Vec e,
                      Vec bz,
                      Vec w,
                      Vec unit,
                      double& mu,
                      int& iterations);

  const CoarseMeshSpec coarse_mesh_spec_;
  const double prolongation_radius_;
  const double max_coarse_cell_mfp_;
  const unsigned int num_groups_;
  /// Transport groups per coarse group, and the number of coarse groups.
  const unsigned int group_aggregation_size_;
  const unsigned int num_coarse_groups_;
  CoarseMesh coarse_mesh_;
  /// Homogenized coefficients per local coarse cell, in transport groups and in coarse groups.
  CoarseMeshXS coarse_xs_;
  std::vector<CoarseCellXS> collapsed_xs_;
  /// Spectrum of each local coarse cell, per transport group, summing to one in each coarse group.
  std::vector<std::vector<double>> spectra_;
  /// Coarse-group diffusion coefficients of face neighbors on other ranks, by coarse cell global
  /// id.
  std::map<uint64_t, std::vector<double>> neighbor_diffusion_;
  /// First unknown of this rank's coarse cells, and of face neighbors on other ranks. Coarse-cell
  /// global ids need not be contiguous by rank, so the unknowns are numbered by rank and local id.
  PetscInt first_local_unknown_ = 0;
  std::map<uint64_t, PetscInt> neighbor_first_unknown_;
  std::unique_ptr<CoarseMeshProlongation> prolongation_;
  /// Offset of each local transport cell's first node in the zeroth-moment vectors.
  std::vector<std::size_t> node_offsets_;
  std::size_t num_local_nodes_ = 0;

  unsigned int sweeps_per_update_ = 1;
  /// Zeroth moments of the flux before the last transport pass.
  std::vector<double> phi0_before_last_pass_;
  /// Inward current of the lagged angular fluxes that the last pass reads (LaggedInflow()).
  std::vector<double> lagged_inflow_before_;
  /// Zeroth moments of the fission source of the update.
  std::vector<double> fission_source0_;
  double production_before_ = 0.0;
  bool last_correction_applied_ = true;
  unsigned int num_skipped_corrections_ = 0;
  /// Whether ksp_ holds a factorization of J_, and the 1 / k at which J_ was assembled.
  bool factor_valid_ = false;
  double factor_mu_ = 0.0;
  unsigned int num_factorizations_ = 0;
  unsigned int num_shortened_corrections_ = 0;
  /// Largest coarse correction of the last update relative to the largest coarse flux.
  double last_correction_size_ = 0.0;
  /// Whether the warning about a converged iterate with a nonvanishing correction was printed.
  mutable bool warned_nonvanishing_correction_ = false;
  /// Whether a correction has been prolonged in this solve, so the uncovered nodes were counted.
  bool checked_kernel_coverage_ = false;
  unsigned int outer_iteration_ = 0;

  PetscInt num_unknowns_ = 0;
  /// L - S_x, coarse production F, and the bordered Newton matrix, all of size num_unknowns_ + 1.
  Mat L_ = nullptr;
  Mat F_ = nullptr;
  Mat J_ = nullptr;
  /// Border row p (the production of a correction) and the restricted sources.
  Vec p_ = nullptr;
  Vec f_star_ = nullptr;
  Vec residual_source_ = nullptr;
  KSP ksp_ = nullptr;
  std::unique_ptr<PETScOptionsDatabase> petsc_options_db_;
};

} // namespace opensn
