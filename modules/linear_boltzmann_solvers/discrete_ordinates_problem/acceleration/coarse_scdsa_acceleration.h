// SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#pragma once

#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/acceleration/discrete_ordinates_keigen_acceleration.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/acceleration/cmfd_coarse_mesh.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/acceleration/cmfd_coarse_mesh_spec.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/acceleration/coarse_mesh_prolongation.h"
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
   * True when the last correction was applied and is below 100 times the power iteration's
   * tolerance (fission_source_tol, or k_tol without it) relative to the coarse flux. The fixed
   * point of a correction that does not vanish is not a transport eigenpair, even when k and the
   * fission source no longer change. Called by the power iteration only when its own tests pass.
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
  /// Number of corrections skipped in the last Execute() because the coarse solve failed.
  unsigned int GetNumSkippedCorrections() const { return num_skipped_corrections_; }
  /// Number of factorizations of the coarse Newton matrix in the last Execute().
  unsigned int GetNumFactorizations() const { return num_factorizations_; }
  /// Number of corrections in the last Execute() shortened to keep the coarse flux positive.
  unsigned int GetNumShortenedCorrections() const { return num_shortened_corrections_; }

  static InputParameters GetInputParameters();
  static std::shared_ptr<CoarseSCDSAAcceleration> Create(const ParameterBlock& params);

private:
  /// Volume-homogenized coefficients of one local coarse cell.
  struct CoarseCellXS
  {
    std::vector<double> diffusion;
    std::vector<double> removal;
    /// Row-major [g * G + gp]: transfer from gp to g, without the diagonal.
    std::vector<double> scattering;
    /// Row-major [g * G + gp]: production in g per unit flux in gp.
    std::vector<double> production;
  };

  void Homogenize();
  /**
   * Splits each coarse cell whose optical thickness along an axis exceeds max_coarse_cell_mfp into
   * equal intervals of its bounding box along that axis, and rebuilds the coarse mesh. Returns
   * whether a cell was split. Collective.
   */
  bool SubdivideThickCells();
  /**
   * Merges each coarse cell smaller than a tenth of every face neighbor into the larger neighbor
   * with which it shares the most face area, and rebuilds the coarse mesh. Returns whether a cell
   * was merged. Collective.
   */
  bool MergeSliverCells();
  /// The fission source of the whole problem from a flat flux, by group. Collective.
  std::vector<double> FlatFluxFissionSource() const;
  /// Solves (T - S) xi = s for one coarse cell. Returns an empty vector if T - S is singular.
  std::vector<double> InfiniteMediumSpectrum(const CoarseCellXS& xs,
                                             const std::vector<double>& source) const;
  /**
   * Collapses the homogenized cross sections to the coarse groups with a fixed spectrum per coarse
   * cell: the infinite-medium flux of the cell's homogenized material driven by the fission source
   * of the whole problem, (T - S) xi = s, normalized within each coarse group. Collective.
   */
  void CollapseEnergy();
  /**
   * Numbers the coarse unknowns by rank, and fetches the diffusion coefficients and unknown numbers
   * of the face neighbors owned by other ranks. Collective.
   */
  void NumberUnknowns();
  /**
   * Weight of the integration measure at a point: the radius in 2D RZ geometry, where OpenSn's
   * cell integrals are weighted by r, and one otherwise. Face areas and volumes of the coarse mesh
   * are Cartesian, so the coarse operator weights them to match the restricted sources.
   */
  double MeasureWeight(const Vector3& point) const;
  /// Two-point coupling of a coarse face, or of a boundary face (Marshak, or zero if reflecting).
  double
  FaceCoupling(const CMFDCoarseCell& coarse_cell, const CMFDCoarseFace& face, unsigned int g) const;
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
  /// Writes zeroth moments into a zeroed flux-moment vector of the problem's size.
  void SetPhi0(const std::vector<double>& phi0, std::vector<double>& phi) const;
  /**
   * Inward partial current of the lagged angular fluxes, integrated over the faces through which
   * each local transport cell reads them, indexed by `cell local id * G + g`. Lagged fluxes are
   * those of opposing reflecting boundaries and of broken sweep cycles. Not collective.
   */
  std::vector<double> LaggedInflow() const;
  /// Restricts the zeroth moments of a flux-moment vector to coarse-cell integrals, in a Vec.
  void RestrictToVec(const std::vector<double>& phi, Vec out) const;
  /// Solves the coarse problem. Returns false if Newton does not converge. Collective.
  bool SolveCorrection(double k, double scale, double& mu, std::vector<double>& eps);
  /**
   * Solves the bordered coarse problem (L - S_x) e - mu (F e + f*) = rhs, p^T e = 0 for e and mu by
   * Newton's method from e = 0, mu = 1 / k, reusing the factored Newton matrix while it contracts.
   * The other vectors are work space. Collective.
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
                     int& iterations);

  const CMFDCoarseMeshSpec coarse_mesh_spec_;
  const double prolongation_radius_;
  const double max_coarse_cell_mfp_;
  const unsigned int num_groups_;
  /// Transport groups per coarse group, and the number of coarse groups.
  const unsigned int group_aggregation_size_;
  const unsigned int num_coarse_groups_;
  CMFDCoarseMesh coarse_mesh_;
  /// Homogenized coefficients per local coarse cell, in transport groups and in coarse groups.
  std::vector<CoarseCellXS> coarse_xs_;
  /// Volume of each local coarse cell in the measure of the cell integrals (r dA in RZ).
  std::vector<double> weighted_volumes_;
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
