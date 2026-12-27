// SPDX-FileCopyrightText: 2024 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#pragma once

#include "modules/linear_boltzmann_solvers/lbs_problem/lbs_problem.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/csda_utils.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep/boundary/boundary_definition.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep/boundary/boundary_bank.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep_chunks/sweep_chunk.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/psi_storage/psi_local_storage.h"
#include "framework/mesh/mesh/mesh.h"
#include "framework/parameters/parameter_block.h"
#include <cstddef>
#include <cstdint>
#include <map>
#include <memory>
#include <optional>
#include <set>
#include <span>
#include <string>
#include <tuple>
#include <utility>
#include <vector>

namespace caribou
{
class Stream;
} // namespace caribou

namespace opensn
{

class ScopedRestore;

class FieldFunctionGridBased;
class AGSLinearSolver;
class AAHCellSweepData;
class LinearSolver;
struct BalanceTable;
struct WGSContext;
class AngularFluxFunction;
class BoundaryCarrier;
class SourceFunction;
struct SurfaceSelection;

/**
 * Base class for discrete ordinates solvers.
 */
class DiscreteOrdinatesProblem : public LBSProblem
{
protected:
  using SweepOrderGroupingInfo = std::pair<UniqueSOGroupings, DirIDToSOMap>;

public:
  enum class SweepChunkMode
  {
    DEFAULT = 0,
    STEADY_STATE = 1,
    TIME_DEPENDENT = 2
  };

  /**
   * @name Construction and transport-mode controls
   * @{
   */
  bool IsTimeDependent() const override
  {
    return sweep_chunk_mode_.value_or(SweepChunkMode::DEFAULT) == SweepChunkMode::TIME_DEPENDENT;
  }

  void SetTimeDependentMode() override;

  /**
   * Switch to transient mode. If no angular flux is stored, it is reconstructed from the current
   * steady state with the fission source divided by reconstruction_keff, the eigenvalue the state
   * was normalized with. Use 1.0 (as the no-argument overload does) for source-driven or critical
   * states. The value must be finite and positive; it is not retained for later switches and does
   * not scale the physical transient source. Collective over the problem ranks.
   */
  void SetTimeDependentMode(double reconstruction_keff);

  void SetSteadyStateMode() override;

  void SetTime(double time) override;

  /**
   * Returns the time-absorption scale 1/(theta dt) with which the diffusion acceleration
   * operators (WGDSA/TGDSA) were built; 0 for steady-state operators.
   */
  double GetDSATimeAbsorptionScale() const { return dsa_time_absorption_scale_; }

  /**
   * Returns the diffusion coefficient of a material for the diffusion acceleration methods (WGDSA,
   * TGDSA, SCDSA, SMM, and CMFD), indexed by group. It is the material's own coefficient of the
   * problem's mode (MultiGroupXS::GetDiffusionCoefficient), except in void groups, whose transport
   * cross section of that mode is below the option dsa_void_sigma_tr in magnitude
   * (LBSOptions::dsa_void_sigma_tr). There it is the largest V / S of the connected regions of the
   * material's cells. V is the volume of a region and S is the area of its faces that border
   * another material or a boundary that is not reflecting. Both carry the radial weight of the
   * coordinate system, so V / S is the physical ratio in r-z and 1D spherical geometry. A material
   * none of whose regions has such faces keeps its own coefficient.
   *
   * The void groups follow the current cross sections. The regions and their V / S are found when
   * the runtime objects are built, for the materials that have a void group then. A material that
   * becomes void through a change in place (MultiGroupXS::Scale) keeps its own coefficient until
   * the cross-section map is set again (SetBlockID2XSMap).
   */
  std::vector<double> GetDSADiffusionCoefficient(const MultiGroupXS& xs) const;

  /**
   * Rebuilds the WGDSA/TGDSA operators if the time absorption 1/(v theta dt) of the current
   * mode, time step, and theta differs from the one they were built with. Called before each
   * transient step to pick up changes of dt or theta. Mode changes rebuild the operators through
   * RebuildRuntimeObjects().
   */
  void UpdateDSATimeAbsorption();
  /** @} */

  ~DiscreteOrdinatesProblem() override;

  /**
   * @name Problem metadata and solver access
   * @{
   */
  const std::string& GetSweepType() const { return sweep_type_; }

  bool UseFusedAAO() const { return options_.fused_aao_sweep; }

  unsigned int GetFusedAAOLanes() const { return options_.fused_aao_lanes; }

  /**
   * Return the maximum number of host threads for sweep setup on this rank.
   *
   * \return The OpenSn thread count (at least 1), capped by `sweep_setup_threads` when positive.
   */
  unsigned int GetSweepSetupThreads() const;

  /**
   * Return the requested number of sweep workers for each groupset of a GPU CBC sweep.
   *
   * \return The `gpu_cbc_sweep_workers` option. A groupset uses at most one worker per angle set.
   */
  unsigned int GetGPUCBCSweepWorkers() const { return options_.gpu_cbc_sweep_workers; }

  std::pair<std::uint64_t, std::uint64_t> GetNumPhiIterativeUnknowns() override;

  std::shared_ptr<AGSLinearSolver> GetAGSSolver();

  /**
   * Reject a sweep while the runtime needs a successful rebuild.
   * \throw std::logic_error If a rebuild is pending.
   */
  void CheckSweepRuntime() const;

  std::shared_ptr<LinearSolver> GetWGSSolver(size_t groupset_id);
  size_t GetNumWGSSolvers();

  /**
   * Sets the iteration limit and absolute residual tolerance of a groupset's within-group solve,
   * on the groupset and on its WGS solver.
   */
  void
  SetWGSSolveSettings(size_t groupset_id, unsigned int max_iterations, double residual_tolerance);

  /**
   * Saves the within-group iteration limit and residual tolerance of every groupset. The returned
   * guard restores them when destroyed. Solvers hold it while acceleration methods change these
   * settings, so that the settings outlive neither the solve nor an exception.
   */
  [[nodiscard]] ScopedRestore PreserveTransportSolveSettings();

  WGSContext& GetWGSContext(int groupset_id);

  /// Returns true if source is the active built-in source or a copy of it.
  /// Only this source can be replaced by the device source kernel.
  bool IsBuiltinSource(const SetSourceFunction& source) const
  {
    const auto* active = active_set_source_function_.target<BuiltinSource>();
    const auto* candidate = source.target<BuiltinSource>();
    return active and candidate and active->function == candidate->function;
  }
  /** @} */

  /**
   * Internal angular-flux state access.
   *
   * These mutable references are used by sweep chunks, transient solvers, acceleration,
   * restart I/O, and angular-flux I/O. User-facing Python APIs expose copies or field
   * functions rather than mutable access to this storage.
   */
  /**
   * Read/write access to the angular flux. See PsiLocalStorage for the layout.
   *
   * In time-dependent mode this is the only stored angular flux. It holds psi^n, which every sweep
   * of a time step reads, until the last sweep of the step overwrites it with psi^{n+1}.
   */
  PsiLocalStorage& GetPsiNewLocal();

  /// Read access to the angular flux.
  const PsiLocalStorage& GetPsiNewLocal() const;

  /**
   * Create angular-flux storage with the layout of GetPsiNewLocal(), with only groupset
   * `groupset_id` allocated (zeroed). Time-dependent sweep chunks use it as scratch storage.
   */
  std::unique_ptr<PsiLocalStorage> CreateAngularFluxStorage(std::size_t groupset_id) const;

  /**
   * Create zeroed storage for the angular flux of an earlier time step, with the groupsets that
   * GetPsiNewLocal() holds. It is on the GPU only if the GPU shares the host memory.
   *
   * \return Storage owned by the caller.
   */
  std::unique_ptr<PsiLocalStorage> CreateAngularFluxHistory() const;

  /// Read/write access to cellwise scalar CSDA slope moments \phi_{E,g}.
  std::vector<double>& GetPhiENewLocal();

  /// Read access to cellwise scalar CSDA slope moments \phi_{E,g}.
  const std::vector<double>& GetPhiENewLocal() const;

  /// Sets the stored angular flux to zero. This replaces it, so it ends a mixed angular flux.
  void ZeroPsi();

  /**
   * Sets the incoming lagged angular flux of every groupset to zero: the values that a sweep reads
   * across cycles and opposing reflecting boundaries, such as a classic Richardson AAH sweep.
   */
  void ZeroIncomingDelayedPsi();
  void ZeroPhiE();

  /**
   * Whether the stored angular flux mixes two time levels. A time step marks it when it fails
   * after its final sweeps began to overwrite psi^n with psi^{n+1}: some groupsets may then hold
   * psi^{n+1} and others psi^n. Every transient solver refuses to step, and WriteRestartData()
   * refuses to write, until the angular flux is replaced: by ZeroPsi(), by a restart read (which
   * sets the angular flux of every groupset from the file, or else sets all of it to zero), by a
   * solve that completes (RecordBoundaryInflow()), or by releasing the storage.
   * Local: a step can fail on some ranks only. The refusals use IsAngularFluxMixedOnAnyRank(), so
   * that every rank takes the same decision.
   */
  bool IsAngularFluxMixed() const { return angular_flux_mixed_; }

  /// Whether the stored angular flux is mixed (IsAngularFluxMixed()) on any rank. Collective.
  bool IsAngularFluxMixedOnAnyRank() const;

  /// Marks the stored angular flux as mixing two time levels. See IsAngularFluxMixed().
  void MarkAngularFluxMixed() { angular_flux_mixed_ = true; }

  /// Positron annihilation couplings of a CSDA problem (empty without positrons and photons).
  const std::vector<CSDAAnnihilation>& GetCSDAAnnihilations() const { return csda_annihilations_; }

  /**
   * Annihilation photon emission density (photons per unit volume and time) of each coupling at
   * each local node, from the positron outflow through the cutoff at the end of the latest solve
   * of the positron groupset. The across-groupset source uses it, so it is fixed during each
   * groupset solve. A photon groupset solved after the positron groupset applies it in the same
   * across-groupset iteration. Otherwise it is lagged by one iteration.
   */
  const std::vector<std::vector<double>>& GetCSDAAnnihilationSource() const
  {
    return csda_annihilation_source_;
  }

  /**
   * Recomputes the annihilation emission of the couplings whose positron group belongs to
   * `groupset` from its current scalar flux and energy slope. Call after the groupset's final
   * sweep.
   */
  void UpdateCSDAAnnihilationSource(const LBSGroupset& groupset);

  /// True with CSDA positron annihilation, whose source is lagged (GetCSDAAnnihilationSource()).
  bool HasLaggedAGSSource() const override { return not csda_annihilations_.empty(); }

  bool SaveAngularFluxEnabled() const { return options_.save_angular_flux; }

  size_t GetMaxLevelSize() const;

  size_t GetMaxGroupsetSize() const;

  size_t GetMaxAngleSetSize() const;

  /**
   * @name Balance and output helpers
   * @{
   */
  BalanceTable ComputeBalanceTable(double scaling_factor = 1.0);

  void ComputeBalance(double scaling_factor = 1.0);

  /**
   * Return a read-only reference to the sweep boundaries.
   * For device CBC, the host owns the source and lagged fields.
   * After a sweep, call TransferDeviceBoundaryData(groupset_id, false) before you read unlagged
   * reflecting flux. A host pointer to that flux is current until the next device CBC sweep
   * of its groupset.
   *
   * \return Sweep boundaries by boundary ID.
   */
  const std::map<uint64_t, std::shared_ptr<SweepBoundary>>& GetSweepBoundaries() const;

  const std::map<uint64_t, BoundaryDefinition>& GetBoundaryDefinitions() const;

  /**
   * Look up the mesh boundary ID for a user-facing boundary name.
   *
   * Orthogonal 2D cylindrical (RZ) meshes are addressed as rmin, rmax, zmin, and zmax, which map
   * to the mesh boundaries xmin, xmax, ymin, and ymax. Other meshes use their boundary names
   * directly.
   *
   * \return The boundary ID, or std::nullopt if the name is not valid for this problem.
   */
  std::optional<uint64_t> FindBoundaryID(const std::string& name) const;

  /// Reorient an adjoint solution to account for backwards streaming.
  void ReorientAdjointSolution() override;

  /// Restore a physical adjoint solution to the orientation used by the sweep solver.
  void RestoreAdjointSolutionOrientation() override;

  /// Normalize newly loaded restart vectors to the internal sweep orientation.
  void NormalizeLoadedAdjointSolutionOrientation(bool physical_orientation);

  bool IsAdjointSolutionReoriented() const override { return adjoint_solution_reoriented_; }

  /**
   * Records the incoming angular flux of the stored solution on every boundary face node of the
   * local cells, for each direction that enters the domain in the sweeps: 0 for a vacuum boundary,
   * the boundary-source value, and the reflected angular flux of the final iterate for a reflecting
   * boundary. After a time step with theta < 1 the final iterate is psi^{n+1}, so a reflecting
   * boundary records instead the incoming angular flux it holds from the final sweep, the
   * reflection of psi^{n+theta}. Solvers call it when a solve completes, before an adjoint solution
   * is reoriented, so the record is indexed by sweep direction and holds the values of that solve
   * whatever the boundaries are changed to afterward. Does nothing without a stored angular flux.
   * Local.
   *
   * The completed solve wrote the whole stored angular flux, so this also ends a mixed angular
   * flux (IsAngularFluxMixed()).
   */
  void RecordBoundaryInflow();

  /// Discards the boundary inflow record. Called whenever the stored angular flux is replaced.
  void ClearBoundaryInflow();

  /// Whether the stored angular flux has the boundary inflow record of the solve that produced it.
  bool HasBoundaryInflow() const { return not boundary_inflow_.empty(); }

  /**
   * Whether the boundary inflow record is at the time of the stored angular flux. A time step with
   * theta < 1 records it at t^{n+theta}, where its sweeps evaluated the boundaries, while the
   * stored angular flux is at t^{n+1}: boundary sources then hold their value at t^{n+theta}, and
   * reflecting boundaries the reflection of psi^{n+theta}. The record then matches the outflow
   * tallies of the sweeps but not the stored angular flux. True for steady-state solves and for
   * time steps with theta = 1.
   */
  bool IsBoundaryInflowAtSolutionTime() const { return boundary_inflow_at_solution_time_; }

  /**
   * Returns the type that boundary `boundary_id` had in the solve that recorded the boundary
   * inflow. Boundary options set after that solve do not change it. Requires HasBoundaryInflow().
   */
  LBSBoundaryType GetBoundaryInflowType(uint64_t boundary_id) const;

  /**
   * Returns the recorded incoming angular flux at face node `fi` of boundary face `face` of local
   * cell `cell_local_id`, for sweep direction `direction` and groupset-local group `gsg`. Zero for
   * a direction that leaves the domain. Requires HasBoundaryInflow().
   */
  double GetBoundaryInflow(unsigned int groupset_id,
                           std::uint32_t cell_local_id,
                           unsigned int face,
                           unsigned int fi,
                           unsigned int direction,
                           unsigned int gsg) const;

  /**
   * Surface selections cached by DiscreteOrdinatesProblemIO::GetSurfaceAngularFluxes and
   * WriteSurfaceAngularFluxes, oldest first. A selection holds cell-node indices of the spatial
   * discretization and the boundary IDs and face tags of the mesh when it was made, so
   * RebuildRuntimeObjects(), which setters such as SetBlockID2XSMap and SetAdjoint call, clears
   * them. The problem takes the mesh's boundary IDs when it is created, and nothing clears the
   * selections when they change, for example through Mesh::SetUniformBoundaryID: create a new
   * problem on the relabeled mesh to export its boundaries.
   */
  const std::vector<std::shared_ptr<const SurfaceSelection>>& GetCachedSurfaceSelections() const
  {
    return surface_selections_;
  }

  /// Caches `selection`, dropping the oldest selection beyond max_cached_surface_selections. Local.
  void CacheSurfaceSelection(std::shared_ptr<const SurfaceSelection> selection);

  /// Number of surface selections kept by CacheSurfaceSelection.
  static constexpr std::size_t max_cached_surface_selections = 16;

  /// Zeroes all the outflow data-structures required to compute balance.
  void ZeroOutflowBalanceVars(LBSGroupset& groupset);

  /**
   * Create angular flux field functions for the given groups and angles.
   *
   * Angles are indices into the groupset quadrature associated with each group.
   */
  std::vector<std::shared_ptr<FieldFunctionGridBased>>
  CreateAngularFluxFieldFunctionList(const std::vector<unsigned int>& groups,
                                     const std::vector<size_t>& angles);
  /** @} */

  /**
   * Supported runtime discrete-ordinates reconfiguration.
   *
   * These methods update the dependent sweep, boundary, acceleration, and solver data
   * owned by the problem. Lower-level sweep chunk and solver-scheme controls remain
   * protected implementation details.
   */
  void SetSaveAngularFlux(bool save);

  void SetBoundaryOptions(const std::vector<InputParameters>& boundary_params, bool clear_existing);
  void ClearBoundarySources() override;
  BoundaryCarrier* GetBoundaryCarrier() { return boundary_carrier_.get(); }
  const BoundaryCarrier* GetBoundaryCarrier() const { return boundary_carrier_.get(); }

  /// Whether sweeps keep scalar-flux block `flux_block` in device memory.
  bool IsSweepFluxOnDevice(std::size_t flux_block) const
  {
    return sweep_flux_block_on_device_.has_value() and * sweep_flux_block_on_device_ == flux_block;
  }

  /**
   * Copy the tail of a compact device vector to the OLD delayed flux, excluding host reflectors.
   * Only available when `__OPENSN_WITH_GPU__` is defined.
   *
   * \param groupset Groupset that owns the delayed flux.
   * \param tail Delayed angular unknowns of this rank in device memory.
   */
  void ImportDeviceWGSDelayedFlux(const LBSGroupset& groupset, std::span<const double> tail);
  /**
   * Copy the NEW delayed flux to the tail of a compact device vector, excluding host reflectors.
   * Only available when `__OPENSN_WITH_GPU__` is defined.
   *
   * \param groupset Groupset that owns the delayed flux.
   * \param tail Destination for the delayed angular unknowns of this rank in device memory.
   */
  void ExportDeviceWGSDelayedFlux(const LBSGroupset& groupset, std::span<double> tail);

  /**
   * Make sweeps write scalar-flux block `block` to `flux`, a compact block in device memory, while
   * the guard exists. The host block of phi_new is then stale. Keep `flux` valid until the sweep
   * finishes.
   *
   * \param block Scalar-flux block of the groupset.
   * \param flux Destination with the size of the block.
   * \return Guard that restores the previous destination.
   * \throw std::logic_error If `flux` does not have the size of the block.
   */
  [[nodiscard]] ScopedRestore OverrideDeviceWGSSweepFlux(std::size_t block, std::span<double> flux);
  std::span<double> GetDeviceWGSSweepFlux() const { return device_wgs_sweep_flux_; }

  /**
   * Assemble source moments for the immediately following within-groupset sweep.
   *
   * Preparation and assembly are local to the rank. An uncaught error ends the run on every rank.
   * OpenSn publishes the device source only to the immediately following sweep.
   *
   * \param groupset Groupset that will consume the source.
   * \param flags Source terms to assemble.
   * \param host_source Function for source assembly on the host.
   * \param has_moment_callbacks Whether moment callbacks require host assembly.
   * \param require_host_moments Whether the caller requires host source moments.
   * \param zero_base Whether to assemble from zero. On host fallback, zero the active source block.
   * \param fission_scale Optional dimensionless fission multiplier for a zero-base request.
   */
  void AssembleSourceForSweep(const LBSGroupset& groupset,
                              SourceFlags flags,
                              const SetSourceFunction& host_source,
                              bool has_moment_callbacks,
                              bool require_host_moments,
                              bool zero_base,
                              std::optional<double> fission_scale = std::nullopt);

  /**
   * Build a scaled, lagged PI source.
   * The returned scope keeps the device base active.
   *
   * \param phi Flux moments that the source is built from.
   * \param scale Multiplier for the fission source.
   * \return Guard that ends the use of the device base.
   */
  [[nodiscard]] ScopedRestore BeginPIFissionSource(std::span<const double> phi, double scale);

  /// End device reuse when an acceleration pre-hook has changed host Q.
  void CheckPIFissionSource();

  /**
   * Prepare the device sweep of this rank. Sends the source moments that were not built on the
   * device, and clears the flux and the outflow tallies of the groupset. The sweep streams wait for
   * the source and the clears (WaitForDeviceSource); the host does not.
   *
   * \param groupset Groupset to sweep.
   */
  void PrepareDeviceSweep(const LBSGroupset& groupset);

  /**
   * Copy the finished flux to the host and mark the device outflow slice complete.
   * The flux is not copied while IsSweepFluxOnDevice() is true for its block.
   *
   * \param groupset Groupset of the finished sweep.
   */
  void FinishDeviceSweep(const LBSGroupset& groupset);

  /**
   * Copy the groupset's block of the device source moments to the current storage of that block
   * of the host source moments. GPU builds only; CPU builds do nothing. Local; for tests and
   * diagnostics of device source assembly.
   *
   * \param groupset Groupset whose source moments are copied.
   */
  void CopyDeviceSourceMomentsToHost(const LBSGroupset& groupset);

  /**
   * Make the work that is submitted to `stream` after this call start after the last
   * PrepareDeviceSweep, without a wait of the host. `waited` holds the preparation that `stream`
   * waited for last, and the call does nothing when it is current, so a sweep stream waits once
   * for each preparation. Call it before each sweep launch. GPU builds only; CPU builds do nothing.
   * Local.
   *
   * \param stream Stream of the sweep launch.
   * \param waited Last preparation that `stream` waited for, updated by the call.
   */
  void WaitForDeviceSource(caribou::Stream& stream, std::uint64_t& waited);

  /// Deterministic sweeps reconstruct their tallies in a fixed order on the host.
  bool TalliesOutflowOnDevice() const override { return not options_.deterministic_sweeps; }

  /// Copy the local device outflow tallies to the host.
  void PublishOutflowForHost() const;
  /**
   * Copy boundary data between the host and device with no sweep in progress.
   * For device CBC with reflecting boundaries, a download makes unlagged reflecting flux current.
   * The host owns the source and lagged fields. Device AAH downloads the full bank.
   * A host pointer to unlagged reflecting flux is current until the next device CBC sweep
   * of its groupset.
   * If any unlagged reflecting range is stale on the host, upload only sources and lagged OLD.
   * In other cases, upload the full bank.
   *
   * \param groupset_id Groupset ID.
   * \param host_to_device True to upload. False to download.
   * \param force Transfer data also when the problem has no reflecting boundaries.
   */
  void TransferDeviceBoundaryData(int groupset_id, bool host_to_device, bool force = false);

  /**
   * Make requested unlagged reflecting flux current on the host after a device CBC sweep.
   * Call on all ranks when the problem uses device CBC and has reflecting boundaries.
   *
   * \param groupset_id Groupset ID.
   * \param boundary_ids Boundaries to synchronize.
   */
  void SynchronizeCBCDReflectingFlux(int groupset_id, std::span<const uint64_t> boundary_ids);

  bool HasUncollidedFlux() const { return not uncollided_flux_file_.empty(); }

  /// Appends an error, ending with `reason`, for each external source: volumetric and point
  /// sources, external source moments, and incoming-flux boundaries.
  void CheckNoExternalSources(const std::string& reason, std::vector<std::string>& errors) const;

  /**
   * Adds the first-collision source of the uncollided flux, the scattering and fission sources of
   * its flux moments, to the source moments, which the within-group solves apply as a fixed source.
   * The steady-state solver calls this after it zeros the source moments. The uncollided flux is
   * read from its file one moment at a time and is not kept.
   */
  void AddFirstCollisionSourceToQMoments();

  double GetUncollidedSourceRate() const { return uncollided_source_rate_; }
  double GetUncollidedOutflowRate() const { return uncollided_outflow_rate_; }

  /**
   * Removes a previously applied uncollided scalar flux from the iterative state. Returns true when
   * flux was removed. Reads the uncollided flux file.
   *
   * \throw std::logic_error If an earlier read of the file failed partway through an update of the
   *        flux moments.
   */
  bool RemoveUncollidedFlux();

  /**
   * Adds the uncollided scalar flux to the converged collided scalar flux. Reads the uncollided
   * flux file.
   *
   * \throw std::logic_error If an earlier read of the file failed partway through an update of the
   *        flux moments.
   */
  void ComputeFluxFromUncollided();

  /**
   * Returns the local cell data that the CPU AAH sweep kernels read.
   * It is built the first time it is requested. It depends only on the mesh and the spatial
   * discretization, so it lives as long as the problem and every groupset shares it.
   */
  const AAHCellSweepData& GetAAHCellSweepData();

  /**
   * Get the mass-weighted source storage shared by host sweep chunks.
   *
   * The problem creates the storage on the first call and gives it the OpenSn thread count.
   * Host sweeps of this problem run in sequence on the calling thread. See
   * MassWeightedSourceStorage.
   *
   * \return Shared storage used by all groupsets of this problem.
   */
  std::shared_ptr<MassWeightedSourceStorage> GetMassWeightedSourceStorage();

  /**
   * Free the memory of the mass-weighted source. The next sweep that needs it allocates it again.
   *
   * \throw std::logic_error If a sweep uses it.
   */
  void FreeMassWeightedSource();

protected:
  /**
   * @name Construction and setup
   * @{
   */

  /// Factory-only constructor.
  explicit DiscreteOrdinatesProblem(const InputParameters& params);

  /// The first-collision source of an uncollided flux is passed in the source moments.
  bool SuppliesSourceMoments() const override { return HasUncollidedFlux(); }

  /// Creates the piecewise-linear discontinuous discretization.
  void InitializeSpatialDiscretization() override;

  /// Builds the sweep, acceleration, and solver data once the base runtime data is available.
  void BuildRuntimeData() override;

  /// Also rebuilds the angular-flux storage, source function, boundaries, acceleration, and
  /// solver schemes. Construction-fixed data (discretization, sweep orderings, FLUDS) is kept.
  void RebuildRuntimeObjects() override;

  /// Sets the source function of the current (steady-state or time-dependent) mode.
  void InitializeSourceFunction();

  /// Copies of a built-in callback share the same source object.
  struct BuiltinSource
  {
    std::shared_ptr<SourceFunction> function;

    void operator()(const LBSGroupset& groupset,
                    const GroupsetBlockedSpan<double>& q,
                    const GroupsetBlockedSpan<const double>& phi,
                    SourceFlags flags) const;
  };

  void InitializeBoundaries() override;

  /// Returns false if this geometry does not support time-dependent mode.
  virtual bool SupportsTimeDependentMode() const { return true; }

  /// Returns true for problem types that discretize the curvilinear angular-derivative terms and
  /// therefore accept cylindrical and spherical meshes.
  virtual bool IsCurvilinear() const { return false; }

  /// Discrete-ordinates rules. See LBSProblem::CheckConfigurationErrors.
  void CheckConfigurationErrors(std::vector<std::string>& errors) const override;

  /// CSDA rules; does nothing for problems without CSDA.
  void CheckCSDA(std::vector<std::string>& errors) const;

  /**
   * Largest accepted aliased scattering source per collision (see CheckQuadratureAliasing). Product
   * and Lebedev quadratures are either exact for a scattering order or alias it by about half a
   * unit moment or more. The error of triangular and SLDFE quadratures falls gradually with
   * refinement. The value separates the first kind for scattering that is not nearly isotropic, and
   * accepts the second kind once it is moderately refined. It is a choice, not an error bound, so
   * the quadrature still warns about any aliasing, and an option accepts more.
   */
  static constexpr double kMaxAliasedScattering = 0.1;

  /// Rejects quadratures that alias a large part of the scattering source, unless
  /// options.allow_quadrature_aliasing is set.
  void CheckQuadratureAliasing(std::vector<std::string>& errors) const;

  /// Rejects sigma_t <= 0 where an XY quadrature has a direction with no in-plane component.
  void CheckNonStreamingDirections(std::vector<std::string>& errors) const;
  /** @} */

  void PrintSimHeader() override;

  /**
   * @name Solver and sweep state
   * @{
   */

  void InitializeSolverSchemes();

  /// Warn on rank 0 if a GPU CBC sweep uses more threads than the cores that the rank may run on.
  void WarnIfGPUCBCThreadsExceedCores() const;

  /// Time-absorption scale 1/(theta dt) for the current mode, time step, and theta (0 when steady).
  double ComputeDSATimeAbsorptionScale() const;
  /**
   * Finds the volume-to-surface ratio V / S of the materials that have void groups (see
   * GetDSADiffusionCoefficient). Collective.
   */
  void BuildDSAVoidDiffusionCoefficients();
  /// Rebuild WGS/AGS solver schemes after runtime configuration changes.
  void ReinitializeSolverSchemes();

  void SetSweepChunkMode(SweepChunkMode mode);
  void ResetSweepChunkMode() { sweep_chunk_mode_.reset(); }
  void ResetMode(SweepChunkMode target_mode, double reconstruction_keff = 1.0);

  /**
   * Reconstructs lagged angular fluxes from the converged steady-state scalar flux via a
   * fixed-point iteration, holding phi/q at the converged steady-state value. Used when
   * transitioning into time-dependent mode. If no angular flux was stored, the reconstructed
   * distribution is rescaled per node and group to preserve the saved scalar flux.
   */
  void ReconstructAngularFluxFromSteadyState(double reconstruction_keff);

  void InitializeBoundaryCarrier();

  /**
   * Copy the groupset's incident boundary sources to device storage.
   * \param groupset_id ID of the groupset whose boundary sources are uploaded.
   */
  void UploadDeviceBoundarySources(int groupset_id);

  /**
   * Sort the angle indices within each angle set to match the reflected angle sets.
   *
   * A set can map to itself when all its directions are tangent to the boundary.
   *
   * \throw std::logic_error If a self-reflected direction is not tangent to every local face of its
   *        boundary.
   */
  void SortAngleSetsAngleIndices();

  void ResetBoundaryCarrier();

  /**
   * This routine initializes basic sweep datastructures that are agnostic of
   * the number of groups and essentially the groupsets. The routine rebuilds
   * the data structures i) `quadrature_unq_so_grouping_map_`,
   * ii) `quadrature_spds_map_` and iii) `quadrature_fluds_templates_map_`.
   * i) is a mapping, per quadrature, to a collection of angle-index-sets where
   * all the angles in a particular angleset share the same sweep ordering.
   * ii) is a mapping, per quadrature, to a collection of SPDSs where each
   * SPDS mirrors an angle-index-set in i)
   * iii) is again a mapping, per quadrature, to a collection of Template FLUDS
   * where each FLUDS mirrors a SPDS in ii).
   */
  void InitializeSweepDataStructures();

  /// Initializes fluds_ data structures.
  void InitFluxDataStructures(LBSGroupset& groupset);

  /// Clears all the sweep orderings for a groupset in preparation for another.
  void ResetSweepOrderings(LBSGroupset& groupset);

  /// Sets up the sweep chunk for the given discretization method.
  virtual std::shared_ptr<SweepChunk> SetSweepChunk(LBSGroupset& groupset);
  /** @} */

  /**
   * @name Restart and runtime reconfiguration
   * @{
   */

  RestartLayoutStatus CheckRestartLayout(hid_t file_id, const LBSGroupset& gs) const override;
  bool ReadProblemRestartData(hid_t file_id,
                              bool allow_transient_initialization_from_steady,
                              bool repartitioned,
                              std::optional<bool> layout) override;
  bool WriteProblemRestartData(hid_t file_id) const override;
  /// The CSDA energy slope of each cell and group, and the annihilation source of each coupling.
  std::vector<RestartCellwiseVector> GetRestartCellwiseVectors() override;
  /// Ends a mixed angular flux if the restart that was read replaced the angular flux.
  void RestartDataRead() override;
  /// Throws std::logic_error on every rank if the stored angular flux mixes two time levels on
  /// any rank. Collective.
  void CheckRestartWritable() const override;
  void ResetDerivedSolutionVectors() override;
  /// Parses one boundary-condition block into `definitions`.
  void ParseBoundaryDefinition(const InputParameters& params,
                               std::map<uint64_t, BoundaryDefinition>& definitions) const;
  void RebuildBoundaryRuntimeData();
  std::optional<std::vector<double>>
  ComputeDerivedFieldFunctionData(const std::string& xs_name) const override;

  /**
   * @name Sweep dependency data
   * @{
   */
  std::map<std::shared_ptr<AngularQuadrature>, SweepOrderGroupingInfo>
    quadrature_unq_so_grouping_map_;
  std::map<std::shared_ptr<AngularQuadrature>, std::vector<std::shared_ptr<SPDS>>>
    quadrature_spds_map_;
  std::map<std::shared_ptr<AngularQuadrature>, std::vector<std::unique_ptr<FLUDSCommonData>>>
    quadrature_fluds_commondata_map_;

  const std::string sweep_type_;
  /// Time-absorption scale 1/(theta dt) of the current DSA operators (0 when steady).
  double dsa_time_absorption_scale_ = 0.0;
  /// V / S of the materials that had void groups when the runtime objects were built (see
  /// GetDSADiffusionCoefficient).
  std::map<const MultiGroupXS*, double> dsa_void_length_;
  /** @} */

  /**
   * @name Boundary data
   * @{
   */
  BoundaryBank boundary_bank_;
  std::map<uint64_t, std::shared_ptr<SweepBoundary>> sweep_boundaries_;
  std::map<uint64_t, BoundaryDefinition> boundary_definitions_;
  std::shared_ptr<BoundaryCarrier> boundary_carrier_ = nullptr;
  bool boundary_runtime_data_initialized_ = false;
  bool has_reflecting_boundaries_ = false;
  bool has_time_dependent_boundaries_ = false;
  /// Boundary IDs of the mesh on all ranks; fixed by the mesh, so computed once.
  std::set<std::uint64_t> global_boundary_ids_;
  /** @} */

  /**
   * @name Sweep size metadata
   * @{
   */
  /// Max level size.
  std::size_t max_level_size_ = 0;
  /// Max angle-set size.
  std::size_t max_angleset_size_ = 0;
  /// Max group-set size.
  unsigned int max_groupset_size_ = 0;
  /// Angular flux. Created in BuildRuntimeData; CPU or GPU storage by use_gpus_.
  std::unique_ptr<PsiLocalStorage> psi_new_local_;
  std::vector<double> phi_e_new_local_;
  std::vector<CSDAAnnihilation> csda_annihilations_;
  std::vector<std::vector<double>> csda_annihilation_source_;
  std::optional<SweepChunkMode> sweep_chunk_mode_;
  std::string uncollided_flux_file_;
  /// Cross sections the uncollided flux was computed with.
  BlockID2XSMap uncollided_xs_map_;
  /// Transport mode the uncollided flux file was loaded in.
  bool uncollided_adjoint_ = false;
  double uncollided_source_rate_ = 0.0;
  double uncollided_outflow_rate_ = 0.0;
  bool uncollided_flux_applied_ = false;
  /// Whether a read of the uncollided flux failed after it changed some flux moments.
  bool uncollided_flux_partial_ = false;
  bool adjoint_solution_reoriented_ = false;
  /// Whether the stored angular flux mixes two time levels. See IsAngularFluxMixed().
  bool angular_flux_mixed_ = false;
  /**
   * Whether the restart being read set the angular flux of every groupset on every rank. The
   * marker of a mixed angular flux is cleared only once the whole read succeeded.
   */
  bool restart_replaced_angular_flux_ = false;
  /// First face-node slot of each boundary face, keyed by (cell local id, face index).
  std::map<std::pair<std::uint32_t, unsigned int>, std::size_t> boundary_inflow_slots_;
  /// Per groupset, the boundary inflow at each face-node slot, direction, and group.
  std::vector<std::vector<double>> boundary_inflow_;
  /// The type of every boundary in the solve that recorded boundary_inflow_, keyed by boundary ID.
  std::map<uint64_t, LBSBoundaryType> boundary_inflow_types_;
  /// Whether boundary_inflow_ is at the time of the stored angular flux.
  bool boundary_inflow_at_solution_time_ = true;
  /// See GetCachedSurfaceSelections().
  std::vector<std::shared_ptr<const SurfaceSelection>> surface_selections_;
  std::shared_ptr<AGSLinearSolver> ags_solver_;
  std::vector<std::shared_ptr<WGSContext>> wgs_contexts_;
  std::vector<std::shared_ptr<LinearSolver>> wgs_solvers_;
  /** @} */

  /// Cell data of the CPU AAH sweep kernels, see GetAAHCellSweepData().
  std::unique_ptr<AAHCellSweepData> aah_cell_sweep_data_;
  /// Storage of the mass-weighted source, see GetMassWeightedSourceStorage().
  std::shared_ptr<MassWeightedSourceStorage> mass_weighted_source_storage_;

  void InitializeFCS();

private:
  /// Scalar-flux block that sweeps keep in device memory, if any.
  std::optional<std::size_t> sweep_flux_block_on_device_;
  /// Device storage of the block in sweep_flux_block_on_device_.
  std::span<double> device_wgs_sweep_flux_;

  /// Adds `sign` times the uncollided flux to the scalar flux. Reads the uncollided flux file.
  /// Throws if an earlier read of the uncollided flux left the flux moments partly updated.
  void CheckUncollidedFluxComplete() const;
  void AddUncollidedFluxToPhi(double sign);

  /**
   * Adds the first-collision source of groups `first_group` to `first_group + destination.size() -
   * 1` at a node of the local cell `cell_local_id`, for flux moment `moment`, to `destination`,
   * indexed by group relative to `first_group`. `uncollided` holds the uncollided flux of every
   * group at that node and moment.
   */
  void AddFirstCollisionSource(std::uint64_t cell_local_id,
                               unsigned int moment,
                               std::span<const double> uncollided,
                               unsigned int first_group,
                               std::span<double> destination) const;

  struct PendingSweepRebuild;
  /// Boundary types and delayed flux saved across a sweep rebuild.
  std::unique_ptr<PendingSweepRebuild> pending_sweep_rebuild_;

  /**
   * Assemble supported source terms on the device.
   * \param groupset Destination groupset.
   * \param flags Source terms to assemble.
   * \param source Source function that supplies the source representation and settings.
   * \param zero_base Whether to start with a zero source base.
   * \param fission_scale Multiplier for fission production.
   * \return True if assembly uses the device path.
   */
  bool TryDeviceSource(const LBSGroupset& groupset,
                       SourceFlags flags,
                       SourceFunction& source,
                       bool zero_base,
                       double fission_scale);
  /**
   * Install the device fission base for a power iteration.
   * \param phi Input flux moments for the fission base.
   * \param scale Multiplier for the fission source.
   * \return Guard that clears the active base on destruction.
   */
  ScopedRestore BeginDevicePIFissionSource(std::span<const double> phi, double scale);

  /**
   * @name Angular flux field-function helpers
   * @{
   */

  std::string
  MakeAngularFieldFunctionName(size_t groupset_id, unsigned int group, size_t angle) const;
  std::vector<double>
  ComputeAngularFieldFunctionData(size_t groupset_id, unsigned int group, size_t angle) const;

  /// Returns the outward normal of boundary `bid`, or std::nullopt if its faces on all ranks do not
  /// share one normal. Collective.
  std::optional<Vector3> ComputeReflectingBoundaryNormal(uint64_t bid) const;

  void UpdateAAHD_FLUDSCommonDataWithBoundary();
  std::shared_ptr<FLUDS> CreateAAHD_FLUDS(unsigned int num_groups,
                                          std::size_t num_angles,
                                          const FLUDSCommonData& common_data);
  std::shared_ptr<AngleSet>
  CreateAAHD_AngleSet(size_t id,
                      const LBSGroupset& groupset,
                      const SPDS& spds,
                      std::shared_ptr<FLUDS>& fluds,
                      std::vector<size_t>& angle_indices,
                      std::map<uint64_t, std::shared_ptr<SweepBoundary>>& boundaries,
                      int maximum_message_size,
                      const SweepCommunicator& sweep_communicator) const;
  /// Creates the device AAH sweep chunk, the time-dependent one if `time_dependent`.
  std::shared_ptr<SweepChunk> CreateAAHD_SweepChunk(LBSGroupset& groupset, bool time_dependent);

  std::shared_ptr<FLUDS> CreateCBCD_FLUDS(std::size_t num_groups,
                                          std::size_t num_angles,
                                          const FLUDSCommonData& common_data);

  std::shared_ptr<AngleSet>
  CreateCBCD_AngleSet(size_t id,
                      const LBSGroupset& groupset,
                      const SPDS& spds,
                      std::shared_ptr<FLUDS>& fluds,
                      std::vector<size_t>& angle_indices,
                      std::map<uint64_t, std::shared_ptr<SweepBoundary>>& boundaries,
                      const SweepCommunicator& sweep_communicator);
  /**
   * Create the GPU cell-by-cell sweep chunk.
   * \param groupset Groupset that owns the sweep.
   * \param time_dependent Whether to use the time-dependent transport equation.
   * \return Sweep chunk for the requested groupset and equation.
   */
  std::shared_ptr<SweepChunk> CreateCBCDSweepChunk(LBSGroupset& groupset, bool time_dependent);

  /**
   * Configures the angular-flux storage for the current angle sets and allocates or releases each
   * groupset's angular flux for the current mode and options. Runs after the angle sets
   * exist and, on GPUs, after SortAngleSetsAngleIndices has ordered them.
   */
  void UpdateAngularFluxStorage();
  void TransformAdjointSolutionOrientation();
  void UpdateAngularFluxFieldFunction(FieldFunctionGridBased& ff,
                                      size_t groupset_id,
                                      unsigned int group,
                                      size_t angle);
  /** @} */

public:
  /**
   * @name Factory interface
   * @{
   */

  static InputParameters GetInputParameters();
  static InputParameters GetBoundaryOptionsBlock();
  static std::shared_ptr<DiscreteOrdinatesProblem> Create(const ParameterBlock& params);
  /** @} */
};

} // namespace opensn
