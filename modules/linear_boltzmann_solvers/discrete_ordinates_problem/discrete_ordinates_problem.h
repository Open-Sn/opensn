// SPDX-FileCopyrightText: 2024 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#pragma once

#include "modules/linear_boltzmann_solvers/lbs_problem/lbs_problem.h"
#include "framework/simd/simd_allocator.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep/boundary/boundary_definition.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep/boundary/boundary_bank.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep_chunks/sweep_chunk.h"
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
class DeviceSource;
class SourceFunction;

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
   * Return the number of host threads that sweep setup uses on this rank.
   *
   * \return The `sweep_setup_threads` option, or the OpenSn thread count (`OPENSN_NUM_THREADS`,
   * at least 1) when the option is 0.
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

  /// Reject a sweep while the runtime needs a successful rebuild.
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
   * Saves the within-group iteration limit and residual tolerance of every groupset and the
   * across-groupset iteration limit. The returned guard restores them when destroyed. Solvers hold
   * it while acceleration methods change these settings, so that the settings outlive neither the
   * solve nor an exception.
   */
  [[nodiscard]] ScopedRestore PreserveTransportSolveSettings();

  WGSContext& GetWGSContext(int groupset_id);
  /** @} */

  /**
   * Internal angular-flux state access.
   *
   * These mutable references are used by sweep chunks, transient solvers, acceleration,
   * restart I/O, and angular-flux I/O. User-facing Python APIs expose copies or field
   * functions rather than mutable access to this storage. The problem owns the aligned vectors.
   * A runtime rebuild can invalidate their element pointers.
   */
  /// Read/write access to newest updated angular flux vector.
  std::vector<SimdVector<double>>& GetPsiNewLocal();

  /// Read access to newest updated angular flux vector.
  const std::vector<SimdVector<double>>& GetPsiNewLocal() const;

  /// Borrow the problem's previous angular flux, by groupset, for reading and writing.
  std::vector<SimdVector<double>>& GetPsiOldLocal();

  /// Borrow the problem's previous angular flux, by groupset, for reading.
  const std::vector<SimdVector<double>>& GetPsiOldLocal() const;

  /// Read/write access to cellwise scalar CSDA slope moments \phi_{E,g}.
  std::vector<double>& GetPhiENewLocal();

  /// Read access to cellwise scalar CSDA slope moments \phi_{E,g}.
  const std::vector<double>& GetPhiENewLocal() const;

  void ZeroPsi();
  void ZeroPhiE();

  bool SaveAngularFluxEnabled() const { return options_.save_angular_flux; }

  size_t GetMaxLevelSize() const;

  size_t GetMaxGroupsetSize() const;

  size_t GetMaxAngleSetSize() const;

  /// Copy psi_new to psi_old
  void UpdatePsiOld();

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
   * boundary. Solvers call it when a solve completes, before an adjoint solution is reoriented, so
   * the record is indexed by sweep direction and holds the values of that solve whatever the
   * boundaries are changed to afterward. Does nothing without a stored angular flux. Local.
   */
  void RecordBoundaryInflow();

  /// Discards the boundary inflow record. Called whenever the stored angular flux is replaced.
  void ClearBoundaryInflow();

  /// Whether the stored angular flux has the boundary inflow record of the solve that produced it.
  bool HasBoundaryInflow() const { return not boundary_inflow_.empty(); }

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

  struct DeviceSweepDestination
  {
    DeviceOutflowSlice outflow;
    double* phi_to_clear = nullptr;
  };
  using SweepPreparation = std::function<DeviceSweepDestination(bool source_on_device)>;

  /**
   * Assemble source moments for the immediately following within-groupset sweep.
   *
   * The GPU path is collective. Ranks agree on errors from local preparation and source
   * assembly before sweep communication. OpenSn publishes the device source only to the
   * immediately following sweep.
   *
   * \param groupset Groupset that will consume the source.
   * \param flags Source terms to assemble.
   * \param host_source Function for source assembly on the host.
   * \param has_moment_callbacks Whether moment callbacks require host assembly.
   * \param require_host_moments Whether the caller requires host source moments.
   * \param prepare Callback that prepares the device sweep and returns its output destinations.
   *        Its argument states whether the source is assembled on the device.
   * \param zero_base Whether to assemble from zero. On host fallback, zero the active source block.
   * \param fission_scale Optional dimensionless fission multiplier for a zero-base request.
   */
  void AssembleSourceForSweep(const LBSGroupset& groupset,
                              SourceFlags flags,
                              const SetSourceFunction& host_source,
                              bool has_moment_callbacks,
                              bool require_host_moments,
                              const SweepPreparation& prepare,
                              bool zero_base,
                              std::optional<double> fission_scale = std::nullopt);

  /// Build a scaled, lagged PI source. The returned scope keeps the device base active.
  [[nodiscard]] ScopedRestore BeginPIFissionSource(std::span<const double> phi, double scale);

  /// End device reuse when an acceleration pre-hook has changed host Q.
  void CheckPIFissionSource();

  /// Reject invalid group endpoints or a mismatch with the cached sweep width.
  void ValidateDeviceSweepGroupset(const LBSGroupset& groupset) const;

  /// Prepare device sweep inputs locally after validating the groupset inside error agreement.
  DeviceSweepDestination PrepareDeviceSweep(const LBSGroupset& groupset, bool source_on_device);

  /// Copy the finished flux to the host and mark the device outflow slice complete.
  void FinishDeviceSweep(const LBSGroupset& groupset);

  /**
   * Copies the groupset's block of the device source moments to the current storage of that block
   * of the host source moments. GPU builds only; CPU builds do nothing. Local; for tests and
   * diagnostics of device source assembly.
   */
  void CopyDeviceSourceMomentsToHost(const LBSGroupset& groupset);

  /**
   * Device copy of phi_old that the device source reads, in the flux-moment layout (block b at
   * GetFluxMomentLayout().GetBlockOffset(b)). Allocated on the first call. GPU builds only.
   */
  double* GetDevicePhiOld();

  /**
   * Content token of block `block` of GetDevicePhiOld(): the
   * GroupsetBlockedVector::GetBlockRevision value of the host content that the device block equals,
   * or 0 when unknown. The device source sends a phi_old block only when the host block token
   * differs or is 0.
   */
  std::uint64_t GetDevicePhiOldRevision(std::size_t block) const;

  /**
   * Sets the content token of block `block` of GetDevicePhiOld(). Call it after a device-side write
   * of the block, with the token of the host content that the block then equals, or 0.
   */
  void SetDevicePhiOldRevision(std::size_t block, std::uint64_t revision);

  /**
   * Makes the work that is submitted to `stream` after this call start after the last device
   * source evaluation, without a wait of the host. `waited` holds the evaluation that `stream`
   * waited for last, and the call does nothing when it is current, so a sweep stream waits once
   * for each evaluation. Call it before each sweep launch. GPU builds only; CPU builds do nothing.
   * Local.
   */
  void WaitForDeviceSource(caribou::Stream& stream, std::uint64_t& waited);

  /// Deterministic sweeps reconstruct their tallies in a fixed order on the host.
  bool TalliesOutflowOnDevice() const override { return not options_.deterministic_sweeps; }

  /// Publish local outflow tallies and agree transfer errors before collective host work.
  void PublishOutflowForHost() const;
  /**
   * Copy boundary data between the host and device with no sweep in progress.
   * For device CBC with reflecting boundaries, a download makes unlagged reflecting flux current.
   * The host owns the source and lagged fields. Device AAH downloads the full bank.
   * A host pointer to unlagged reflecting flux is current until the next device CBC sweep
   * of its groupset.
   * If any unlagged reflecting range is stale on the host, upload only sources and lagged OLD.
   * In other cases, upload the full bank.
   * \param groupset_id Groupset ID.
   * \param host_to_device True to upload. False to download.
   * \param force Transfer data also when the problem has no reflecting boundaries.
   */
  void TransferDeviceBoundaryData(int groupset_id, bool host_to_device, bool force = false);

  /**
   * Make requested unlagged reflecting flux current on the host after a device CBC sweep.
   * Call on all ranks when the problem uses device CBC and has reflecting boundaries.
   * \param groupset_id Groupset ID.
   * \param boundary_ids Boundaries to synchronize.
   */
  void SynchronizeCBCDReflectingFlux(int groupset_id, std::span<const uint64_t> boundary_ids);

  bool HasUncollidedFlux() const { return not uncollided_flux_file_.empty(); }

  /// Appends an error, ending with `reason`, for each external source: volumetric and point
  /// sources, external source moments, and incoming-flux boundaries.
  void CheckNoExternalSources(const std::string& reason, std::vector<std::string>& errors) const;

  const std::vector<double>& GetFirstCollisionSourceMoments() const
  {
    return first_collision_source_moments_local_;
  }

  double GetUncollidedSourceRate() const { return uncollided_source_rate_; }
  double GetUncollidedOutflowRate() const { return uncollided_outflow_rate_; }

  /// Removes a previously applied uncollided scalar flux from the iterative state.
  /// Returns true when flux was removed.
  bool RemoveUncollidedFlux();

  /// Adds the uncollided scalar flux to the converged collided scalar flux.
  void ComputeFluxFromUncollided();

  /**
   * Returns the local cell data that the CPU AAH sweep kernels read.
   * It is built the first time it is requested. It depends only on the mesh and the spatial
   * discretization, so it lives as long as the problem and every groupset shares it.
   */
  const AAHCellSweepData& GetAAHCellSweepData();

  /**
   * Returns the storage of the mass-weighted source that the host sweep chunks share.
   * The problem makes it at the first call. The host sweeps of the problem run one at a time on
   * the calling thread. Thus one storage, sized for the largest groupset, serves all groupsets.
   * See MassWeightedSourceStorage.
   */
  std::shared_ptr<MassWeightedSourceStorage> GetMassWeightedSourceStorage();

protected:
  /**
   * @name Construction and setup
   * @{
   */

  /// Factory-only constructor.
  explicit DiscreteOrdinatesProblem(const InputParameters& params);

  /// Creates the piecewise-linear discontinuous discretization.
  void InitializeSpatialDiscretization() override;

  /// Builds the sweep, acceleration, and solver data once the base runtime data is available.
  void BuildRuntimeData() override;

  /// Also rebuilds the angular-flux storage, source function, boundaries, acceleration, and
  /// solver schemes. Construction-fixed data (discretization, sweep orderings, FLUDS) is kept.
  void RebuildRuntimeObjects() override;

  /// Sets the source function of the current (steady-state or time-dependent) mode.
  void InitializeSourceFunction();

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

  /// Rejects sigma_t <= 0 where an XY quadrature has a direction with no in-plane component.
  void CheckNonStreamingDirections(std::vector<std::string>& errors) const;
  /** @} */

  void PrintSimHeader() override;

  /**
   * @name Solver and sweep state
   * @{
   */

  void InitializeSolverSchemes();

  /// Time-absorption scale 1/(theta dt) for the current mode, time step, and theta (0 when steady).
  double ComputeDSATimeAbsorptionScale() const;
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

  void UploadDeviceBoundarySources(int groupset_id);

  /**
   * Sort the angle indices within each angle set to match the reflected angle sets.
   *
   * A set can map to itself when all its directions are tangent to the boundary.
   *
   * \return Largest absolute cosine with a local face normal for a self-reflected direction.
   *         Zero if the rank has no such faces or directions.
   */
  double SortAngleSetsAngleIndices();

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

  bool ReadProblemRestartData(hid_t file_id,
                              bool allow_transient_initialization_from_steady,
                              bool repartitioned) override;
  bool WriteProblemRestartData(hid_t file_id) const override;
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
  /// Angular flux of each groupset. Each vector starts on a SIMD-width boundary.
  std::vector<SimdVector<double>> psi_new_local_;
  std::vector<SimdVector<double>> psi_old_local_;
  std::vector<double> phi_e_new_local_;
  std::optional<SweepChunkMode> sweep_chunk_mode_;
  std::string uncollided_flux_file_;
  /// Cross sections the uncollided flux was computed with.
  BlockID2XSMap uncollided_xs_map_;
  /// Transport mode the uncollided flux file was loaded in.
  bool uncollided_adjoint_ = false;
  std::vector<double> uncollided_flux_moments_local_;
  std::vector<double> first_collision_source_moments_local_;
  double uncollided_source_rate_ = 0.0;
  double uncollided_outflow_rate_ = 0.0;
  bool uncollided_flux_applied_ = false;
  bool adjoint_solution_reoriented_ = false;
  /// First face-node slot of each boundary face, keyed by (cell local id, face index).
  std::map<std::pair<std::uint32_t, unsigned int>, std::size_t> boundary_inflow_slots_;
  /// Per groupset, the boundary inflow at each face-node slot, direction, and group.
  std::vector<std::vector<double>> boundary_inflow_;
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
  bool sweep_rebuild_incomplete_ = false;

  bool TryDeviceSource(const LBSGroupset& groupset,
                       SourceFlags flags,
                       SourceFunction& source,
                       const SweepPreparation& prepare,
                       bool zero_base,
                       double fission_scale);
  ScopedRestore BeginDevicePIFissionSource(std::span<const double> phi, double scale);
  /// Copies the swept flux of the groupset to the device copy of phi_old (see GetDevicePhiOld).
  void CaptureDeviceSweptFlux(const LBSGroupset& groupset);
  std::shared_ptr<DeviceSource> device_source_;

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
  std::shared_ptr<SweepChunk> CreateAAHD_SweepChunk(LBSGroupset& groupset);

  std::shared_ptr<FLUDS> CreateCBCD_FLUDS(std::size_t num_groups,
                                          std::size_t num_angles,
                                          const FLUDSCommonData& common_data,
                                          const SpatialDiscretization& sdm);

  std::shared_ptr<AngleSet>
  CreateCBCD_AngleSet(size_t id,
                      const LBSGroupset& groupset,
                      const SPDS& spds,
                      std::shared_ptr<FLUDS>& fluds,
                      std::vector<size_t>& angle_indices,
                      std::map<uint64_t, std::shared_ptr<SweepBoundary>>& boundaries,
                      const SweepCommunicator& sweep_communicator);
  std::shared_ptr<SweepChunk> CreateCBCDSweepChunk(LBSGroupset& groupset);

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
