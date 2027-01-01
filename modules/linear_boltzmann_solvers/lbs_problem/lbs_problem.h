// SPDX-FileCopyrightText: 2024 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#pragma once

#include "modules/problem.h"
#include "modules/linear_boltzmann_solvers/lbs_problem/compute/lbs_compute.h"
#include "modules/linear_boltzmann_solvers/lbs_problem/groupset/lbs_groupset.h"
#include "modules/linear_boltzmann_solvers/lbs_problem/outflow/outflow_bank.h"
#include "modules/linear_boltzmann_solvers/lbs_problem/source_functions/source_flags.h"
#include "modules/linear_boltzmann_solvers/lbs_problem/point_source/point_source.h"
#include "modules/linear_boltzmann_solvers/lbs_problem/volumetric_source/volumetric_source.h"
#include "modules/linear_boltzmann_solvers/lbs_problem/lbs_structs.h"
#include "modules/linear_boltzmann_solvers/lbs_problem/lbs_view.h"
#include "modules/linear_boltzmann_solvers/lbs_problem/flux_moment_layout.h"
#include "modules/linear_boltzmann_solvers/lbs_problem/groupset_blocked_vector.h"
#include "framework/math/spatial_discretization/spatial_discretization.h"
#include "framework/mesh/mesh/mesh.h"
#include "framework/math/linear_solver/linear_solver.h"
#include "framework/math/spatial_discretization/finite_element/unit_cell_matrices.h"
#include "framework/math/geometry.h"
#include "framework/utils/hdf_utils.h"
#include <cstdint>
#include <memory>
#include <utility>
#include <petscksp.h>
#include <chrono>
#include <functional>
#include <optional>
#include <string>
#include <span>

namespace opensn
{

class SweepCommunicator;
class GridFaceHistogram;
class FieldFunctionGridBased;
class TotalXSCarrier;
class OutflowCarrier;
class MeshCarrier;
class MaterialSourceCarrier;
template <typename T>
class DeviceVectorMirror;

/// Result of comparing the angular layout of one groupset in a restart file with the problem.
enum class RestartLayoutStatus : unsigned int
{
  NO_DATA = 0,    ///< The file holds no angular data for the groupset.
  UNVERIFIED = 1, ///< The file holds angular data but no layout, as in older files.
  MATCHES = 2,
  DIFFERS = 3
};

/// Throws std::invalid_argument listing `errors`, if there are any, prefixed by `name`.
void ThrowConfigurationErrors(const std::string& name, const std::vector<std::string>& errors);

/**
 * Base class for all Linear Boltzmann Solvers.
 *
 * Problems are created only through their static Create(), which constructs the problem (the
 * constructor only parses input) and passes it to Build(), so public methods operate on a fully
 * built and validated problem:
 *
 *   return Build(std::shared_ptr<T>(new T(MakeInputParameters<T>("T", params))));
 */
class LBSProblem : public Problem, public std::enable_shared_from_this<LBSProblem>
{
public:
  using RestartDataHook = std::function<bool(hid_t)>;

  /// Construction and lifetime.
  LBSProblem(const LBSProblem&) = delete;

  LBSProblem& operator=(const LBSProblem&) = delete;

  ~LBSProblem() override;

  /// Time and adjoint-mode controls.
  /// Returns a constant reference to the solver options.
  const LBSOptions& GetOptions() const;

  /// Returns simulation time in seconds for time dependent problems.
  double GetTime() const;

  /// Sets simulation time in seconds for time dependent problems.
  virtual void SetTime(double time);

  /// Sets dt.
  void SetTimeStep(double dt);

  /// Returns dt.
  double GetTimeStep() const;

  /// Sets theta for time discretization.
  void SetTheta(double theta);

  /// Returns theta for time discretization.
  double GetTheta() const;

  /// Returns true if the problem is currently in time-dependent mode.
  virtual bool IsTimeDependent() const;

  /// Set the problem to time-dependent mode.
  virtual void SetTimeDependentMode();

  /// Set the problem to steady-state mode.
  virtual void SetSteadyStateMode();

  /**
   * Toggle forward/adjoint transport mode.
   *
   * If the requested mode differs from the current mode, this performs a
   * mode-transition reset. Materials are reinitialized in the selected mode.
   * Point and volumetric sources, source moments, and the boundary sources
   * (isotropic and arbitrary boundaries, which become vacuum) are cleared. Vacuum and reflecting
   * boundaries are kept because they mean the same in both modes. Solution
   * vectors are zeroed, and a warning naming what must be reapplied is logged on
   * rank 0. Adjoint mode is supported only for Cartesian geometries. Collective.
   */
  void SetAdjoint(bool adjoint = true);

  /// Set the problem to forward mode.
  void SetForward();

  /// Returns true if the problem is in adjoint mode.
  bool IsAdjoint() const;

  /// Throws std::invalid_argument listing every rule the problem violates. Collective; not callable
  /// from a constructor.
  void ValidateConfiguration() const;

  /// Returns true once Create() has built the problem.
  bool IsBuilt() const { return built_; }

  /**
   * Supported solution-vector operations. Those on phi and the source moments act on the whole
   * owned vectors and throw std::logic_error while a block is redirected (see
   * GroupsetBlockedVector). The SetFrom operations throw std::invalid_argument unless the input is
   * a whole vector in the flux-moment layout, with FluxMomentLayout::GetStorageSize() entries.
   * They copy the block entries and preserve the existing padding.
   */
  void ZeroPhi();
  /**
   * Number of times the scalar flux was reset to zero by ZeroPhi(), for example by SetAdjoint() or
   * by a transient solver that starts from a zero state. A solver that holds an initial guess in
   * the problem compares it to tell whether the guess is still there.
   */
  std::uint64_t GetNumSolutionResets() const { return num_solution_resets_; }
  void CopyPhiNewToOld();
  void SetPhiOldFrom(std::span<const double> phi_old);
  void SetPhiNewFrom(std::span<const double> phi_new);
  void SetPrecursorsOldFrom(const std::vector<double>& precursors_old);
  void ScalePhiOld(double factor);
  void ScalePhiNew(double factor);
  /// These write the host source moments, so the next sweep uploads them, even if a source block
  /// was built on the device (see TakeSourceBlockOnDevice).
  void ZeroQMoments();
  void ScaleQMoments(double factor);
  void SetQMomentsFrom(std::span<const double> q_moments);
  void ScalePrecursors(double factor);
  void ZeroPrecursors();
  void ZeroExtSrcMoments();
  void ScaleExtSrcMoments(double factor);

  /// Problem metadata and immutable access.
  GeometryType GetGeometryType() const;

  /// Returns the number of moments for the solver.
  unsigned int GetNumMoments() const;

  unsigned int GetMaxCellDOFCount() const;

  unsigned int GetMinCellDOFCount() const;

  bool UseGPUs() const;

  /// Returns the number of groups for the solver.
  unsigned int GetNumGroups() const;

  /// Returns the scattering order for the solver.
  unsigned int GetScatteringOrder() const;

  /// Returns the number of precursors for the solver.
  unsigned int GetNumPrecursors() const;

  /// Returns the maximum number of precursors defined on any material.
  unsigned int GetMaxPrecursorsPerMaterial() const;

  const std::vector<LBSGroupset>& GetGroupsets() const;
  LBSGroupset& GetGroupset(size_t groupset_id);
  const LBSGroupset& GetGroupset(size_t groupset_id) const;
  size_t GetNumGroupsets() const;

  /**
   * Problem runtime reconfiguration.
   *
   * These collective methods validate changes and refresh dependent runtime data. Other mutable
   * accessors support solvers and low-level I/O, not general reconfiguration.
   */
  /**
   * Replaces (`clear_existing`) or extends the point sources with `sources`.
   *
   * Every new source is initialized for this problem, the resulting list is validated, and only
   * then is it committed, so a rejected call leaves the problem's sources unchanged. The source
   * objects themselves stay initialized for this problem. Collective.
   */
  void SetPointSources(const std::vector<std::shared_ptr<PointSource>>& sources,
                       bool clear_existing);

  /// Adds a point source to the solver. See SetPointSources().
  void AddPointSource(std::shared_ptr<PointSource> point_source);

  /// Clears all the point sources from the solver. See SetPointSources().
  void ClearPointSources();

  /// Constant accessor to the list of point sources.
  const std::vector<std::shared_ptr<PointSource>>& GetPointSources() const;

  /// Replaces (`clear_existing`) or extends the volumetric sources with `sources`, as
  /// SetPointSources() does for point sources. Collective.
  void SetVolumetricSources(const std::vector<std::shared_ptr<VolumetricSource>>& sources,
                            bool clear_existing);

  /// Adds a volumetric source to the solver. See SetVolumetricSources().
  void AddVolumetricSource(std::shared_ptr<VolumetricSource> volumetric_source);

  /// Clears all the volumetric sources from the solver. See SetVolumetricSources().
  void ClearVolumetricSources();

  /// Constant accessor to the list of volumetric sources.
  const std::vector<std::shared_ptr<VolumetricSource>>& GetVolumetricSources() const;

  /**
   * Removes the boundary sources (isotropic and arbitrary boundaries), so those boundaries become
   * vacuum. Vacuum and reflecting boundaries are kept. Collective.
   */
  virtual void ClearBoundarySources() = 0;

  /// Returns a reference to the map of material ids to XSs.
  const BlockID2XSMap& GetBlockID2XSMap() const;

  /// Replaces the map of block ids to XSs and refreshes material data.
  void SetBlockID2XSMap(const BlockID2XSMap& xs_map);

  /**
   * Returns the particle species of each group of the problem, resolved from the materials when
   * they are initialized (see ResolveParticleTypes). Every entry is ParticleType::UNKNOWN when no
   * material has particle types.
   */
  const std::vector<ParticleType>& GetParticleTypes() const { return particle_types_; }

  /**
   * Resolves the particle species of each of the num_groups groups from the materials of xs_map,
   * using the first num_groups entries of each material's particle types; the entries of groups
   * beyond them are ignored. Materials without particle types, and unknown entries, do not
   * override a known species. Throws std::invalid_argument when two materials assign different
   * known species to a group, or when a material with a known species has fewer entries than
   * num_groups.
   */
  static std::vector<ParticleType> ResolveParticleTypes(const BlockID2XSMap& xs_map,
                                                        unsigned int num_groups);

  /**
   * Checks that the particle species of the groups (see GetParticleTypes) still match the
   * materials. A material reloaded in place after the problem was initialized can change its
   * particle types without refreshing the problem's map, so the map is resolved again from the
   * materials; a reload that keeps every species passes. Throws std::invalid_argument when the
   * resolved map differs, naming the first group whose species changed with its old and new
   * species, or when the materials no longer resolve to a map, reporting the error of the
   * resolution, or when a material without particle types breaks the rules of
   * CheckUntypedMaterials for the map. It also throws when the problem's map does not have one
   * entry per group, which is the case before the map is built from the problem's materials.
   * Every reader of the problem's map after initialization calls it first, and a discrete ordinates
   * solver calls it before each solve.
   * Collective: a failure on any rank is raised on every rank with the error of the lowest failing
   * rank (see RunWithCollectiveErrors); it costs one reduction when no rank fails.
   */
  void CheckParticleTypesCurrent() const;

  /**
   * In a problem whose map particle_types (see ResolveParticleTypes) has a known species, a
   * material without particle types must have no fission data in a group of the map whose species
   * is known and not neutron (see MultiGroupXS::CheckFissionData), and must not transfer particles
   * between groups of different species (an unknown entry of the map is a species of its own): an
   * absorption inferred without particle types subtracts such a transfer as scattering, where the
   * species of the map make it a loss of the sending species. The rule applies whether or not the
   * absorption was given, which a material does not record. Throws
   * std::invalid_argument for the first such material, at its first such fission value, else at
   * its first such nonzero zeroth-moment transfer.
   */
  static void CheckUntypedMaterials(const BlockID2XSMap& xs_map,
                                    const std::vector<ParticleType>& particle_types);

  /// Obtains a reference to the grid.
  std::shared_ptr<Mesh> GetGrid() const;

  /// Low-level device/runtime carriers used by solver components.
  TotalXSCarrier* GetTotalXSCarrier() { return total_xs_carrier_.get(); }
  const TotalXSCarrier* GetTotalXSCarrier() const { return total_xs_carrier_.get(); }

  /**
   * Return whether sweep kernels accumulate into the device outflow bank.
   * \return True unless a derived problem tallies the outflow on the host.
   */
  virtual bool TalliesOutflowOnDevice() const { return true; }

  OutflowCarrier* GetOutflowCarrier() { return outflow_carrier_.get(); }
  const OutflowCarrier* GetOutflowCarrier() const { return outflow_carrier_.get(); }

  MeshCarrier* GetMeshCarrier() { return mesh_carrier_.get(); }
  const MeshCarrier* GetMeshCarrier() const { return mesh_carrier_.get(); }

  /**
   * Sets the groupset's block of the device copy of the source moments to its initial values plus
   * the sources of `terms` computed from `phi` on the GPU, when the GPU supports them, and marks
   * that block current on the device so the next sweep does not upload the host block. The initial
   * values are `initial_block` (host) or `initial_block_device` (device), or zero without either.
   * `own_block_device`, if given, is a device copy of the groupset's block of `phi`. Returns false,
   * changing nothing, when GPUs are not used or the GPU does not support `terms`.
   */
  bool BuildSourceMomentsOnDevice(const LBSGroupset& groupset,
                                  const GroupsetBlockedSpan<const double>& phi,
                                  SourceFlags terms,
                                  const double* own_block_device = nullptr,
                                  std::span<const double> initial_block = {},
                                  const double* initial_block_device = nullptr) const;

  /// Whether BuildSourceMomentsOnDevice computes `terms` on the GPU.
  bool SupportsDeviceSourceMoments(SourceFlags terms) const;

  /// Whether the device copy of source-moment block `block` is newer than the host block, and
  /// clears that state.
  bool TakeSourceBlockOnDevice(std::size_t block) const;

  /// Whether the device copy of source-moment block `block` is newer than the host block.
  bool IsSourceBlockOnDevice(std::size_t block) const { return source_block_on_device_ == block; }

  /// The first entry of source-moment block `block` in device memory, or null without GPUs.
  const double* GetSourceBlockDevicePtr(std::size_t block) const;

  DeviceVectorMirror<double>* GetSourceMomentsPinner() { return source_pinner_.get(); }
  const DeviceVectorMirror<double>* GetSourceMomentsPinner() const { return source_pinner_.get(); }

  DeviceVectorMirror<double>* GetPhiPinner() { return phi_pinner_.get(); }
  const DeviceVectorMirror<double>* GetPhiPinner() const { return phi_pinner_.get(); }

  /// Discretization and local transport data.
  /// Obtains a reference to the spatial discretization.
  const SpatialDiscretization& GetSpatialDiscretization() const;

  /// Returns read-only access to the unit cell matrices.
  const std::vector<UnitCellMatrices>& GetUnitCellMatrices() const;

  /// Returns read-only access to the unit ghost cell matrices.
  const std::map<uint64_t, UnitCellMatrices>& GetUnitGhostCellMatrices() const;

  /// Returns read-only access to the list of local cell transport views.
  const std::vector<CellLBSView>& GetCellTransportViews() const;

  /// Returns reference to the outflow contiguous memory manager.
  OutflowBank& GetOutflowBank();

  /// Returns read/write access to local cell outflow tallies.
  std::vector<CellOutflowView>& GetCellOutflowViews();

  /// Returns read-only access to local cell outflow tallies.
  const std::vector<CellOutflowView>& GetCellOutflowViews() const;

  /// Rebuilds face outflow storage, optionally including internal faces.
  void ConfigureOutflowStorage(bool include_internal_faces);

  /// Obtains a reference to the unknown manager for flux-moments.
  const UnknownManager& GetUnknownManager() const;

  /**
   * Returns the index map of the local flux-moment vectors (phi, q, external-source moments, and
   * temporaries of the same size). Index these vectors only through this map or
   * CellLBSView::MapDOF, which uses it. A whole vector has FluxMomentLayout::GetStorageSize()
   * entries, which include zero pad entries between the groupset blocks. Valid after the problem
   * is built.
   */
  const FluxMomentLayout& GetFluxMomentLayout() const { return flux_moment_layout_; }

  /// Block of `groupset` in the flux-moment vectors (see GroupsetBlockedVector).
  std::size_t GetFluxBlock(const LBSGroupset& groupset) const
  {
    return flux_moment_layout_.GetGroupBlock(groupset.first_group);
  }

  /// Returns the local node count for the flux-moments data structures.
  size_t GetLocalNodeCount() const;

  /// Returns the global node count for the flux-moments data structures.
  std::uint64_t GetGlobalNodeCount() const;

  /**
   * Internal solver-state access.
   *
   * These mutable references are intentionally available to solver kernels,
   * iterative methods, acceleration routines, and restart/flux I/O. User-facing
   * code should prefer the explicit operations above or read-only field-function/query
   * APIs.
   *
   * The scalar flux and source moments are GroupsetBlockedVector objects: one block per groupset in
   * the flux-moment layout. Code that runs inside a groupset solve must fetch the groupset's block
   * at use time, because a solver may redirect it for one operator application.
   */
  /// Read/write access to source moments vector.
  GroupsetBlockedVector& GetQMomentsLocal();

  /// Read access to source moments vector.
  const GroupsetBlockedVector& GetQMomentsLocal() const;

  /// Read access to exterior src moments vector.
  const std::vector<double>& GetExtSrcMomentsLocal() const;

  /// Replaces exterior source moments vector.
  void SetExtSrcMomentsFrom(const std::vector<double>& ext_src_moments);

  /// Replaces exterior source moments vector, taking the storage of `ext_src_moments`.
  void SetExtSrcMomentsFrom(std::vector<double>&& ext_src_moments);

  /**
   * With `use_source_moments=true`, throws std::invalid_argument unless source moments matching the
   * flux-moment layout have been provided (e.g. with ReadSourceMoments). Called before a solve that
   * reads them, not at construction, because they are provided after the problem is created.
   * `local_error` is the error, on this rank, of the rank-local work that set up the source moments
   * (see CaptureLocalError). If any rank has one, every rank throws std::runtime_error with the
   * error of the lowest such rank, so that no rank waits in a collective for a rank that failed.
   * Collective.
   */
  void RequireSourceMoments(const std::optional<std::string>& local_error = std::nullopt) const;

  /// Read/write access to last updated flux vector.
  GroupsetBlockedVector& GetPhiOldLocal();

  /// Read access to last updated flux vector.
  const GroupsetBlockedVector& GetPhiOldLocal() const;

  /// Read/write access to newest updated flux vector.
  GroupsetBlockedVector& GetPhiNewLocal();

  /// Read access to newest updated flux vector.
  const GroupsetBlockedVector& GetPhiNewLocal() const;

  /// Read/write access to newest updated precursors vector.
  std::vector<double>& GetPrecursorsNewLocal();

  /// Read access to newest updated precursors vector.
  const std::vector<double>& GetPrecursorsNewLocal() const;

  /// Read/write access to previous time step's precursors vector.
  std::vector<double>& GetPrecursorsOldLocal();

  /// Read access to previous time step's precursors vector.
  const std::vector<double>& GetPrecursorsOldLocal() const;

  SetSourceFunction GetActiveSetSourceFunction() const;

  /**
   * Gets the local and global number of iterative unknowns. This is
   * typically only the flux moments, however, the sweep based solvers
   * might include delayed angular fluxes in this number.
   */
  virtual std::pair<std::uint64_t, std::uint64_t> GetNumPhiIterativeUnknowns();

  /// Field-function and postprocessing helpers.
  /**
   * Returns a flux-moment field function for a given group and moment.
   *
   * The returned field function is created on demand from the current \c phi_new state.
   */
  std::shared_ptr<FieldFunctionGridBased> CreateScalarFluxFieldFunction(unsigned int g,
                                                                        unsigned int m = 0);

  /// Creates a named field function from a 1D XS or the special case `power`.
  std::shared_ptr<FieldFunctionGridBased> CreateFieldFunction(
    const std::string& name, const std::string& xs_name, double power_normalization_target = -1.0);

  /**
   * Returns the scale factor (power_normalization_target / global total power) that
   * CreateFieldFunction(..., "power", power_normalization_target) applies internally.
   * Exposed directly so callers can apply consistent power normalization to their own
   * derived quantities without needing a field function.
   */
  double ComputeFieldFunctionPowerScaleFactor(double power_normalization_target) const;

  /**
   * Reads restart data. `extra_reader` receives this rank's restart file, or rank 0's file when
   * this rank has no file of its own.
   */
  bool ReadRestartData(const RestartDataHook& extra_reader = {},
                       const std::filesystem::path& read_path = {},
                       bool allow_transient_initialization_from_steady = false);
  bool WriteRestartData(const RestartDataHook& extra_writer = {});

  /// Returns true while `read_initial_condition_path` is set and no solver has loaded it yet.
  bool HasPendingInitialCondition() const
  {
    return not options_.restart.read_initial_condition_path.empty() and
           not initial_condition_loaded_;
  }

  /// Records that a solver has loaded the initial condition from `read_initial_condition_path`.
  /// Later solver initializations continue from the problem's current state.
  void MarkInitialConditionLoaded() { initial_condition_loaded_ = true; }

  /// Check for a timed checkpoint using rank zero's timer. Collective when enabled.
  bool TriggerRestartDump() const;

  void UpdateRestartWriteTime() { options_.restart.MarkWriteComplete(); }

  /**
   * Makes a source-moments vector from scattering and fission based on the latest phi-solution.
   * Like all source moments, the result is in the solver orientation, so a physically reoriented
   * adjoint flux is mapped back first.
   */
  std::vector<double> MakeSourceMomentsFromPhi();

  /// Makes a source-moments vector from scattering and fission based on the given flux moments.
  std::vector<double> MakeSourceMomentsFromPhi(std::span<const double> phi);

  /**
   * A method for post-processing an adjoint solution.
   *
   * @note This does nothing for diffusion-based solvers.
   */
  virtual void ReorientAdjointSolution() {};

  /// Restores a physically reoriented adjoint solution to the solver's internal orientation.
  virtual void RestoreAdjointSolutionOrientation() {}

  /// Whether the stored adjoint fluxes use the physical rather than internal sweep orientation.
  virtual bool IsAdjointSolutionReoriented() const { return false; }

  /**
   * Whether the problem has a lagged across-groupset source: a source applied with the
   * across-groupset sources but computed from the flux of the previous across-groupset pass. The
   * across-groupset iteration then iterates even with one groupset, and it cannot converge before
   * its second pass, so that the source computed in the first pass is applied. With
   * max_ags_iterations = 1 it stops after one pass without converging.
   */
  virtual bool HasLaggedAGSSource() const { return false; }

  /**
   * Maps local flux moments to those of the angular flux at the opposite directions by multiplying
   * each moment of degree ell by (-1)^ell. This converts adjoint flux moments between the solver
   * and the physical orientation, in either direction.
   */
  void ReverseMomentDirections(std::span<double> phi) const;

  /**
   * Flag indicating if OpenSn is compiled with GPU-aware MPI.
   * This flag enables fast non-copy path for AAH sweep. Data are transferred between MPI ranks
   * without copied back from the host. This acceleration significantly reduces sweep time for
   * intra-node GPU data transfers.
   * Device CBC uses the progress thread for ordinary MPI traffic. The caller thread exchanges
   * lagged values after ordinary traffic finishes. Both modes use the same device buffers.
   * Without GPU-aware MPI, both exchanges copy data through pinned host buffers.
   * \note Memory error will be thrown when MPI library is not compiled with GPU support.
   */
  static constexpr bool use_gpu_aware_mpi =
#ifdef __OPENSN_USE_GPU_AWARE_MPI__
    true;
#else
    false;
#endif
  /**
   * Flag indicating if GPU and CPU can directly access memory of each other.
   * It returns ``true`` when device-allocated memory can be accessed directly by the host without
   * having the driver performing implicit copies. It enables fast non-copy path for delayed flux
   * in AAH sweep for both local and non-local.
   *
   * The current device is queried on the first call, not during static initialization, so loading
   * libopensn does not initialize CUDA or HIP. Initializing CUDA while the library loads disables
   * compute-sanitizer, which must attach first.
   */
  static bool HasIntegratedMemory();

protected:
  /// Input parameters based construction.
  explicit LBSProblem(const InputParameters& params);

  /**
   * Whether the problem supplies its own fixed source with `use_source_moments=True`, so that no
   * external source moments need to be loaded.
   */
  virtual bool SuppliesSourceMoments() const { return false; }

  /// Assigns `params` to T's input parameters for constructing a T.
  template <typename T>
  static InputParameters MakeInputParameters(const std::string& object_type,
                                             const ParameterBlock& params)
  {
    auto input_params = T::GetInputParameters();
    input_params.SetObjectType(object_type);
    input_params.SetErrorOriginScope(object_type);
    input_params.AssignParameters(params);
    return input_params;
  }

  /// Completes the creation of a newly constructed problem with BuildRuntime() and returns it.
  template <typename T>
  static std::shared_ptr<T> Build(std::shared_ptr<T> problem)
  {
    problem->BuildRuntime();
    return problem;
  }

  /**
   * Validates parsed configuration, builds common and derived runtime data, validates the built
   * state, and finally marks the problem built. Collective.
   */
  void BuildRuntime();

  /// Builds the runtime data of a derived problem type. Overrides must call the base version.
  virtual void BuildRuntimeData() {}

  /// Appends a message for each problem rule the problem violates. Call the base implementation,
  /// read only input settings (not data derived from them), and keep collective operations
  /// unconditional.
  virtual void CheckConfigurationErrors(std::vector<std::string>& errors) const;

  /**
   * Validates the problem as if `member` had `value`, then restores `member`.
   *
   * A rule rejection leaves `member` unchanged. This does not roll back other objects or a later
   * rebuild failure. Collective.
   */
  template <typename T>
  void ValidateChange(T& member, T value)
  {
    T old = std::exchange(member, std::move(value));
    try
    {
      ValidateConfiguration();
    }
    catch (...)
    {
      member = std::move(old);
      throw;
    }
    member = std::move(old);
  }

  /**
   * Rebuilds objects that depend on mutable configuration. Setters call this after committing a
   * value. Overrides call the base version first. Rebuild failure is not transactional.
   */
  virtual void RebuildRuntimeObjects();

  virtual void PrintSimHeader();

  virtual void ResetDerivedSolutionVectors() {}

  void ComputeUnitIntegrals();

  virtual void InitializeSpatialDiscretization();

  /// Initializes boundaries.
  virtual void InitializeBoundaries() {}

  /**
   * Installs a source that persists across runtime rebuilds and mode changes. An empty source
   * restores the built-in source at the next rebuild. A custom source that wraps the built-in one
   * keeps the built-in source of the mode in which it was created. To wrap the one of a new mode,
   * change the mode, install an empty source, call RebuildRuntimeObjects, and create a new wrapper
   * from GetActiveSetSourceFunction.
   */
  void SetActiveSetSourceFunction(SetSourceFunction source_function);

  std::shared_ptr<FieldFunctionGridBased> CreateEmptyFieldFunction(const std::string& name) const;
  std::string MakeFieldFunctionName(const std::string& base_name) const;
  void UpdateScalarFluxFieldFunction(FieldFunctionGridBased& ff, unsigned int g, unsigned int m);
  void UpdateDerivedFieldFunction(FieldFunctionGridBased& ff,
                                  const std::string& xs_name,
                                  double power_normalization_target);
  virtual std::optional<std::vector<double>>
  ComputeDerivedFieldFunctionData(const std::string& xs_name) const;
  /// Checks the angular layout of one groupset in one writer file, without MPI or logging.
  virtual RestartLayoutStatus CheckRestartLayout(hid_t file_id, const LBSGroupset& gs) const;
  virtual bool ReadProblemRestartData(hid_t file_id,
                                      bool allow_transient_initialization_from_steady,
                                      bool repartitioned,
                                      std::optional<bool> layout);
  virtual bool WriteProblemRestartData(hid_t file_id) const;

  /// A rank-local solution vector that restart data hold cell by cell, like the flux moments.
  struct RestartCellwiseVector
  {
    /// Name of the restart dataset.
    std::string name;
    /// The rank-local values.
    std::span<double> values;
    /**
     * Values of each node, or of each cell when `per_node` is false. The values of node i of a
     * cell start at MapDOFLocal(cell, i) * stride, and those of a cell at local_id * stride.
     */
    size_t stride = 1;
    bool per_node = true;
  };

  /**
   * Solution vectors that restart data hold besides the flux moments and the precursors, such as
   * state that only a sweep computes. WriteRestartData() writes each one, and ReadRestartData()
   * requires each one, from any partition. The spans stay valid until the vectors are resized.
   */
  virtual std::vector<RestartCellwiseVector> GetRestartCellwiseVectors() { return {}; }

  /**
   * Called by ReadRestartData() on every rank once the whole restart, the solver's restart data
   * included, has been read on every rank. A problem commits here what depends on the success of
   * the whole read. It makes no MPI calls.
   */
  virtual void RestartDataRead() {}
  /**
   * Throws if the solution state is not one a restart may hold. WriteRestartData() calls it before
   * it creates the file, so a refused write leaves an existing file unchanged. Collective: an
   * override may agree across ranks, so every rank calls WriteRestartData().
   */
  virtual void CheckRestartWritable() const {}

  LBSOptions options_;
  double time_ = 0.0;
  double theta_ = 1.0;
  double dt_ = 1.0;
  GeometryType geometry_type_ = GeometryType::INVALID;
  unsigned int num_moments_ = 0;
  unsigned int num_groups_ = 0;
  unsigned int scattering_order_ = 0;
  unsigned int num_precursors_ = 0;
  unsigned int max_precursors_per_material_ = 0;

  // Must outlive groupset angle sets that reference it.
  std::shared_ptr<SweepCommunicator> sweep_communicator_ = nullptr;
  std::vector<LBSGroupset> groupsets_;

  BlockID2XSMap block_id_to_xs_map_;
  /// Particle species of each group, resolved from the materials (see ResolveParticleTypes).
  std::vector<ParticleType> particle_types_;

  std::vector<std::shared_ptr<PointSource>> point_sources_;
  std::vector<std::shared_ptr<VolumetricSource>> volumetric_sources_;

  std::shared_ptr<Mesh> grid_;
  std::shared_ptr<SpatialDiscretization> discretization_ = nullptr;

  std::vector<CellFaceNodalMapping> grid_nodal_mappings_;

  std::vector<UnitCellMatrices> unit_cell_matrices_;
  std::map<uint64_t, UnitCellMatrices> unit_ghost_cell_matrices_;
  std::vector<CellLBSView> cell_transport_views_;

  OutflowBank outflow_bank_;
  std::vector<CellOutflowView> cell_outflow_views_;
  bool store_internal_outflows_ = false;

  UnknownManager flux_moments_uk_man_;
  /// Cell transport views point at this member, so it is reassigned in place, never replaced.
  FluxMomentLayout flux_moment_layout_;

  unsigned int max_cell_dof_count_ = 0;
  unsigned int min_cell_dof_count_ = 0;
  uint64_t local_node_count_ = 0;
  std::uint64_t global_node_count_ = 0;

  GroupsetBlockedVector q_moments_local_;
  /**
   * Values with a content token. Get gives read access. Mutable gives write access and first gives
   * the values a new token from the counter of GroupsetBlockedVector::NewRevision, so a device copy
   * with the old token is not used again. Code must not keep the reference from Mutable for writes
   * after a later token read.
   */
  class RevisedValues
  {
  public:
    const std::vector<double>& Get() const { return values_; }
    /**
     * Get write access and give the values a new token.
     * \return Values in host layout.
     */
    std::vector<double>& Mutable()
    {
      revision_ = GroupsetBlockedVector::NewRevision();
      return values_;
    }
    std::uint64_t GetRevision() const { return revision_; }

  private:
    /// Source moment values in host layout.
    std::vector<double> values_;
    /// Revision that changes when the source moment values change.
    std::uint64_t revision_ = GroupsetBlockedVector::NewRevision();
  };

  /// External source moments in the flux-moment layout; never redirected, so a plain vector.
  RevisedValues ext_src_moments_local_;
  GroupsetBlockedVector phi_new_local_, phi_old_local_;
  std::vector<double> precursor_new_local_, precursor_old_local_;

  SetSourceFunction active_set_source_function_;

  /// Data carriers needed to run the sweep on GPU.
  std::shared_ptr<TotalXSCarrier> total_xs_carrier_ = nullptr;
  std::shared_ptr<OutflowCarrier> outflow_carrier_ = nullptr;
  std::shared_ptr<MeshCarrier> mesh_carrier_ = nullptr;
  std::shared_ptr<MaterialSourceCarrier> material_source_carrier_ = nullptr;
  /// Source-moment block whose current values a device assembly wrote, if any.
  mutable std::optional<std::size_t> source_block_on_device_;

  /// Memory pinners for source moments and destination phi.
  std::shared_ptr<DeviceVectorMirror<double>> source_pinner_ = nullptr;
  std::shared_ptr<DeviceVectorMirror<double>> phi_pinner_ = nullptr;

  /// Flag indicating if GPU acceleration is enabled.
  bool use_gpus_;

private:
  bool built_ = false;
  bool initial_condition_loaded_ = false;
  std::uint64_t num_solution_resets_ = 0;
  /**
   * Identity of the restarts that this problem writes: a run ID, which rank 0 chooses at the
   * first write, and a generation that counts the writes. Every rank holds the same values, and
   * every file of one restart records them, so a read detects files from different restarts, also
   * of different runs.
   */
  std::uint64_t restart_run_id_ = 0;
  std::uint64_t restart_generation_ = 0;

  void InitializeRuntimeCore();
  void InitializeSources();
  /// Initializes parallel arrays.
  void InitializeParrays();
  /// Throws unless `size` matches the local flux-moment DOFs, once they are allocated.
  void CheckExtSrcMomentsSize(std::size_t size) const;
  std::string MakeScalarFluxFieldFunctionName(unsigned int g, unsigned int m) const;
  std::vector<double> ComputeScalarFluxFieldFunctionData(unsigned int g, unsigned int m) const;
  std::vector<double> ComputeXSFieldFunctionData(const std::string& xs_name) const;
  std::vector<double> ComputePowerFieldFunctionData(double& local_total_power) const;
  /// Initializes data carriers to GPUs and memory pinner.
  void InitializeGPUExtras();
  /// Reset data carriers to null and unpin memory.
  void ResetGPUCarriers();
  /**
   * Rebuilds ONLY outflow_carrier_ and mesh_carrier_ (which bakes in outflow_carrier_'s device
   * pointers, see MeshCarrier::Assemble) -- leaves total_xs_carrier_/source_pinner_/phi_pinner_
   * untouched, since none of them depend on outflow storage. Use this instead of
   * ResetGPUCarriers+InitializeGPUExtras whenever only the outflow storage mode changed; a full
   * rebuild is unnecessary GPU churn (re-transfers cross sections and re-pins flux/source
   * vectors for no reason) and, at scale, needless surface area for anything that can go wrong
   * in carrier construction.
   */
  void RebuildOutflowDependentGPUCarriers();

  /// Initialize groupsets
  void InitializeGroupsets(const InputParameters& params);

  /// Initializes materials
  void InitializeXSMap(const InputParameters& params);
  void InitializeMaterials();

  /// Initialize sources
  void InitializeSources(const InputParameters& params);

  void ParseOptions(const InputParameters& input);

  static std::filesystem::path BuildRestartPath(const std::string& path_stem);

  /// Returns true if the current CPU is associated with any GPU.
  static bool HasCapableDevices();

public:
  /// Max number of DOFs per cell that the sweep kernel on GPU can handle.
  static constexpr std::uint32_t max_dofs_gpu = 10;

  /// Returns the input parameters for this object.
  static InputParameters GetInputParameters();

  static InputParameters GetOptionsBlock();

  static InputParameters GetXSMapEntryBlock();
};

} // namespace opensn
