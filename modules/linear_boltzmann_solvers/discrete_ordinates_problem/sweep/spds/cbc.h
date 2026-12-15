// SPDX-FileCopyrightText: 2024 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#pragma once

#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep/spds/spds.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep/sweep.h"
#include <cstddef>
#include <cstdint>
#include <memory>
#include <optional>
#include <set>
#include <span>
#include <string>
#include <unordered_map>
#include <utility>
#include <vector>

namespace opensn
{

/// Cell-by-cell sweep ordering with task dependencies.
class CBC_SPDS : public SPDS
{
public:
  /// Host task graph in compressed sparse row format, indexed by local cell ID.
  struct HostTaskGraph
  {
    /// Cell pointers from the SPDS mesh.
    std::vector<const Cell*> cells;
    /// Start of each cell's entries in successors. The last entry is the end offset.
    std::vector<std::uint32_t> successor_offsets;
    /// Downwind cell IDs. Each ordinary local outgoing face contributes one entry.
    std::vector<std::uint32_t> successors;
  };

  /// Local successor rows or ready-cell levels for device CBC.
  struct DeviceTaskRows
  {
    /// Offset of each row and the final end offset.
    std::span<const std::uint32_t> offsets;
    /// Local cell IDs and remote-face bits in sweep order.
    std::span<const std::uint32_t> cells;
  };

  /// Selects the construction and tie order of the local sweep ordering.
  enum class TaskStorage
  {
    DEVICE_TASKS, ///< Use the device sweep ordering.
    HOST_CSR      ///< Use the host sweep ordering.
  };

  /// Dependency through a local face from the upwind cell to the downwind cell.
  struct LocalFaceEdge
  {
    /// Local ID of the upwind cell.
    std::uint32_t upwind = 0;
    /// Local ID of the downwind cell.
    std::uint32_t downwind = 0;
    /// Face weight in face nodes.
    double weight = 0.0;
  };

  /**
   * Cell-by-cell sweep ordering for a representative direction and mesh.
   *
   * \param id Process-independent CBC SPDS ordinal.
   * \param omega The angular direction vector.
   * \param grid Reference to the grid.
   * \param face_neighbor_info Cached neighbor information for every local cell face. The SPDS
   * keeps a shared reference and uses it again when it rebuilds its tasks. Must not be null.
   * \param allow_cycles True to permit local and nonlocal cycle cuts.
   * \param task_storage Task representation. Runtime setup selects it from use_gpus.
   * Direct C++ calls use per-cell tasks by default.
   */
  CBC_SPDS(int id,
           const Vector3& omega,
           const std::shared_ptr<Mesh>& grid,
           std::shared_ptr<const SPDSFaceNeighborInfoVec> face_neighbor_info,
           bool allow_cycles,
           TaskStorage task_storage = TaskStorage::DEVICE_TASKS);

  /**
   * Compare the sweep ordering descriptions before per-ordering exchanges.
   *
   * Collective on mpi_comm.
   *
   * \param descriptor This rank's sequence of groupset and ordering settings.
   * \throw std::logic_error If the descriptions differ across ranks.
   */
  static void CheckOrderingAgreement(std::span<const std::uint64_t> descriptor);

  /// Directed face between two cells in the distributed graph.
  struct CellEdge
  {
    /// Global ID of the upwind cell.
    std::uint64_t upwind;
    /// Global ID of the downwind cell.
    std::uint64_t downwind;
    /// Face index in the upwind cell.
    unsigned int upwind_face;
    /// Face index in the downwind cell.
    unsigned int downwind_face;
    /// Number of nodes on the face.
    unsigned int face_nodes;
  };

  /**
   * Select nonlocal faces to cut in the cyclic components of the cell graph.
   *
   * \param owners MPI rank by global cell ID for the graph vertices.
   * \param edges Directed faces. The graph includes only edges with both endpoints in owners.
   * \param ranks Number of ranks in the communicator.
   * \return Nonlocal edges to lag to break cycles.
   * \throw std::logic_error If an owner rank is invalid or a candidate cut has no face nodes.
   */
  static std::vector<CellEdge>
  SelectRemoteCycleFaces(const std::unordered_map<std::uint64_t, int>& owners,
                         std::span<const CellEdge> edges,
                         int ranks);

  /**
   * Select and apply nonlocal face cuts after local cycle breaking.
   *
   * All ranks call this method with the same ordering list and owners. Each local task graph must
   * be acyclic.
   * Existing nonlocal cuts remain in the ordering.
   *
   * \param orderings Sweep orderings to process.
   * \param neighbors Shared face-neighbor cache used to construct every ordering.
   * \param owners Rank assigned to each rank graph, identical on all ranks.
   * \param max_threads Maximum host setup threads for independent orderings.
   */
  static void BreakCycles(const std::vector<std::shared_ptr<CBC_SPDS>>& orderings,
                          const SPDSFaceNeighborInfoVec& neighbors,
                          std::span<const int> owners,
                          std::size_t max_threads = 1);

  /// First cyclic ordering and one global cell that remains in its unresolved graph.
  struct CyclicOrdering
  {
    /// Index of the sweep ordering in the input sequence.
    std::size_t index;
    /// Lowest global ID among the unpeeled cells on all ranks.
    std::uint64_t lowest_remaining_cell;
  };

  /**
   * Check no-lag orderings together without changing tasks or choosing cuts.
   * All ranks supply the same sequence of locally acyclic orderings on one grid.
   *
   * \param orderings Non-null CBC orderings with AllowCycles false.
   * \param owners Rank assigned to each rank graph, identical on all ranks.
   * \param max_threads Local setup thread budget. Zero requests one thread.
   * \return First cyclic ordering and its lowest unpeeled global cell ID, or std::nullopt.
   */
  static std::optional<CyclicOrdering>
  FindFirstCyclicOrdering(std::span<const std::shared_ptr<CBC_SPDS>> orderings,
                          std::span<const int> owners,
                          std::size_t max_threads);

  /// Return the cached neighbor information for every local cell face.
  const SPDSFaceNeighborInfoVec& GetFaceNeighborInfo() const noexcept
  {
    return *face_neighbor_info_;
  }

  /**
   * Reverse a face orientation.
   *
   * \param face Orientation in the original sweep direction.
   * \return Outgoing for incoming, incoming for outgoing, and parallel for parallel.
   */
  static FaceOrientation ReverseFace(FaceOrientation face) noexcept
  {
    if (face == FaceOrientation::INCOMING)
      return FaceOrientation::OUTGOING;
    return face == FaceOrientation::OUTGOING ? FaceOrientation::INCOMING
                                             : FaceOrientation::PARALLEL;
  }

  /// Local candidate keys only. Confirm matches against the actual orientations.
  std::size_t GetOrientationHash() const noexcept { return orientation_hash_; }
  std::size_t GetReverseOrientationHash() const noexcept { return reverse_orientation_hash_; }

  /// Return the CBC SPDS ordinal, which is the same on all ranks.
  int GetId() const noexcept { return id_; }

  /**
   * Check whether CBC may break cycles.
   *
   * \return True if cycle cuts may use lagged angular flux.
   */
  bool AllowCycles() const noexcept { return allow_cycles_; }

  /**
   * Prepare shared task rows during device angle set setup.
   *
   * Call after cycle cuts and before sweep workers start.
   *
   * \param local_levels True for ready-cell levels. Use them only for an angle set that has no
   * ordinary MPI or reflecting inputs.
   * \return Rows owned by this SPDS until its tasks rebuild.
   * \throw std::logic_error If local levels omit a cell.
   * \throw std::length_error If the row indices exceed their storage range.
   */
  /// The returned views remain valid until task setup is rebuilt.
  DeviceTaskRows PrepareDeviceTaskRows(bool local_levels) const;

  /// Initially ready device tasks with their remote-face bits, valid after row setup.
  std::span<const std::uint32_t> GetDeviceInitialReadyTasks() const
  {
    return device_initial_ready_tasks_;
  }

  /**
   * Access the shared CSR graph during angle set construction.
   * Keep task rebuilds and sweeps separate from this call.
   *
   * \return Read-only reference valid until the next task rebuild or SPDS destruction.
   */
  const HostTaskGraph& PrepareHostTaskGraph() const;

  /**
   * Return the host task graph.
   * Reset angle sets before a task rebuild.
   *
   * \return Read-only graph that the SPDS owns. A task rebuild replaces its arrays.
   * \throw std::logic_error If the host graph is unavailable.
   */
  const HostTaskGraph& GetHostTaskGraph() const;

  /**
   * Return the ordinary local successors of a cell during setup.
   *
   * \param cell Local cell index.
   * \return Read-only view valid until the task graph is rebuilt.
   * \throw std::out_of_range If cell is outside the local task range.
   */
  std::span<const std::uint32_t> GetLocalSuccessors(std::uint32_t cell) const;

  /**
   * Check whether a nonlocal face uses lagged angular flux.
   *
   * \param cell Local cell index.
   * \param face Face index in the cell.
   * \return True if the face is cut in this ordering.
   */
  bool IsDelayedRemoteFace(std::uint32_t cell, unsigned int face) const;

  /// Return the nonlocal face cuts in flat face index order.
  std::span<const std::uint32_t> GetRemoteCycleFaces() const { return remote_cycle_faces_; }

  /// Return the initial count of unsatisfied dependencies for each local task.
  const std::vector<unsigned int>& GetInitialTaskDependencyCounts() const noexcept
  {
    return initial_task_dependency_counts_;
  }

  /// Return the stack of initially ready tasks in local cell order.
  const std::vector<std::uint32_t>& GetInitialReadyTasks() const noexcept
  {
    return initial_ready_tasks_;
  }

  /**
   * Check whether a local dependency uses lagged angular flux.
   *
   * \param upwind_local_id Local ID of the upwind cell.
   * \param downwind_local_id Local ID of the downwind cell.
   * \return True when the cell pair belongs to the local feedback arc set.
   */
  bool IsDelayedLocalDependency(std::uint32_t upwind_local_id,
                                std::uint32_t downwind_local_id) const noexcept;

  /**
   * Return the cell-face offsets that host CBC FLUDS common data shares.
   * The vector lives as long as this SPDS.
   * Keep the mesh fixed while FLUDS common data uses the offsets.
   *
   * \return Prefix offsets owned by the SPDS and valid for its lifetime.
   */
  const std::vector<std::uint32_t>& GetCellFaceOffsets() const noexcept
  {
    return cell_face_orientations_.GetOffsets();
  }

protected:
  /**
   * Replace nonlocal face cuts before FLUDS setup.
   *
   * \param faces Flat indices of the directed nonlocal faces to cut.
   * \throw std::logic_error If the faces are invalid or duplicated, or the cycle setting forbids
   * the change.
   */
  void ApplyRemoteCycleFaces(std::vector<std::uint32_t> faces);

  /// Cached neighbor information for every local cell face. All orderings share one copy.
  std::shared_ptr<const SPDSFaceNeighborInfoVec> face_neighbor_info_;
  /// Ordinal that orders CBC collectives and has the same value on all ranks.
  int id_ = 0;
  /// Flag that permits lagged angular flux to break cycles.
  bool allow_cycles_ = false;
  /// Task ordering strategy for the lifetime of this SPDS.
  TaskStorage task_storage_;
  /// Marked device successor rows and initial tasks, built on first use.
  mutable std::vector<std::uint32_t> device_successors_;
  /// Initial ready cells prepared for the device scheduler.
  mutable std::vector<std::uint32_t> device_initial_ready_tasks_;
  /// Device ready-cell levels, built on first use.
  mutable std::vector<std::uint32_t> device_level_offsets_;
  /// Cells ordered by local sweep level for device scheduling.
  mutable std::vector<std::uint32_t> device_level_cells_;
  /// CSR arrays used by host and device sweeps.
  HostTaskGraph host_task_graph_;
  /// Contiguous initial dependency counts for each angle set to copy at sweep reset.
  std::vector<unsigned int> initial_task_dependency_counts_;
  /// Initially ready tasks in local-cell order.
  std::vector<std::uint32_t> initial_ready_tasks_;
  /// Flat face indices for nonlocal face cuts.
  std::vector<std::uint32_t> remote_cycle_faces_;

  /// Delayed local upwind-to-downwind cell dependencies.
  std::set<std::uint64_t> delayed_local_dependency_set_;

public:
  /**
   * Build the local cell graph. Remove a weighted feedback arc set (FAS) from it.
   * Combine parallel faces into one edge with the sum of their weights. Use first-face order.
   * A cut edge delays every face from the upwind cell to the downwind cell.
   *
   * \param graph Graph with one vertex per local cell and no edges. On return it holds the
   * acyclic cell graph.
   * \param face_edges One entry per outgoing local face. The upwind and downwind cells differ.
   * \return Pairs of upwind and downwind cells for edges in the FAS.
   */
  static std::vector<std::pair<std::uint32_t, std::uint32_t>>
  RemoveLocalCellCycles(Graph& graph, const std::vector<LocalFaceEdge>& face_edges);

private:
  /// Hash of the local face orientations.
  std::size_t orientation_hash_ = 0;
  /// Hash of the reversed local face orientations.
  std::size_t reverse_orientation_hash_ = 0;

  /// Replacement task state before publication.
  struct PendingTasks
  {
    /// Compact host task graph.
    HostTaskGraph host_graph;
    /// Initial host dependency count of each task.
    std::vector<unsigned int> dependency_counts;
    /// Host tasks that start with no pending dependencies.
    std::vector<std::uint32_t> ready_tasks;
  };

  /// Face cuts and their replacement task state before publication.
  struct PendingCuts
  {
    /// Sorted flat indices of the cut faces.
    std::vector<std::uint32_t> faces;
    /// Task state with the cuts applied.
    PendingTasks tasks;
  };

  PendingTasks MakeHostTaskGraph(std::span<const std::uint32_t> remote_cuts) const;
  void PublishTasks(PendingTasks pending) noexcept;
  PendingCuts StageRemoteCycleFaces(std::vector<std::uint32_t> faces) const;
  void PublishRemoteCycleFaces(PendingCuts pending) noexcept;

  static std::optional<CyclicOrdering>
  ProcessCellGraphs(std::span<const std::shared_ptr<CBC_SPDS>> orderings,
                    const SPDSFaceNeighborInfoVec* neighbors,
                    std::span<const int> owners,
                    std::size_t max_threads,
                    bool check_only);
  static std::optional<CyclicOrdering>
  ProcessCellGraphBatch(std::span<const std::shared_ptr<CBC_SPDS>> orderings,
                        const SPDSFaceNeighborInfoVec& neighbors,
                        std::span<const int> owners,
                        std::size_t max_threads,
                        bool check_only);
};

} // namespace opensn
