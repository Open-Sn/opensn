// SPDX-FileCopyrightText: 2024 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#pragma once

#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep/spds/spds.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep/sweep.h"
#include <cstddef>
#include <array>
#include <cstdint>
#include <limits>
#include <memory>
#include <set>
#include <span>
#include <string>
#include <unordered_map>
#include <utility>
#include <vector>

namespace mpicpp_lite
{
class Communicator;
}

namespace opensn
{

/// Cell-by-cell sweep ordering with task dependencies.
class CBC_SPDS : public SPDS
{
  struct CyclicRankPeers;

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
    std::vector<std::uint32_t> offsets;
    /// Local cell IDs of each row in sweep order.
    std::vector<std::uint32_t> cells;
  };

  /// Task representation that sweep setup selects.
  enum class TaskStorage
  {
    DEVICE_TASKS, ///< Per-cell task objects for device sweeps and task-list callers.
    HOST_CSR      ///< Host compressed sparse row task arrays.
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

  /// Compare the ordering descriptions on all ranks before CBC starts per-ordering exchanges.
  static void CheckOrderingAgreement(std::span<const std::uint64_t> descriptor);

  /// Directed face between two cells in the distributed graph.
  struct CellEdge
  {
    std::uint64_t upwind;
    std::uint64_t downwind;
    unsigned int upwind_face;
    unsigned int downwind_face;
    unsigned int face_nodes;
  };

  /// Select nonlocal faces to cut in the cyclic components of the cell graph.
  static std::vector<CellEdge>
  SelectRemoteCycleFaces(const std::unordered_map<std::uint64_t, int>& owners,
                         std::span<const CellEdge> edges,
                         int ranks);

  /// Select and apply nonlocal face cuts after local cycle breaking.
  /// Each local task graph must be acyclic. The method keeps the nonlocal face cuts that an
  /// ordering already has. All ranks call this method with the same ordering list and owners.
  static void BreakCycles(const std::vector<std::shared_ptr<CBC_SPDS>>& orderings,
                          const SPDSFaceNeighborInfoVec& neighbors,
                          std::span<const int> owners);

  /// Nonlocal endpoint of a face in the cell graph.
  struct BoundaryEdge
  {
    std::size_t local_cell;
    int remote_rank;
    std::uint64_t remote_cell;
  };

  /// Check the distributed cell graph for a cycle. Each rank supplies an acyclic local graph in
  /// CSR form: the successors of local cell c are successors[successor_offsets[c]] up to
  /// successors[successor_offsets[c + 1]]. All ranks receive the same result. An empty string
  /// indicates an acyclic graph.
  static std::string CheckGlobalCellGraph(const std::vector<std::uint64_t>& global_ids,
                                          std::span<const std::uint32_t> successor_offsets,
                                          std::span<const std::uint32_t> successors,
                                          const std::vector<BoundaryEdge>& incoming,
                                          const std::vector<BoundaryEdge>& outgoing,
                                          const CyclicRankPeers* rank_peers = nullptr);

  /// Return the cached neighbor information for every local cell face.
  const SPDSFaceNeighborInfoVec& GetFaceNeighborInfo() const noexcept
  {
    return *face_neighbor_info_;
  }

  /// Return the CBC SPDS ordinal, which is the same on all ranks.
  int GetId() const noexcept { return id_; }

  /// Check whether CBC can use lagged angular flux to break cycles.
  bool AllowCycles() const noexcept { return allow_cycles_; }

  /**
   * Check for a global cell cycle when the configuration prohibits cycles.
   * All ranks in mpi_comm participate, including ranks without cells.
   * The check leaves the sweep state unchanged.
   *
   * \return The same cycle witness on every rank, or an empty string for an acyclic graph.
   * \throw std::logic_error If AllowCycles is true.
   */
  std::string CheckGlobalCellCycles() const;

  /**
   * Return the per-cell task list.
   *
   * \return Reference to the task list that this SPDS owns. A task rebuild replaces the list.
   * \throw std::logic_error If this SPDS uses HOST_CSR storage.
   */
  const std::vector<Task>& GetTaskList() const;

  /**
   * Prepare shared task rows during device angle set setup.
   *
   * Call after cycle cuts and before sweep workers start.
   *
   * \param local_levels True for ready-cell levels. Use them only for an angle set that has no
   * ordinary MPI or reflecting inputs.
   * \return Rows owned by this SPDS until its tasks rebuild.
   * \throw std::logic_error If device tasks are unavailable or local levels omit a cell.
   * \throw std::length_error If the row indices exceed their storage range.
   */
  const DeviceTaskRows& PrepareDeviceTaskRows(bool local_levels) const;

  /**
   * Prepare the host CSR graph during angle set construction.
   * A device-task SPDS caches a CSR graph for host callers. Call only during setup.
   * Keep task rebuilds and sweeps separate from this call.
   *
   * \return Read-only reference valid until the next task rebuild or SPDS destruction.
   */
  const HostTaskGraph& PrepareHostTaskGraph() const;

  /**
   * Return the host task graph.
   * Reset angle sets before a task rebuild. For DEVICE_TASKS, call PrepareHostTaskGraph first.
   *
   * \return Read-only graph that the SPDS owns. A task rebuild replaces its arrays.
   * \throw std::logic_error If the host graph is unavailable.
   */
  const HostTaskGraph& GetHostTaskGraph() const;

  /// Return the ordinary local successors of one cell during setup.
  std::span<const std::uint32_t> GetLocalSuccessors(std::uint32_t cell) const;

  /// Apply nonlocal face cuts by flat face index before FLUDS setup.
  void ApplyRemoteCycleFaces(std::vector<std::uint32_t> faces);

  /// Check whether a nonlocal face uses lagged angular flux.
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
  /// Build local sweep tasks. Exclude delayed faces from the initial dependency counts.
  void BuildTaskList();

  /// Build the host CSR without per-cell successor vectors. Check counts against index limits.
  void BuildHostTaskGraph();

  /// Build the host CSR graph from the per-cell task list.
  void BuildHostTaskGraphFromTasks() const;

  /// Cached neighbor information for every local cell face. All orderings share one copy.
  std::shared_ptr<const SPDSFaceNeighborInfoVec> face_neighbor_info_;
  /// Ordinal that orders CBC collectives and has the same value on all ranks.
  int id_ = 0;
  /// Flag that permits lagged angular flux to break cycles.
  bool allow_cycles_ = false;
  /// Task representation for the lifetime of this SPDS.
  TaskStorage task_storage_;
  /// Per-cell tasks. Host CSR uses no per-cell task list.
  std::vector<Task> task_list_;
  /// Shared successor rows and local levels, with each form built on first use.
  mutable std::array<DeviceTaskRows, 2> device_task_rows_;
  /// Host CSR arrays. A device ordering creates them only for host callers.
  mutable HostTaskGraph host_task_graph_;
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
  struct PendingTasks
  {
    std::vector<Task> tasks;
    HostTaskGraph host_graph;
    std::vector<unsigned int> dependency_counts;
    std::vector<std::uint32_t> ready_tasks;
  };

  struct PendingCuts
  {
    std::vector<std::uint32_t> faces;
    PendingTasks tasks;
  };

  PendingTasks MakeTaskList(std::span<const std::uint32_t> remote_cuts) const;
  PendingTasks MakeHostTaskGraph(std::span<const std::uint32_t> remote_cuts) const;
  static HostTaskGraph MakeHostTaskGraphFromTasks(std::span<const Task> tasks);
  void PublishTasks(PendingTasks pending) noexcept;
  PendingCuts StageRemoteCycleFaces(std::vector<std::uint32_t> faces) const;
  void PublishRemoteCycleFaces(PendingCuts pending) noexcept;

  using RankEdges = std::set<std::pair<int, int>>;

  struct RankGraph
  {
    bool any_cycle = false;
    std::vector<std::vector<std::pair<int, bool>>> neighbors;
  };

  struct CyclicRankPeers
  {
    bool any_cycle = false;
    std::vector<int> peers;
    std::vector<int> receive_peers;
    std::vector<int> send_peers;
  };

  static RankGraph
  FilterRankGraph(const RankEdges& outgoing, const RankEdges& incoming, int num_ranks);
  static CyclicRankPeers GetCyclicRankPeers(const std::vector<int>& incoming,
                                            const std::vector<int>& outgoing);
  static std::vector<std::vector<std::uint64_t>>
  RankComponentNeighbors(const mpicpp_lite::Communicator& comm,
                         const std::vector<std::shared_ptr<CBC_SPDS>>& orderings,
                         std::span<const int> owners);
};

} // namespace opensn
