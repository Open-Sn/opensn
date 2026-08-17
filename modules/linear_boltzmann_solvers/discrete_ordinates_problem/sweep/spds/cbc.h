// SPDX-FileCopyrightText: 2024 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#pragma once

#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep/spds/spds.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep/sweep.h"
#include <cstdint>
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

/// CBC sweep-plane data structure.
class CBC_SPDS : public SPDS
{
  struct CyclicRankPeers;

public:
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
   * Add the local cell graph and remove a weighted feedback arc set (FAS) from it.
   *
   * Faces between the same ordered pair of cells become one edge whose weight is the sum of their
   * weights, added in the order of the first such face, so the FAS lists every removed cell pair
   * once. Lagging a removed pair lags all faces between the two cells. The shared algorithm is
   * exact for small SCCs and greedy above MAX_EXACT_FAS_SCC_SIZE.
   *
   * \param graph Graph with one vertex per local cell and no edges. On return it holds the
   *        acyclic cell graph.
   * \param face_edges One entry per outgoing local face. The upwind and downwind cells differ.
   * \return The removed (upwind, downwind) cell pairs.
   */
  static std::vector<std::pair<std::uint32_t, std::uint32_t>>
  RemoveLocalCellCycles(Graph& graph, const std::vector<LocalFaceEdge>& face_edges);

  /**
   * Construct a cell-by-cell sweep-plane data structure for the given direction and grid.
   *
   * \param id Process-independent CBC SPDS ordinal.
   * \param omega The angular direction vector.
   * \param grid Reference to the grid.
   * \param face_neighbor_info Cached neighbor information for every local cell face.
   * \param allow_cycles True to permit local and nonlocal cycle cuts.
   */
  CBC_SPDS(int id,
           const Vector3& omega,
           const std::shared_ptr<Mesh>& grid,
           const SPDSFaceNeighborInfoVec& face_neighbor_info,
           bool allow_cycles);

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

  /// Check the distributed cell graph for a cycle. Each rank supplies an acyclic local graph.
  /// All ranks receive the same result. An empty string indicates an acyclic graph.
  static std::string CheckGlobalCellGraph(const std::vector<std::uint64_t>& global_ids,
                                          const std::vector<std::vector<std::uint32_t>>& successors,
                                          const std::vector<BoundaryEdge>& incoming,
                                          const std::vector<BoundaryEdge>& outgoing,
                                          const CyclicRankPeers* rank_peers = nullptr);

  /// Return the CBC SPDS ordinal, which is the same on all ranks.
  int GetId() const noexcept { return id_; }

  /// Check whether CBC can use lagged angular flux to break cycles.
  bool AllowCycles() const noexcept { return allow_cycles_; }

  /// Collectively return a global cell-cycle witness for this no-lag ordering, or an empty string.
  /// All ranks participate, including ranks without cells. No sweep state is modified.
  std::string CheckGlobalCellCycles() const;

  /// Return the local cell task list.
  const std::vector<Task>& GetTaskList() const;

  /// Return the ordinary local successors of one cell during setup.
  std::span<const std::uint32_t> GetLocalSuccessors(std::uint32_t cell) const;

  /// Apply nonlocal face cuts by flat face index before FLUDS setup.
  void ApplyRemoteCycleFaces(std::vector<std::uint32_t> faces);

  /// Check whether a nonlocal face uses lagged angular flux.
  bool IsDelayedRemoteFace(std::uint32_t cell, unsigned int face) const;

  /// Return the nonlocal face cuts in flat face index order.
  std::span<const std::uint32_t> GetRemoteCycleFaces() const { return remote_cycle_faces_; }

  const std::vector<std::uint32_t>& GetCellFaceOffsets() const { return face_offsets_; }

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

protected:
  /// Build local sweep tasks. Exclude delayed faces from the initial dependency counts.
  void BuildTaskList();

  /// Ordinal that orders CBC collectives and has the same value on all ranks.
  int id_ = 0;
  /// Flag that permits lagged angular flux to break cycles.
  bool allow_cycles_ = false;
  /// Cell-by-cell task list.
  std::vector<Task> task_list_;
  /// Contiguous initial dependency counts for each angle set to copy at sweep reset.
  std::vector<unsigned int> initial_task_dependency_counts_;
  /// Initially ready tasks in local-cell order.
  std::vector<std::uint32_t> initial_ready_tasks_;
  /// Delayed local upwind-to-downwind cell dependencies.
  std::vector<std::uint32_t> face_offsets_;
  std::vector<std::uint32_t> remote_cycle_faces_;
  std::set<std::uint64_t> delayed_local_dependency_set_;

private:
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
