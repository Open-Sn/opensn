// SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#pragma once

#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep/angle_set/cbcd_angle_set.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep/communicators/cbcd_async_comm.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep/communicators/cbcd_lagged_exchange.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep/fluds/cbcd_fluds.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep_chunks/sweep_chunk.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/discrete_ordinates_problem.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep_chunks/gpu_kernel/arguments.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep_chunks/gpu_kernel/cbcd_batch_slot.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep_chunks/gpu_kernel/cbcd_row_launch.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep_chunks/gpu_kernel/round_up.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep_chunks/gpu_kernel/row_tile_width.h"
#include "caribou/main.hpp"
#include <algorithm>
#include <array>
#include <vector>

namespace crb = caribou;

namespace opensn
{

/**
 * Device CBC sweep chunk for a groupset.
 * Each worker owns one lane and its stream. Lagged faces in cell cycles use the same kernels as
 * ordinary faces. The problem, groupset, angle aggregation and FLUDS must outlive the chunk and its
 * GPU/MPI work.
 */
class CBCDSweepChunk : public SweepChunk
{
public:
  /**
   * Device CBC chunk for a groupset, constructed before the sweep workers start.
   * Construction is collective.
   *
   * \param problem Problem that owns the groupset.
   * \param groupset Groupset to sweep.
   * \param time_dependent Whether the chunk sweeps a step of the theta scheme.
   * \throw std::runtime_error If the device, the driver, or the problem exceeds a kernel limit.
   */
  CBCDSweepChunk(DiscreteOrdinatesProblem& problem,
                 LBSGroupset& groupset,
                 bool time_dependent = false);

  DiscreteOrdinatesProblem& GetProblem() const { return problem_; }

  const LBSGroupset& GetGroupset() const { return groupset_; }

  const std::vector<CBCD_AngleSet*>& GetAngleSets() const { return angle_sets_; }

  /// Upload stale psi^n values and delayed boundary flux, then refresh the kernel arguments.
  void PrepareDeviceSweep() override;

  bool IsTimeDependent() const override { return time_dependent_; }

  /**
   * Get the storage that the current sweep writes its angular flux to.
   * \return Steady-state store or, for a time-dependent chunk, the endpoint store. Null if the
   *         sweep writes none.
   */
  PsiLocalStorage* GetAngularFluxStore() override;
  /**
   * Overwrite the flux moments and outflows with fixed-order sums over the stored angular flux.
   * A time-dependent chunk uses the endpoint store and publishes it on the final sweep.
   *
   * \param angle_agg Angle aggregation of the groupset; its order fixes the summation order.
   */
  void SetDestinationsFromAngularFlux(const AngleAggregation& angle_agg) override;

  /// Return true if this groupset and rank have a reflecting boundary range.
  bool HasReflectingBoundaryFlux() const { return has_reflecting_boundary_flux_; }

  /**
   * Return the number of lanes, one per sweep worker, which is CBCD_NumSweepWorkers of the
   * number of angle sets and DiscreteOrdinatesProblem::GetGPUCBCSweepWorkers.
   */
  std::size_t NumFusedLanes() const { return lanes_.size(); }

  /// Start ordinary peer communication for the current sweep.
  void StartCommunicator();

  /// Stop ordinary peer communication after the sweep.
  void StopCommunicator();

  /// Rebuild device sweep arguments on the caller thread, with all sweep workers idle.
  void RefreshKernelArguments();

  /// Return true if this rank exchanges lagged faces with other ranks.
  bool HasLaggedExchange() const { return lagged_exchange_ != nullptr; }

  /**
   * Exchange lagged faces after all workers and ordinary MPI requests finish.
   * Call it only if HasLaggedExchange() is true. Its peers must call it for the same sweep.
   */
  void ExchangeLaggedFaces();

  /**
   * \name Fused launches
   * Only the lane's worker may call these methods. The worker can prepare slots during a
   * submission. It submits the slots on one stream when the lane is idle. It polls the entire
   * submission at the start of each visit. worker_id must be less than NumFusedLanes().
   * Keep device arguments and saved flux allocated through completion.
   * \{
   */
  /**
   * Poll the lane and publish outgoing faces if the submission completes.
   * \param worker_id Index of the worker that owns the lane.
   */
  void PollLane(std::size_t worker_id);

  /**
   * Return true during the worker visit in which PollLane observed completion.
   * \param worker_id Index of the worker that owns the lane.
   * \return True if the last poll found the submission complete.
   */
  bool IsLaneLaunchCompleted(std::size_t worker_id) const { return lanes_[worker_id]->completed; }

  /**
   * Check whether the lane has a submission that no poll has found complete.
   * \param worker_id Index of the worker that owns the lane.
   * \return True if a submission is in flight.
   */
  bool IsLaneInFlight(std::size_t worker_id) const { return lanes_[worker_id]->in_flight; }

  /**
   * Copy the ready cell IDs and their incoming payload offsets into the next submission.
   *
   * \param worker_id Index of the worker submitting the slot.
   * \param angle_set_id Index of the angle set supplying the cells.
   * \param local_cell_ids Ready-cell words in ready-list order (see CBCDReadyCellID).
   * \param num_ready_cells Number of cells available.
   */
  void AddBatchSlot(std::size_t worker_id,
                    std::size_t angle_set_id,
                    const std::uint32_t* local_cell_ids,
                    std::uint32_t num_ready_cells);

  /**
   * Queue ready cells for a batch that can access lagged flux.
   *
   * \param worker_id Index of the worker submitting the slot.
   * \param angle_set_id Index of the angle set supplying the cells.
   * \param local_cell_ids Ready-cell words in ready-list order (see CBCDReadyCellID).
   * \param num_ready_cells Number of IDs available.
   */
  void AddLaggedBatchSlot(std::size_t worker_id,
                          std::size_t angle_set_id,
                          const std::uint32_t* local_cell_ids,
                          std::uint32_t num_ready_cells);

  /**
   * Submit the queued slots when the lane is idle.
   * Slots can span several kernels.
   *
   * \param worker_id Index of the worker that owns the lane.
   */
  void SubmitFusedLaunch(std::size_t worker_id);
  /** \} */

  /**
   * Leave the angular flux unchanged. A sweep overwrites every entry when it saves angular
   * flux. Time-dependent sweeps need the previous step's values.
   */
  void ZeroDestinationPsi() override {}

  /// Mark the host copy of the groupset's angular flux stale after the device sweep writes it.
  void MarkDestinationPsiChanged() override;

private:
  /**
   * Pack ready cells into fused batch slots.
   *
   * \tparam lagged Whether the slot can access lagged flux.
   * \param worker_id Index of the worker submitting the slot.
   * \param angle_set_id Index of the angle set supplying the cells.
   * \param local_cell_ids Ready-cell words in ready-list order (see CBCDReadyCellID).
   * \param num_ready_cells Number of IDs available.
   */
  template <bool lagged>
  void AddBatchSlotImpl(std::size_t worker_id,
                        std::size_t angle_set_id,
                        const std::uint32_t* local_cell_ids,
                        std::uint32_t num_ready_cells);

  /**
   * Worker-owned stream and launch storage.
   * Destroy only after the stream completes.
   */
  struct FusedLane
  {
    FusedLane() = default;
    FusedLane(const FusedLane&) = delete;
    FusedLane& operator=(const FusedLane&) = delete;
    // Wait for the stream. Report a stream error in the log and do not throw.
    ~FusedLane();

    /// Device stream of the lane.
    crb::Stream stream;
    /// Completion event of the last submission, reused only after that submission completes.
    crb::Event completion_event;
#if defined(SYCL_LANGUAGE_VERSION) && defined(__INTEL_LLVM_COMPILER)
    /**
     * Queue-derived physical grid; logical blocks are traversed with a grid-stride loop.
     * Only available when `SYCL_LANGUAGE_VERSION` and `__INTEL_LLVM_COMPILER` are defined.
     */
    std::uint32_t grid_blocks = std::min(crb::get_num_compute_units(stream.get_device()),
                                         crb::get_max_launch_blocks(gpu_kernel::threshold));
    /**
     * Device storage that the in-order queue uses for each launch.
     * The lane allocates it when the setup thread constructs the lane. Workers do not allocate it,
     * so allocations of several workers cannot run at the same time.
     * Only available when `SYCL_LANGUAGE_VERSION` and `__INTEL_LLVM_COMPILER` are defined.
     */
    crb::DeviceMemory<gpu_kernel::CBCD_Launch> device_launch{1};
    /**
     * Source of asynchronous copies, unchanged until the queue reports completion.
     * Only available when `SYCL_LANGUAGE_VERSION` and `__INTEL_LLVM_COMPILER` are defined.
     */
    std::vector<gpu_kernel::CBCD_Launch> upload_launches;
#endif
    /**
     * By-value launches of the next submission.
     * The next submission uses the first num_launches entries.
     */
    std::vector<gpu_kernel::CBCD_Launch> launches;
    /// Number of launches in the next submission.
    std::size_t num_launches = 0;
    /// Outgoing face values and records for one destination peer.
    struct Destination
    {
      /// Number of values queued for the peer, replaced by their bank offset during submission.
      std::uint64_t values = 0;
      /// Next free record in the range reserved for the submission.
      CBCD_OutgoingFaceRecord* next_face = nullptr;
      /// End of the reserved record range.
      const CBCD_OutgoingFaceRecord* end = nullptr;
    };
    /// Outgoing face data by destination peer.
    std::vector<Destination> destinations;
    /// Peers that receive faces of the next submission.
    std::vector<std::size_t> destination_peers;
    /// Outgoing face of the next submission.
    struct OutgoingFace // NOLINT(cppcoreguidelines-pro-type-member-init)
    {
      /// Index of the launch containing the payload offset.
      std::uint32_t launch;
      /// Index of the uint64 payload-offset entry within that launch.
      std::uint32_t data_entry;
      /// Outgoing-bank range index, also indexing the communicator's destination peers.
      std::size_t destination_peer;
      /**
       * Face record for the communicator.
       * Submission assigns the payload offset.
       */
      CBCD_OutgoingFaceRecord record;
    };
    /// Outgoing faces of the next submission.
    std::vector<OutgoingFace> outgoing_faces;
    /// Peers whose faces PollLane publishes when the current submission completes.
    std::vector<std::size_t> submitted_destination_peers;
    /// Whether a submission is in flight.
    bool in_flight = false;
    /// Whether the last poll found the submission complete.
    bool completed = false;
    /// Device source evaluation that the lane's stream waited for last.
    std::uint64_t source_wait = 0;

    /// Check the completion event and update the in-flight and completed flags.
    void Poll()
    {
      completed = in_flight and completion_event.is_completed();
      if (completed)
      {
#if defined(SYCL_LANGUAGE_VERSION) && defined(__INTEL_LLVM_COMPILER)
        // Wait for host visibility before passing buffers to MPI, even in shared memory.
        completion_event.synchronize();
#endif
        in_flight = false;
      }
    }
  };

  /// Launch settings for an angle set.
  struct AngleSetLaunch
  {
    /// Borrowed FLUDS, held by the angle set through a shared pointer.
    CBCD_FLUDS* fluds = nullptr;
    /// Whether the angle set has faces that exchange flux with other ranks.
    bool has_remote_faces = false;
    /// Ranges per cell that the kernel divides into tiles: directions for row kernels, else one.
    unsigned int num_ranges = 1;
    /// Length of one range: groups for row kernels, else directions times groups.
    unsigned int range_size = 0;
    /// Tiles per cell for the widest tile.
    unsigned int tiles_per_cell = 0;
  };

  DiscreteOrdinatesProblem& problem_;
  /// Whether this sweep chunk advances a transient solve.
  const bool time_dependent_;
  /// Destination of the endpoint flux psi^{n+1}, with scratch for deterministic sweeps.
  DeviceTransientAngularFlux transient_angular_flux_;
  /**
   * Device grid limit in logical launch blocks.
   * A launch without a grid stride uses one grid block per logical block.
   */
  std::uint32_t max_launch_blocks_;
  /// Launch functions of the selected kernel by metadata size class.
  std::array<gpu_kernel::CBCD_LaunchFunction, gpu_kernel::CBCD_NUM_LAUNCH_CLASSES>
    launch_functions_{};
  /**
   * Tile widths for each launch to choose from by size class, widest first.
   * The widest tile spans ROW_WAVE_SIZE lanes. The batch limits use it, because no narrower tile
   * needs more blocks.
   */
  std::array<std::vector<gpu_kernel::RowTileWidth>, gpu_kernel::CBCD_NUM_LAUNCH_CLASSES>
    tile_widths_;

  /**
   * Check the GPU requirements for a CBCD sweep.
   * \throw std::runtime_error If the device or driver cannot run the selected build.
   */
  static void CheckDeviceLimits();
  /**
   * Build the launch data for the groupset's angle sets.
   *
   * \param groupset Groupset that owns the angle sets.
   * \return Face flux storage pointers in angle set order.
   */
  std::vector<CBCD_FLUDS*> BuildAngleSetLaunches(LBSGroupset& groupset);
  /**
   * Choose the sweep kernel and launch settings for a groupset.
   * \param groupset Groupset whose cells and direction counts determine the selection.
   */
  void SelectKernels(const LBSGroupset& groupset);
  /**
   * Allocate the fused execution lanes and their worker data.
   *
   * \param groupset Groupset whose angle sets use the lanes.
   * \param fluds_by_angle_set Face flux storage pointers in angle set order.
   */
  void BuildLanes(const LBSGroupset& groupset, const std::vector<CBCD_FLUDS*>& fluds_by_angle_set);
  /**
   * Choose the tile width of a batch and set its slots to that width.
   *
   * \param launch Launch metadata updated with the tile width and the block ranges.
   * \param launch_class Index of the size class used by the launch.
   */
  void SetTileWidth(gpu_kernel::CBCD_Launch& launch, std::size_t launch_class) const;
  /// True when a boundary has lagged angular fluxes for this groupset.
  bool has_delayed_boundary_flux_ = false;
  /// True if any local boundary reflects flux for this groupset.
  bool has_reflecting_boundary_flux_ = false;
  /// Ordinary nonlocal face flux exchange.
  std::unique_ptr<CBCD_AsynchronousCommunicator> async_comm_;
  /// Borrowed angle sets, owned by the groupset's angle aggregation.
  std::vector<CBCD_AngleSet*> angle_sets_;
  /// Kernel launch data indexed by angle set.
  std::vector<AngleSetLaunch> angle_set_launches_;
  /// Host copy of the sweep arguments indexed by angle set.
  crb::HostVector<gpu_kernel::Arguments<SweepKind::CBC>> host_arguments_;
  /// Device copy of the sweep arguments indexed by angle set.
  crb::DeviceMemory<gpu_kernel::Arguments<SweepKind::CBC>> device_arguments_;
  /// Fused execution lanes used by the sweep workers.
  std::vector<std::unique_ptr<FusedLane>> lanes_;
  /// Nonlocal lagged flux exchange.
  std::unique_ptr<CBCD_LaggedExchange> lagged_exchange_;
};

} // namespace opensn
