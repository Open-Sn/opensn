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
#include "caribou/main.hpp"
#include <array>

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
  /// Construct the chunk before sweep workers start.
  CBCDSweepChunk(DiscreteOrdinatesProblem& problem,
                 LBSGroupset& groupset,
                 bool time_dependent = false);

  DiscreteOrdinatesProblem& GetProblem() const { return problem_; }

  const LBSGroupset& GetGroupset() const { return groupset_; }

  const std::vector<CBCD_AngleSet*>& GetAngleSets() const { return angle_sets_; }

  /// Prepare device destinations for the current sweep.
  void PrepareDeviceSweep() override;

  bool IsTimeDependent() const override { return time_dependent_; }

  /**
   * Get the storage for saved angular flux.
   * \return Pointer to the angular flux storage when configured.
   */
  PsiLocalStorage* GetAngularFluxStore() override;
  /**
   * Set sweep destinations for the angular flux storage.
   * \param angle_agg Angle aggregation and delayed flux layout.
   */
  void SetDestinationsFromAngularFlux(const AngleAggregation& angle_agg) override;

  /// Return true if this groupset and rank have a reflecting boundary range.
  bool HasReflectingBoundaryFlux() const { return has_reflecting_boundary_flux_; }

  /// Return the number of lanes, one per sweep worker, which is CBCD_NumSweepWorkers of the
  /// number of angle sets and DiscreteOrdinatesProblem::GetGPUCBCSweepWorkers.
  std::size_t NumFusedLanes() const { return lanes_.size(); }

  /// Start ordinary peer communication for the current sweep.
  void StartCommunicator();

  /// Stop ordinary peer communication after the sweep.
  void StopCommunicator();

  /// Rebuild device sweep arguments on the caller thread, with all sweep workers idle.
  void RefreshKernelArguments();

  bool HasLaggedExchange() const { return lagged_exchange_ != nullptr; }

  /// Exchange lagged faces after all workers and ordinary MPI requests finish.
  void ExchangeLaggedFaces();

  /**
   * \name Fused launches
   * Only the lane's worker may call these methods. The worker can prepare slots during a
   * submission. It submits the slots on one stream when the lane is idle. It polls the entire
   * submission at the start of each visit. worker_id must be less than NumFusedLanes().
   * Keep device arguments and saved flux allocated through completion.
   * \{
   */
  /// Poll the lane and publish outgoing faces if the submission completes.
  void PollLane(std::size_t worker_id);

  /// Return true during the worker visit in which PollLane observed completion.
  bool IsLaneLaunchCompleted(std::size_t worker_id) const { return lanes_[worker_id]->completed; }

  bool IsLaneInFlight(std::size_t worker_id) const { return lanes_[worker_id]->in_flight; }

  /// Copy the ready cell IDs and their incoming payload offsets into the next submission.
  void AddBatchSlot(std::size_t worker_id,
                    std::size_t angle_set_id,
                    const std::uint32_t* local_cell_ids,
                    std::uint32_t num_ready_cells);

  /**
   * Queue ready cells for a batch that can access lagged flux.
   * \param worker_id Index of the worker submitting the slot.
   * \param angle_set_id Index of the angle set supplying the cells.
   * \param local_cell_ids Local cell IDs in ready-list order.
   * \param num_ready_cells Number of IDs available.
   */
  void AddLaggedBatchSlot(std::size_t worker_id,
                          std::size_t angle_set_id,
                          const std::uint32_t* local_cell_ids,
                          std::uint32_t num_ready_cells);

  /**
   * Submit the queued slots when the lane is idle.
   * Slots can span several kernels.
   */
  void SubmitFusedLaunch(std::size_t worker_id);
  /** \} */

  /**
   * Leaves the angular flux unchanged. A sweep overwrites every entry when it saves angular
   * flux. Time-dependent sweeps need the previous step's values.
   */
  void ZeroDestinationPsi() override {}

  /// Mark the host copy of the groupset's angular flux stale after the device sweep writes it.
  void MarkDestinationPsiChanged() override;

private:
  /**
   * Pack ready cells into a fused batch slot.
   * \tparam lagged Whether the slot can access lagged flux.
   * \param worker_id Index of the worker submitting the slot.
   * \param angle_set_id Index of the angle set supplying the cells.
   * \param local_cell_ids Local cell IDs in ready-list order.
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
    /**
     * Waits for the stream.
     * Reports a stream error in the log and does not throw.
     */
    ~FusedLane();

    crb::Stream stream;
    /// Reused only after the previous submission completes.
    crb::Event completion_event;
#if defined(SYCL_LANGUAGE_VERSION) && defined(__INTEL_LLVM_COMPILER)
    /// Queue-derived physical grid; logical blocks are traversed with a grid-stride loop.
    std::uint32_t grid_blocks = crb::get_grid_stride_blocks(stream, gpu_kernel::threshold);
    /**
     * The in-order queue uses the same device storage for each launch.
     * The lane allocates it when the setup thread constructs the lane. Workers do not allocate it,
     * so allocations of several workers cannot run at the same time.
     */
    crb::DeviceMemory<gpu_kernel::CBCD_Launch> device_launch{1};
    /// The source of asynchronous copies stays unchanged until the queue reports completion.
    std::vector<gpu_kernel::CBCD_Launch> upload_launches;
#endif
    /**
     * By-value launches of the next submission.
     * The next submission uses the first num_launches entries.
     */
    std::vector<gpu_kernel::CBCD_Launch> launches;
    std::size_t num_launches = 0;
    std::uint32_t row_blocks = 0;
    /// Flux and outflow destinations for a device sweep.
    struct Destination
    {
      std::uint64_t values = 0;
      /// Unpublished queue entries for the in-flight submission.
      CBCD_OutgoingFaceRecord* next_face = nullptr;
      const CBCD_OutgoingFaceRecord* end = nullptr;
    };
    std::vector<Destination> destinations;
    std::vector<std::size_t> destination_peers;
    struct OutgoingFace // NOLINT(cppcoreguidelines-pro-type-member-init)
    {
      /// Index of the launch containing the payload offset.
      std::uint32_t launch;
      /// Index of the uint64 payload-offset entry within that launch.
      std::uint32_t data_entry;
      /// Outgoing-bank range index, also indexing the communicator's destination peers.
      std::size_t destination_peer;
      /**
       * The face record.
       * Submission assigns the payload offset.
       */
      CBCD_OutgoingFaceRecord record;
    };
    std::vector<OutgoingFace> outgoing_faces;
    std::vector<std::size_t> submitted_destination_peers;
    bool in_flight = false;
    bool completed = false;
    /// Device source evaluation that the lane's stream waited for last.
    std::uint64_t source_wait = 0;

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

  /// Kernel arguments and launch settings for an angle set.
  struct AngleSetLaunch
  {
    /// Threads per block along the angle-group (x) and cell (y) axes.
    crb::Dim3 threads_per_block;
    /// Number of blocks spanning the angle-group axis.
    unsigned int num_stride_blocks = 0;
    /// Borrowed FLUDS, held by the angle set through a shared pointer.
    CBCD_FLUDS* fluds = nullptr;
    unsigned int row_tiles_per_cell = 0;
    bool has_remote_faces = false;
  };

  DiscreteOrdinatesProblem& problem_;
  /// Whether this sweep chunk advances a transient solve.
  const bool time_dependent_;
  /// Device angular flux history used by transient sweeps.
  DeviceTransientAngularFlux transient_angular_flux_;
  /**
   * Device grid limit in logical launch blocks.
   * A launch without a grid stride uses one grid block per logical block.
   */
  std::uint32_t max_launch_blocks_;
  /// Launch functions by metadata size class, selected for the rank's local cell DOF counts.
  std::array<gpu_kernel::CBCD_LaunchFunction, gpu_kernel::CBCD_NUM_LAUNCH_CLASSES>
    launch_functions_{};
  /// Launch settings for the selected row kernel.
  struct RowLaunch
  {
    std::array<gpu_kernel::CBCD_LaunchFunction, gpu_kernel::CBCD_NUM_LAUNCH_CLASSES> functions{};
    unsigned int tile_width = 0;
    unsigned int items_per_block = 0;
    std::uint32_t grid_limit = 0;
  };
  /// Row kernel launch settings for this sweep chunk.
  RowLaunch row_launch_;

  /**
   * Check the GPU requirements for a CBCD sweep.
   * \throw std::runtime_error If the device or driver cannot run the selected build.
   */
  static void CheckDeviceLimits();
  /**
   * Build the launch data for the groupset's angle sets.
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
   * \param groupset Groupset whose angle sets use the lanes.
   * \param fluds_by_angle_set Face flux storage pointers in angle set order.
   */
  void BuildLanes(const LBSGroupset& groupset, const std::vector<CBCD_FLUDS*>& fluds_by_angle_set);
  /**
   * Select the packed or padded launch grid for a batch.
   * \param launch Launch metadata updated with the selected grid.
   * \param launch_class Index of the size class used by the launch.
   */
  void SelectPackedGrid(gpu_kernel::CBCD_Launch& launch, std::size_t launch_class);
  /// Resident grid size for each fused sweep kernel class.
  std::array<std::uint64_t, gpu_kernel::CBCD_NUM_LAUNCH_CLASSES> resident_grid_{};
  /// Number of lanes per native warp or wavefront.
  unsigned int wave_width_ = 0;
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
