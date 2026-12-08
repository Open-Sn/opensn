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
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep_chunks/gpu_kernel/cbcd_sweep_launch.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep_chunks/gpu_kernel/round_up.h"
#include "caribou/main.hpp"
#include <array>
#include <atomic>

namespace crb = caribou;

namespace opensn
{

/// Device CBC sweep chunk for a groupset. Each worker owns one lane and its stream.
/// Lagged faces in cell cycles use the same kernels as ordinary faces.
/// The problem, groupset, angle aggregation and FLUDS must outlive the chunk and its GPU/MPI work.
class CBCDSweepChunk : public SweepChunk
{
public:
  /// Construct the chunk before sweep workers start.
  CBCDSweepChunk(DiscreteOrdinatesProblem& problem, LBSGroupset& groupset);

  DiscreteOrdinatesProblem& GetProblem() const { return problem_; }

  const LBSGroupset& GetGroupset() const { return groupset_; }

  const std::vector<CBCD_AngleSet*>& GetAngleSets() const { return angle_sets_; }

  void PrepareDeviceSweep() override;

  /// Return true if this groupset and rank have a reflecting boundary range.
  bool HasReflectingBoundaryFlux() const { return has_reflecting_boundary_flux_; }

  /// Return the number of lanes, one per sweep worker, which is CBCD_NumSweepWorkers of the
  /// number of angle sets and DiscreteOrdinatesProblem::GetGPUCBCSweepWorkers.
  std::size_t NumFusedLanes() const { return lanes_.size(); }

  void StartCommunicator();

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

  /**
   * Get the stream that belongs to the specified sweep worker.
   *
   * \param worker_id Index of the calling sweep worker.
   * \return Stream owned by this chunk for the lifetime of the worker lane.
   */
  crb::Stream& GetLaneStream(std::size_t worker_id) { return lanes_[worker_id]->stream; }

  /// Copy the ready cell IDs and their incoming payload offsets into the next submission.
  void AddBatchSlot(std::size_t worker_id,
                    std::size_t angle_set_id,
                    const std::uint32_t* local_cell_ids,
                    std::uint32_t num_ready_cells);

  void AddLaggedBatchSlot(std::size_t worker_id,
                          std::size_t angle_set_id,
                          const std::uint32_t* local_cell_ids,
                          std::uint32_t num_ready_cells);

  /// Submit the queued slots when the lane is idle. Slots can span several kernels.
  void SubmitFusedLaunch(std::size_t worker_id);
  /** \} */

private:
  template <bool lagged>
  void AddBatchSlotImpl(std::size_t worker_id,
                        std::size_t angle_set_id,
                        const std::uint32_t* local_cell_ids,
                        std::uint32_t num_ready_cells);

  /// Worker-owned stream and launch storage. Destroy only after the stream completes.
  struct FusedLane
  {
    FusedLane() = default;
    FusedLane(const FusedLane&) = delete;
    FusedLane& operator=(const FusedLane&) = delete;
    /// Waits for the stream. Reports a stream error in the log and does not throw.
    ~FusedLane();

    crb::Stream stream;
    /// Reused only after the previous submission completes.
    crb::Event completion_event;
#if defined(SYCL_LANGUAGE_VERSION) && defined(__INTEL_LLVM_COMPILER)
    /// Queue-derived physical grid; logical blocks are traversed with a grid-stride loop.
    std::uint32_t grid_blocks = crb::get_grid_stride_blocks(stream, gpu_kernel::threshold);
    /// The in-order queue uses the same device storage for each launch.
    crb::DeviceMemory<gpu_kernel::CBCD_Launch> device_launch;
    /// The source of asynchronous copies stays unchanged until the queue reports completion.
    std::vector<gpu_kernel::CBCD_Launch> upload_launches;
#endif
    /// By-value launches of the next submission. Only the first num_launches are used.
    std::vector<gpu_kernel::CBCD_Launch> launches;
    std::size_t num_launches = 0;
    std::uint32_t row_blocks = 0;
    struct Destination
    {
      std::uint64_t values = 0;
      /// Unpublished queue entries for the in-flight submission.
      CBCD_OutgoingFaceRecord* next_face = nullptr;
      const CBCD_OutgoingFaceRecord* end = nullptr;
    };
    std::vector<Destination> destinations;
    std::vector<std::size_t> destination_peers;
    // Every appended face aggregate supplies all four fields in AddBatchSlot.
    struct OutgoingFace // NOLINT(cppcoreguidelines-pro-type-member-init)
    {
      /// Index of the launch containing the payload offset.
      std::uint32_t launch;
      /// Index of the uint64 payload-offset entry within that launch.
      std::uint32_t data_entry;
      /// Outgoing-bank range index, also indexing the communicator's destination peers.
      std::size_t destination_peer;
      /// The face record. Submission assigns the payload offset.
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
        // Use the SYCL host wait before publishing buffers to MPI, including host USM.
        completion_event.synchronize();
#endif
        in_flight = false;
      }
    }
  };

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
  /// Device grid limit in logical launch blocks. CUDA and HIP use one grid block per launch block.
  std::uint32_t max_launch_blocks_;
  /// Launch functions by metadata size class, selected for the rank's local cell DOF counts.
  std::array<gpu_kernel::CBCD_LaunchFunction, gpu_kernel::CBCD_NUM_LAUNCH_CLASSES>
    launch_functions_{};
  std::array<gpu_kernel::CBCD_LaunchFunction, gpu_kernel::CBCD_NUM_LAUNCH_CLASSES>
    row_launch_functions_{};

  void SelectPackedGrid(gpu_kernel::CBCD_Launch& launch, std::size_t launch_class);
  std::array<std::uint64_t, gpu_kernel::CBCD_NUM_LAUNCH_CLASSES> resident_grid_{};
  unsigned int wave_width_ = 0;
  const char* row_kernel_name_ = nullptr;
  unsigned int row_tile_width_ = 0;
  unsigned int row_items_per_block_ = 0;
  std::uint32_t row_grid_limit_ = 0;
  std::uint32_t row_selection_limit_ = 0;
  std::atomic_flag logged_row_selection_{};
  /// True when a boundary has lagged angular fluxes for this groupset.
  bool has_delayed_boundary_flux_ = false;
  /// True if any local boundary reflects flux for this groupset.
  bool has_reflecting_boundary_flux_ = false;
  std::unique_ptr<CBCD_AsynchronousCommunicator> async_comm_;
  /// Borrowed angle sets, owned by the groupset's angle aggregation.
  std::vector<CBCD_AngleSet*> angle_sets_;
  std::vector<AngleSetLaunch> angle_set_launches_;
  /// Host copy of the sweep arguments indexed by angle set.
  crb::HostVector<gpu_kernel::Arguments<SweepKind::CBC>> host_arguments_;
  /// Device copy of the sweep arguments indexed by angle set.
  crb::DeviceMemory<gpu_kernel::Arguments<SweepKind::CBC>> device_arguments_;
  /// Device table of FLUDS-owned saved-flux pointers indexed by angle set.
  /// Entries remain valid until the chunk is rebuilt and are nullptr when saving is disabled.
  crb::DeviceMemory<double*> device_saved_psi_;
  std::vector<std::unique_ptr<FusedLane>> lanes_;
  std::unique_ptr<CBCD_LaggedExchange> lagged_exchange_;
};

} // namespace opensn
