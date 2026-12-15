// SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep/scheduler/sweep_scheduler.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep/angle_set/aahd_angle_set.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep_chunks/aahd_sweep_chunk.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep_chunks/cbcd_sweep_chunk.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep/boundary/boundary_carrier.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/discrete_ordinates_problem.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep/sweep_setup_error.h"
#include "framework/mpi/sweep_communicator.h"
#include "framework/utils/error.h"
#include "framework/logging/log.h"
#include "caribou/main.hpp"
#include "caliper/cali.h"
#include <algorithm>
#include <condition_variable>
#include <cstdlib>
#include <exception>
#include <mutex>
#include <thread>
#include <vector>

namespace opensn
{

namespace
{
void
FinishAAHSweep(AngleAggregation& angle_agg, AAHDSweepChunk& sweep_chunk)
{
  const auto groupset_id = angle_agg.GetGroupsetID();
  for (auto& angle_set : angle_agg)
  {
    auto* aahd_angle_set = dynamic_cast<AAHD_AngleSet*>(angle_set.get());
    aahd_angle_set->WaitForDownstreamAndDelayed();
  }

  sweep_chunk.GetProblem().TransferDeviceBoundaryData(groupset_id, false);

  for (auto& angle_set : angle_agg)
    angle_set->ResetSweepBuffers();
  sweep_chunk.GetProblem().FinishDeviceSweep(sweep_chunk.GetGroupset());
}
} // namespace

void
SweepScheduler::ScheduleAlgoAAO(SweepChunk& sweep_chunk)
{
  auto& aah_sweep_chunk = dynamic_cast<AAHDSweepChunk&>(sweep_chunk);

  // reset dependency counters and pre-post receives for all anglesets
  std::size_t num_anglesets = angle_agg_.GetNumAngleSets();
  execution_order_.resize(num_anglesets);
  for (std::size_t i = 0; i < num_anglesets; ++i)
  {
    auto* aahd_angle_set = dynamic_cast<AAHD_AngleSet*>(angle_agg_[i].get());
    aahd_angle_set->ResetDependencyCounter();
    aahd_angle_set->PrepostReceives();
    execution_order_[i] = i;
  }

  // Work queue: main thread streams ready angle sets in, workers drain it.
  // This preserves pipeline overlap - workers stay live and pick up the next
  // angle set immediately rather than sleeping between batches.
  std::mutex work_mutex;
  std::condition_variable work_cv;
  std::vector<std::size_t> work_queue;
  work_queue.reserve(num_anglesets);
  bool all_dispatched = false;

  pool_.AssignTask(
    [this, &sweep_chunk, &work_mutex, &work_cv, &work_queue, &all_dispatched](std::size_t)
    {
      detail::RunSweepStepOrAbort(
        [&]
        {
          while (true)
          {
            std::size_t as_idx;
            {
              std::unique_lock<std::mutex> lk(work_mutex);
              work_cv.wait(lk, [&] { return not work_queue.empty() or all_dispatched; });
              if (work_queue.empty())
                return;
              as_idx = work_queue.back();
              work_queue.pop_back();
            }
            auto* aahd = dynamic_cast<AAHD_AngleSet*>(angle_agg_[as_idx].get());
            aahd->AngleSetAdvance(sweep_chunk, AngleSetStatus::EXECUTE);
          }
        },
        "Device AAH worker");
    });

  detail::RunSweepStepOrAbort(
    [&]
    {
      const std::size_t pool_size = pool_.GetSize();
      for (std::size_t i = 0; i < pool_size; ++i)
        pool_.Run(i);

      while (not execution_order_.empty())
      {
        for (std::size_t pending = 0; pending < execution_order_.size();)
        {
          auto* angle_set =
            dynamic_cast<AAHD_AngleSet*>(angle_agg_[execution_order_[pending]].get());
          if (angle_set->IsReadyForThreadedSweep())
          {
            {
              std::scoped_lock<std::mutex> lk(work_mutex);
              work_queue.push_back(execution_order_[pending]);
            }
            work_cv.notify_one();
            std::swap(execution_order_[pending], execution_order_.back());
            execution_order_.pop_back();
          }
          else
          {
            ++pending;
          }
        }
      }

      {
        std::scoped_lock<std::mutex> lk(work_mutex);
        all_dispatched = true;
      }
      work_cv.notify_all();
      pool_.WaitAll();
    },
    "Device AAH sweep");

  FinishAAHSweep(angle_agg_, aah_sweep_chunk);
}

void
SweepScheduler::ScheduleAlgoAAOFused(SweepChunk& sweep_chunk)
{
  auto& aah_sweep_chunk = dynamic_cast<AAHDSweepChunk&>(sweep_chunk);

  // Every lane's stream is idle here. The delayed-psi uploads in PrepostReceives go on lane 0. A
  // run may use another lane, so lane 0 is synchronized before any run starts.
  std::size_t num_anglesets = angle_agg_.GetNumAngleSets();
  std::vector<AAHD_AngleSet*> all_anglesets(num_anglesets);
  crb::Stream& setup_stream = aah_sweep_chunk.GetLaneStream(0);
  for (std::size_t i = 0; i < num_anglesets; ++i)
  {
    auto* aahd_angle_set = dynamic_cast<AAHD_AngleSet*>(angle_agg_[i].get());
    aahd_angle_set->ResetDependencyCounter();
    aahd_angle_set->SetFLUDSStream(setup_stream);
    aahd_angle_set->PrepostReceives();
    all_anglesets[i] = aahd_angle_set;
  }
  setup_stream.synchronize();

  // Maximum angle sets per fused run. Each member is one grid-z slice, so this bounds the launch
  // well below the CUDA/HIP grid-z limit (65535) and bounds the per-run slot array at
  // max_batch_width * levels entries.
  // Each member adds one slice of the grid and one slot per level.
  constexpr std::size_t max_batch_width = 256;
  const std::size_t num_lanes = aah_sweep_chunk.NumFusedLanes();
  std::vector<std::vector<AAHD_AngleSet*>> lane_runs(num_lanes);
  // Angle sets that have not started, in angle-set order. Only these are polled for readiness.
  std::vector<AAHD_AngleSet*> pending = all_anglesets;
  std::size_t num_finished = 0;

  // Runs are pipelined. Up to num_lanes runs are in flight, each on its own stream. When a lane is
  // idle, its run's members are completed. This releases their followers and sends their
  // downstream angular fluxes. The angle sets that are ready then start on a free lane. They do
  // not wait for the other runs. A run's members are fixed when it starts, so the run needs no
  // host interaction until it is done.
  while (num_finished < num_anglesets)
  {
    for (std::size_t lane = 0; lane < num_lanes; ++lane)
    {
      auto& run = lane_runs[lane];
      if (run.empty() or not aah_sweep_chunk.IsLaneIdle(lane))
        continue;
      for (auto* as : run)
      {
        as->FinishCompletion(sweep_chunk);
        ++num_finished;
      }
      run.clear();
    }

    for (std::size_t lane = 0; lane < num_lanes; ++lane)
    {
      auto& run = lane_runs[lane];
      if (not run.empty())
        continue;
      crb::Stream& stream = aah_sweep_chunk.GetLaneStream(lane);
      auto still_pending = pending.begin();
      for (auto* as : pending)
      {
        if (run.size() < max_batch_width and as->IsReady())
        {
          as->PrepareForBatch(sweep_chunk, stream);
          run.push_back(as);
        }
        else
          *still_pending++ = as;
      }
      pending.erase(still_pending, pending.end());
      if (run.empty())
        break; // nothing else is ready yet
      aah_sweep_chunk.SubmitBatchRun(lane, run);
    }
  }

  FinishAAHSweep(angle_agg_, aah_sweep_chunk);
}

void
SweepScheduler::InitializeAlgoAsyncFIFO()
{
  auto& cbcd_sweep_chunk = dynamic_cast<CBCDSweepChunk&>(sweep_chunk_);
  pool_.Resize(cbcd_sweep_chunk.NumFusedLanes());
  async_fifo_lagged_ = cbcd_sweep_chunk.HasLaggedExchange();
}

void
SweepScheduler::ScheduleAlgoAsyncFIFO(SweepChunk& sweep_chunk)
{
  if (async_fifo_lagged_)
    ScheduleAlgoAsyncFIFOImpl<true>(sweep_chunk);
  else
    ScheduleAlgoAsyncFIFOImpl<false>(sweep_chunk);
}

template <bool lagged>
[[gnu::always_inline]] inline void
SweepScheduler::ScheduleAlgoAsyncFIFOImpl(SweepChunk& sweep_chunk)
{
  CALI_CXX_MARK_SCOPE("SweepScheduler::ScheduleAlgoAsyncFIFO");

  auto& cbcd_sweep_chunk = dynamic_cast<CBCDSweepChunk&>(sweep_chunk);
  auto& problem = cbcd_sweep_chunk.GetProblem();
  const auto& groupset = cbcd_sweep_chunk.GetGroupset();

  const auto& angle_sets = cbcd_sweep_chunk.GetAngleSets();
  const auto num_angle_sets = angle_sets.size();
  for (auto* angle_set : angle_sets)
    angle_set->ResetSweepBuffers();

  const auto num_workers = pool_.GetSize();
  OpenSnLogicalErrorIf(num_workers != cbcd_sweep_chunk.NumFusedLanes(),
                       "Device CBC: the scheduler has " + std::to_string(num_workers) +
                         " sweep workers but the sweep chunk has " +
                         std::to_string(cbcd_sweep_chunk.NumFusedLanes()) + " lanes.");
  const auto& comm = angle_sets.front()->GetSweepCommunicator().GetCommunicator();
  const auto work =
    [num_workers, num_angle_sets, &angle_sets, &cbcd_sweep_chunk, &comm](std::size_t worker_id)
  {
    const char* operation = "initialize worker angle sets";
    const auto Abort = [&comm]
    {
      comm.abort(EXIT_FAILURE);
      std::terminate();
    };
    try
    {
      std::vector<std::size_t> active_angle_set_ids;
      const auto angle_sets_for_worker =
        num_angle_sets / num_workers + (worker_id < num_angle_sets % num_workers);
      active_angle_set_ids.reserve(angle_sets_for_worker);
      for (std::size_t i = 0; i < angle_sets_for_worker; ++i)
        active_angle_set_ids.push_back(worker_id + i * num_workers);

      while (not active_angle_set_ids.empty())
      {
        operation = "poll lane";
        cbcd_sweep_chunk.PollLane(worker_id);
        bool any_work_done = false;
        for (std::size_t i = 0; i < active_angle_set_ids.size();)
        {
          auto* angle_set = angle_sets[active_angle_set_ids[i]];
          operation = "advance angle set";
          if constexpr (lagged)
            any_work_done |= angle_set->TryAdvanceLaggedStep(cbcd_sweep_chunk, worker_id);
          else
            any_work_done |= angle_set->TryAdvanceOneStep(cbcd_sweep_chunk, worker_id);

          if (angle_set->IsSweepComplete())
          {
            active_angle_set_ids[i] = active_angle_set_ids.back();
            active_angle_set_ids.pop_back();
            continue;
          }

          ++i;
        }
        operation = "submit fused launch";
        cbcd_sweep_chunk.SubmitFusedLaunch(worker_id);
        if (not any_work_done)
          std::this_thread::yield();
      }
    }
    catch (const std::exception& error)
    {
      try
      {
        log.LogAllError() << "Device CBC worker " << worker_id << " failed during " << operation
                          << ": " << error.what();
      }
      catch (...)
      {
        Abort();
      }
      Abort();
    }
    catch (...)
    {
      try
      {
        log.LogAllError() << "Device CBC worker " << worker_id << " failed during " << operation
                          << ": an unknown error occurred";
      }
      catch (...)
      {
        Abort();
      }
      Abort();
    }
  };
  detail::RunSweepStepOrAbort(
    [&]
    {
      cbcd_sweep_chunk.StartCommunicator();
      pool_.ExecuteBatch(work);
      // Drain this sweep's messages before reusing its MPI tags.
      cbcd_sweep_chunk.StopCommunicator();
      if constexpr (lagged)
        cbcd_sweep_chunk.ExchangeLaggedFaces();

      if (cbcd_sweep_chunk.HasReflectingBoundaryFlux())
        problem.GetBoundaryCarrier()->CompleteCBCDBoundarySweep(groupset.id);
      problem.FinishDeviceSweep(groupset);
    },
    "Device CBC sweep",
    comm);
}

} // namespace opensn
