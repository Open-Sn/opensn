// SPDX-FileCopyrightText: 2024 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep/scheduler/sweep_scheduler.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep/spds/aah.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep/fluds/aah_fluds.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/discrete_ordinates_problem.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep/sweep_setup_error.h"
#include "framework/math/quadratures/angular/product_quadrature.h"
#include "framework/math/quadratures/angular/curvilinear_product_quadrature.h"
#include "framework/logging/log.h"
#include "framework/gpu/device_memory.h"
#include "framework/runtime.h"
#include <algorithm>
#include <unordered_map>

namespace opensn
{

namespace
{

bool
Compare(const RuleValues& a, const RuleValues& b)
{
  if (a.depth_of_graph != b.depth_of_graph)
    return a.depth_of_graph > b.depth_of_graph;
  if (a.sign_of_omegax != b.sign_of_omegax)
    return a.sign_of_omegax > b.sign_of_omegax;
  if (a.sign_of_omegay != b.sign_of_omegay)
    return a.sign_of_omegay > b.sign_of_omegay;
  return a.sign_of_omegaz > b.sign_of_omegaz;
}

bool
CompareCylindrical(const RuleValues& a, const RuleValues& b)
{
  if (a.sign_of_omegax != b.sign_of_omegax)
    return a.sign_of_omegax > b.sign_of_omegax;
  if (a.depth_of_graph != b.depth_of_graph)
    return a.depth_of_graph > b.depth_of_graph;
  if (a.sign_of_omegay != b.sign_of_omegay)
    return a.sign_of_omegay > b.sign_of_omegay;
  if (a.sign_of_omegaz != b.sign_of_omegaz)
    return a.sign_of_omegaz > b.sign_of_omegaz;
  if (a.azimuthal_order != b.azimuthal_order)
    return a.azimuthal_order < b.azimuthal_order;
  return a.set_index < b.set_index;
}

} // namespace

SweepScheduler::SweepScheduler(SchedulingAlgorithm scheduler_type,
                               AngleAggregation& angle_agg,
                               SweepChunk& sweep_chunk,
                               const bool deterministic_sweeps)
  : scheduler_type_(scheduler_type),
    angle_agg_(angle_agg),
    sweep_chunk_(sweep_chunk),
    deterministic_sweeps_(deterministic_sweeps)
{
#ifdef __OPENSN_WITH_GPU__
  if (scheduler_type_ == SchedulingAlgorithm::ASYNC_FIFO)
    detail::RunSweepSetupCollectively([&] { InitializeAlgoAsyncFIFO(); }, "Device CBC worker pool");
#endif

  if (scheduler_type_ == SchedulingAlgorithm::DEPTH_OF_GRAPH)
    InitializeAlgoDOG();

  if (scheduler_type_ == SchedulingAlgorithm::ALL_AT_ONCE)
  {
    pool_.Resize(angle_agg_.GetNumAngleSets());
    execution_order_.reserve(angle_agg_.GetNumAngleSets());
  }

  // Initialize delayed upstream data
  for (auto& angset : angle_agg_)
    angset->InitializeDelayedUpstreamData();

  if (scheduler_type_ == SchedulingAlgorithm::DEPTH_OF_GRAPH)
  {
    const auto* curvi_quad =
      dynamic_cast<const CurvilinearProductQuadrature*>(angle_agg_.GetQuadrature().get());
    if (curvi_quad && angle_agg_.GetQuadrature()->GetDimension() == 2 &&
        angle_agg_.GetCoordinateSystem() == CoordinateSystemType::CYLINDRICAL)
    {
      const auto& following_map = angle_agg_.GetFollowingAngleSetsMap();
      for (const auto& [from, to_set] : following_map)
        for (auto* to : to_set)
          preceding_angle_sets_[to].insert(from);
    }
  }

  // Get local max num messages accross anglesets
  int local_max_num_messages = 0;
  for (auto& angset : angle_agg_)
    local_max_num_messages = std::max(angset->GetMaxBufferMessages(), local_max_num_messages);

  // Reconcile all local maximums
  int global_max_num_messages = 0;
  mpi_comm.all_reduce(local_max_num_messages, global_max_num_messages, mpi::op::max<int>());

  // Propogate items back to sweep buffers
  for (auto& angset : angle_agg_)
    angset->SetMaxBufferMessages(global_max_num_messages);
}

void
SweepScheduler::InitializeAlgoDOG()
{
  const bool is_cylindrical = angle_agg_.GetQuadrature()->GetDimension() == 2 &&
                              angle_agg_.GetCoordinateSystem() == CoordinateSystemType::CYLINDRICAL;

  std::unordered_map<unsigned int, int> angle_order;
  const auto* curvi_quad =
    dynamic_cast<const CurvilinearProductQuadrature*>(angle_agg_.GetQuadrature().get());
  const auto* product_quad =
    dynamic_cast<const ProductQuadrature*>(angle_agg_.GetQuadrature().get());
  if (is_cylindrical && curvi_quad && product_quad)
  {
    int order = 0;
    for (const auto& dir_set : product_quad->GetDirectionMap())
      for (const auto dir_id : dir_set.second)
        angle_order.emplace(dir_id, order++);
  }
  // Load all anglesets in preperation for sorting
  size_t num_anglesets = angle_agg_.GetNumAngleSets();
  for (size_t as = 0; as < num_anglesets; ++as)
  {
    auto angleset = angle_agg_[as];
    const auto& spds = dynamic_cast<const AAH_SPDS&>(angleset->GetSPDS());

    const int loc_depth = spds.GetLocationDepth();

    // Set up rule values
    if (loc_depth >= 0)
    {
      RuleValues new_rule_vals(angleset);
      new_rule_vals.depth_of_graph = loc_depth;
      new_rule_vals.set_index = as;

      const auto& omega = spds.GetOmega();
      new_rule_vals.sign_of_omegax = (omega.x >= 0) ? 2 : 1;
      new_rule_vals.sign_of_omegay = (omega.y >= 0) ? 2 : 1;
      new_rule_vals.sign_of_omegaz = (omega.z >= 0) ? 2 : 1;
      if (is_cylindrical && !angle_order.empty() && angleset->GetNumAngles() == 1)
      {
        const auto angle_idx = angleset->GetAngleIndices().front();
        const auto it = angle_order.find(angle_idx);
        if (it != angle_order.end())
          new_rule_vals.azimuthal_order = it->second;
      }

      rule_values_.push_back(new_rule_vals);
    }
    else
      throw std::runtime_error("InitializeAlgoDOG: Failed to find location depth");
  } // for anglesets

  std::stable_sort(
    rule_values_.begin(), rule_values_.end(), is_cylindrical ? &CompareCylindrical : &Compare);
}

void
SweepScheduler::ScheduleAlgoDOG(SweepChunk& sweep_chunk)
{
  // Reset dependency counter
  for (auto& angle_set : angle_agg_)
    angle_set->ResetDependencyCounter();

  bool finished = false;
  while (not finished)
  {
    finished = true;
    for (auto& rule_value : rule_values_)
    {
      auto angleset = rule_value.angle_set;
      AngleSetStatus status = angleset->AngleSetAdvance(sweep_chunk, AngleSetStatus::EXECUTE);
      if (status != AngleSetStatus::FINISHED)
        finished = false;
    }
  }

  // Receive delayed data
  opensn::mpi_comm.barrier();
  bool received_delayed_data = false;
  while (not received_delayed_data)
  {
    received_delayed_data = true;

    for (auto& angle_set : angle_agg_)
    {
      if (angle_set->FlushSendBuffers() == AngleSetStatus::MESSAGES_PENDING)
        received_delayed_data = false;

      if (not angle_set->ReceiveDelayedData())
        received_delayed_data = false;
    }
  }

  // Reset all
  for (auto& angle_set : angle_agg_)
    angle_set->ResetSweepBuffers();
}

void
SweepScheduler::ScheduleAlgoFIFO(SweepChunk& sweep_chunk)
{
  // Reset dependency counter
  for (auto& angle_set : angle_agg_)
    angle_set->ResetDependencyCounter();

  // Keep working on admitted sets while they can run cells or release a following set.
  // When they stall, admit sets in FIFO order until one makes progress. This also admits
  // dependencies of blocked sets on reflecting boundaries.
  std::vector<AngleSet*> active;
  auto next = angle_agg_.begin();
  while (not active.empty() or next != angle_agg_.end())
  {
    bool progressed = false;
    const auto advance = [&](AngleSet* angle_set)
    {
      const auto status = angle_set->AngleSetAdvance(sweep_chunk, AngleSetStatus::EXECUTE);
      const bool finished = status == AngleSetStatus::FINISHED;
      if (finished or status == AngleSetStatus::EXECUTED_CELLS)
        progressed = true;
      return finished;
    };
    std::erase_if(active, advance);
    while (not progressed and next != angle_agg_.end())
    {
      auto* angle_set = (next++)->get();
      if (not advance(angle_set))
        active.push_back(angle_set);
    }
  }

  // Receive delayed data
  opensn::mpi_comm.barrier();
  bool received_delayed_data = false;
  while (not received_delayed_data)
  {
    received_delayed_data = true;

    for (auto& angle_set : angle_agg_)
    {
      if (angle_set->FlushSendBuffers() == AngleSetStatus::MESSAGES_PENDING)
        received_delayed_data = false;

      if (not angle_set->ReceiveDelayedData())
        received_delayed_data = false;
    }
  }

  // Reset all
  for (auto& angle_set : angle_agg_)
    angle_set->ResetSweepBuffers();
}

#ifndef __OPENSN_WITH_GPU__

void
SweepScheduler::ScheduleAlgoAAO(SweepChunk& /*sweep_chunk*/)
{
  throw std::runtime_error("SweepScheduler::ScheduleAlgoAAO: AAO scheduling is only "
                           "available for builds with GPU support.");
}

void
SweepScheduler::ScheduleAlgoAsyncFIFO(SweepChunk& /*sweep_chunk*/)
{
  throw std::runtime_error("SweepScheduler::ScheduleAlgoAsyncFIFO: ASYNC_FIFO scheduling is only "
                           "available for builds with GPU support.");
}

void
SweepScheduler::ScheduleAlgoAsyncFIFOLagged(SweepChunk& sweep_chunk)
{
  ScheduleAlgoAsyncFIFO(sweep_chunk);
}

void
SweepScheduler::ScheduleAlgoAAOFused(SweepChunk& /*sweep_chunk*/)
{
  throw std::runtime_error("SweepScheduler::ScheduleAlgoAAOFused: ALL_AT_ONCE_FUSED scheduling "
                           "is only available for builds with GPU support.");
}

#endif // __OPENSN_WITH_GPU__

void
SweepScheduler::Sweep()
{
  // Fetch the flux blocks on this thread before any kernel runs, and before BeginSweep reads
  // them; a solver may have redirected them.
  bool prepared = false;
  try
  {
    sweep_chunk_.FetchFluxBlocks();
    sweep_chunk_.BeginSweep();
    prepared = true;
    if (scheduler_type_ == SchedulingAlgorithm::ASYNC_FIFO)
      ScheduleAlgoAsyncFIFO(sweep_chunk_);
    else if (scheduler_type_ == SchedulingAlgorithm::FIRST_IN_FIRST_OUT)
      ScheduleAlgoFIFO(sweep_chunk_);
    else if (scheduler_type_ == SchedulingAlgorithm::ALL_AT_ONCE)
      ScheduleAlgoAAO(sweep_chunk_);
    else if (scheduler_type_ == SchedulingAlgorithm::ALL_AT_ONCE_FUSED)
      ScheduleAlgoAAOFused(sweep_chunk_);
    else if (scheduler_type_ == SchedulingAlgorithm::DEPTH_OF_GRAPH)
      ScheduleAlgoDOG(sweep_chunk_);
    else if (scheduler_type_ == SchedulingAlgorithm::ASYNC_FIFO_LAGGED)
      ScheduleAlgoAsyncFIFOLagged(sweep_chunk_);
    sweep_chunk_.EndSweep();
  }
  catch (...)
  {
    sweep_chunk_.ReleaseMassWeightedSource();
    if (not prepared and
        (scheduler_type_ == SchedulingAlgorithm::FIRST_IN_FIRST_OUT or
         scheduler_type_ == SchedulingAlgorithm::DEPTH_OF_GRAPH) and
        mpi_comm.size() > 1)
      detail::RunSweepStepOrAbort([] { throw; }, "Host sweep preparation");
    throw;
  }
  if (not first_sweep_done_)
  {
    // The first sweep makes the runtime allocate its lazy memory, for example kernel scratch.
    first_sweep_done_ = true;
    LogDeviceMemoryCheck("after the first sweep");
  }

  // Deterministic sweeps have the angular flux and outflows available on the host.
  if (deterministic_sweeps_)
    sweep_chunk_.SetDestinationsFromAngularFlux(angle_agg_);
}

void
SweepScheduler::PrepareForSweep(bool use_boundary_source, bool zero_incoming_delayed_psi)
{
  try
  {
    if (zero_incoming_delayed_psi)
      angle_agg_.ZeroIncomingDelayedPsi();
    angle_agg_.ZeroOutgoingDelayedPsi();
  }
  catch (...)
  {
    if (scheduler_type_ == SchedulingAlgorithm::ASYNC_FIFO or
        scheduler_type_ == SchedulingAlgorithm::ASYNC_FIFO_LAGGED)
      detail::RunSweepStepOrAbort([] { throw; }, "Device CBC delayed flux clear");
    throw;
  }
  sweep_chunk_.ZeroDestinationPsi();
  sweep_chunk_.ZeroDestinationPhi();
  sweep_chunk_.SetBoundarySourceActiveFlag(use_boundary_source);
}

} // namespace opensn
