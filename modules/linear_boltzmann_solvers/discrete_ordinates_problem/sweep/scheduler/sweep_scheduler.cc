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
#include "framework/runtime.h"
#include <algorithm>
#include <cstdlib>
#include <string>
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
    std::size_t num_workers = angle_agg_.GetNumAngleSets();
    if (std::getenv("OPENSN_NUM_THREADS") != nullptr) // NOLINT(concurrency-mt-unsafe)
      num_workers = std::min<std::size_t>(num_workers, std::max(1U, opensn_num_threads));
    pool_.Resize(num_workers);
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
      throw std::runtime_error("SweepScheduler: angle set " + std::to_string(angleset->GetID()) +
                               " of groupset " + std::to_string(angleset->GetGroupsetID()) +
                               " has no location depth.");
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

  // Ordinary CBC messages reuse their tags. No rank may start the next sweep while another
  // rank can still be receiving ordinary messages from this one.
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

  // A stalled set may depend on a set still waiting for admission.
  auto& active = fifo_active_angle_sets_;
  active.clear();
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
  throw std::runtime_error("SweepScheduler: AAO scheduling is only "
                           "available for builds with GPU support.");
}

void
SweepScheduler::ScheduleAlgoAsyncFIFO(SweepChunk& /*sweep_chunk*/)
{
  throw std::runtime_error("SweepScheduler: ASYNC_FIFO scheduling is only "
                           "available for builds with GPU support.");
}

void
SweepScheduler::ScheduleAlgoAAOFused(SweepChunk& /*sweep_chunk*/)
{
  throw std::runtime_error("SweepScheduler: ALL_AT_ONCE_FUSED scheduling "
                           "is only available for builds with GPU support.");
}

#endif // __OPENSN_WITH_GPU__

void
SweepScheduler::PrepareForSolve()
{
  detail::RunSweepSetupCollectively(
    [&]
    {
      if (scheduler_type_ == SchedulingAlgorithm::FIRST_IN_FIRST_OUT)
        fifo_active_angle_sets_.reserve(angle_agg_.GetNumAngleSets());
      sweep_chunk_.FetchFluxBlocks();
      sweep_chunk_.ReserveSweepBuffers();
    },
    [] { return std::string("Sweep preparation failed"); });
}

void
SweepScheduler::Sweep()
{
  try
  {
    const auto prepare = [&]
    {
      // A solver can redirect the flux blocks between sweeps.
      sweep_chunk_.FetchFluxBlocks();
      sweep_chunk_.BeginSweep();
    };
    // Other ranks can already be communicating if preparation fails here.
    if (mpi_comm.size() > 1)
      detail::RunSweepStepOrAbort(prepare, "Sweep preparation");
    else
      prepare();

    if (scheduler_type_ == SchedulingAlgorithm::ASYNC_FIFO)
      ScheduleAlgoAsyncFIFO(sweep_chunk_);
    else if (scheduler_type_ == SchedulingAlgorithm::FIRST_IN_FIRST_OUT)
      ScheduleAlgoFIFO(sweep_chunk_);
    else if (scheduler_type_ == SchedulingAlgorithm::ALL_AT_ONCE)
      ScheduleAlgoAAO(sweep_chunk_);
    else if (scheduler_type_ == SchedulingAlgorithm::ALL_AT_ONCE_FUSED)
      detail::RunSweepStepOrAbort([&] { ScheduleAlgoAAOFused(sweep_chunk_); },
                                  "Fused device AAH sweep");
    else if (scheduler_type_ == SchedulingAlgorithm::DEPTH_OF_GRAPH)
      ScheduleAlgoDOG(sweep_chunk_);
    sweep_chunk_.EndSweep();
    sweep_chunk_.CopyDestinationPsiToHost();
  }
  catch (...)
  {
    sweep_chunk_.ReleaseMassWeightedSource();
    throw;
  }
  // Deterministic sweeps have the angular flux and outflows available on the host.
  if (deterministic_sweeps_)
    sweep_chunk_.SetDestinationsFromAngularFlux(angle_agg_);
}

void
SweepScheduler::PrepareForSweep(bool use_boundary_source,
                                bool zero_incoming_delayed_psi,
                                bool zero_destination_phi)
{
  try
  {
    if (zero_incoming_delayed_psi)
      angle_agg_.ZeroIncomingDelayedPsi();
    angle_agg_.ZeroOutgoingDelayedPsi();
  }
  catch (...)
  {
    if (scheduler_type_ == SchedulingAlgorithm::ASYNC_FIFO)
      detail::RunSweepStepOrAbort([] { throw; }, "Device CBC delayed flux clear");
    throw;
  }
  sweep_chunk_.ZeroDestinationPsi();
  const bool device_scheduler = scheduler_type_ == SchedulingAlgorithm::ASYNC_FIFO or
                                scheduler_type_ == SchedulingAlgorithm::ALL_AT_ONCE or
                                scheduler_type_ == SchedulingAlgorithm::ALL_AT_ONCE_FUSED;
  if (zero_destination_phi and not device_scheduler)
    sweep_chunk_.ZeroDestinationPhi();
  sweep_chunk_.SetBoundarySourceActiveFlag(use_boundary_source);
}

} // namespace opensn
