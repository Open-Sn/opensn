// SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep/angle_set/cbcd_ready_cell.h"
#include "framework/utils/error.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep_chunks/cbcd_sweep_chunk.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep/boundary/boundary_carrier.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep_chunks/gpu_kernel/cbcd_fused_main.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep_chunks/gpu_kernel/row_selection.h"
#include "framework/logging/log.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep/fluds/cbcd_delayed_flux.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep/sweep_setup_error.h"
#include "caliper/cali.h"
#include <tuple>
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <limits>
#include <ranges>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace opensn
{

CBCDSweepChunk::FusedLane::~FusedLane()
{
  if (not stream.try_synchronize())
  {
    try
    {
      log.LogAllError()
        << "Device CBC: a sweep stream reported an error before its lane was destroyed";
    }
    catch (...) // NOLINT(bugprone-empty-catch)
    {
      // Logging can throw on allocation failure even during destruction.
    }
  }
}

namespace
{

template <bool lagged = false>
std::pair<std::uint64_t, std::uint64_t>
CountRemoteFaces(const CBCD_FLUDSCommonData& common_data, std::uint32_t cell)
{
  const auto next = std::uint64_t{cell} + 1;
  std::uint64_t incoming =
    common_data.GetIncomingNonlocalFaceBegin(next) - common_data.GetIncomingNonlocalFaceBegin(cell);
  std::uint64_t outgoing =
    common_data.GetOutgoingNonlocalFaceBegin(next) - common_data.GetOutgoingNonlocalFaceBegin(cell);
  if constexpr (lagged)
  {
    const auto [in_begin, in_end] =
      common_data.GetLaggedRemoteFaceRange(FaceDirection::INCOMING, cell);
    const auto [out_begin, out_end] =
      common_data.GetLaggedRemoteFaceRange(FaceDirection::OUTGOING, cell);
    incoming += in_end - in_begin;
    outgoing += out_end - out_begin;
  }
  return {incoming, outgoing};
}

using gpu_kernel::GetRowBlocks;

} // namespace

CBCDSweepChunk::CBCDSweepChunk(DiscreteOrdinatesProblem& problem,
                               LBSGroupset& groupset,
                               bool time_dependent)
  : SweepChunk(problem.GetPhiNewLocal(),
               problem.GetPsiNewLocal(),
               problem.GetGrid(),
               problem.GetSpatialDiscretization(),
               problem.GetUnitCellMatrices(),
               problem.GetCellTransportViews(),
               problem.GetCellOutflowViews(),
               problem.GetQMomentsLocal(),
               problem.GetFluxMomentLayout().GetGroupBlock(groupset.first_group),
               groupset,
               problem.GetBlockID2XSMap(),
               problem.GetNumMoments(),
               problem.GetMaxCellDOFCount(),
               problem.GetMinCellDOFCount()),
    problem_(problem),
    time_dependent_(time_dependent),
    max_launch_blocks_(crb::get_max_launch_blocks(gpu_kernel::threshold))
{
  CheckDeviceLimits();
  gpu_kernel::CheckAngularFluxCellOffsets(problem_, destination_psi_);
  if (time_dependent_)
    transient_angular_flux_.Initialize(problem, groupset.id);
  auto fluds_by_angle_set = BuildAngleSetLaunches(groupset);
  const auto num_angle_sets = angle_sets_.size();
  CBCD_AngleSet::BuildDeviceAngleIndices(angle_sets_);
  CBCD_FLUDS::BuildGroupsetBoundaryMaps(angle_sets_);
  CBCD_FLUDS::BuildNonLocalBanks(fluds_by_angle_set);
  std::unique_ptr<CBCD_DelayedFlux> delayed_flux;
  if (std::ranges::any_of(fluds_by_angle_set,
                          [](const CBCD_FLUDS* flud)
                          {
                            return flud->GetLaggedLocalValueCount() != 0 or
                                   not flud->GetCommonData().GetLaggedLayout().sources.empty();
                          }))
    delayed_flux = std::make_unique<CBCD_DelayedFlux>(fluds_by_angle_set, angle_sets_);
  // Invalidate the delayed count on every rank, including ranks with no lagged values.
  groupset.angle_agg->SetDeviceDelayedFlux(std::move(delayed_flux));

  const auto message_size = problem_.GetOptions().max_mpi_message_size;
  if (const auto& bank = fluds_by_angle_set.front()->GetLaggedRemoteBank())
    lagged_exchange_ = std::make_unique<CBCD_LaggedExchange>(
      angle_sets_.front()->GetSweepCommunicator(), groupset.id, message_size, *bank);
  CBCD_AngleSet::BuildReflectingDependencies(angle_sets_, *groupset.angle_agg);
  host_arguments_.reserve(num_angle_sets);
  device_arguments_ = crb::DeviceMemory<gpu_kernel::Arguments<SweepKind::CBC>>(num_angle_sets);

  const auto& boundary_carrier = *problem_.GetBoundaryCarrier();
  has_delayed_boundary_flux_ = boundary_carrier.HasCBCDDelayedFlux(groupset.id);
  has_reflecting_boundary_flux_ = boundary_carrier.HasCBCDReflectingFlux(groupset.id);

  SelectKernels(groupset);
  BuildLanes(groupset, fluds_by_angle_set);
}

void
CBCDSweepChunk::CheckDeviceLimits()
{
  if (not crb::supports_device_atomic_add_f64(crb::get_current_device()))
    throw std::runtime_error("Device CBC requires a double-precision device atomic add for flux "
                             "accumulation (SYCL: atomic64 and device scope).");
#ifdef __NVCC__
  if constexpr (gpu_kernel::CBCD_LAUNCH_BYTES > gpu_kernel::CBCD_SMALL_LAUNCH_BYTES)
  {
    if (not crb::driver_supports_large_kernel_parameters())
      throw std::runtime_error("This CUDA CBC build uses large kernel parameters and requires an "
                               "NVIDIA R530 or newer driver with CUDA 12.1 support.");
  }
#endif
  const auto limits = crb::get_launch_limits(crb::Stream::get_null_stream());
  const auto block_limit = std::min(limits.max_block_threads, limits.max_block_x);
  if (gpu_kernel::threshold > block_limit)
    throw std::runtime_error(std::string("Device CBC ") + crb::backend_name +
                             ": fused kernels require " + std::to_string(gpu_kernel::threshold) +
                             " threads per block along x, but the device permits " +
                             std::to_string(block_limit) +
                             ". Use a device supporting this CBC block size.");
  constexpr auto required_parameter_bytes =
    sizeof(gpu_kernel::CBCD_ExplicitArguments<gpu_kernel::CBCD_Launch>);
  if (limits.max_parameter_bytes and *limits.max_parameter_bytes < required_parameter_bytes)
    throw std::runtime_error(std::string("Device CBC ") + crb::backend_name +
                             ": fused kernel class " +
                             std::to_string(gpu_kernel::CBCD_NUM_LAUNCH_CLASSES - 1) +
                             " requires " + std::to_string(required_parameter_bytes) +
                             " explicit parameter bytes, but the device reports " +
                             std::to_string(*limits.max_parameter_bytes) +
                             ". Use a device with sufficient parameter capacity or a qualified "
                             "smaller-metadata CBC build.");
}

std::vector<CBCD_FLUDS*>
CBCDSweepChunk::BuildAngleSetLaunches(LBSGroupset& groupset)
{
  const auto num_angle_sets = groupset.angle_agg->GetNumAngleSets();
  OpenSnLogicalErrorIf(num_angle_sets == 0,
                       "Device CBC: a groupset without angle sets cannot be swept.");
  if (num_angle_sets > std::numeric_limits<std::uint32_t>::max())
    throw std::runtime_error("Device CBC: too many angle sets for the launch metadata.");
  angle_sets_.reserve(num_angle_sets);
  angle_set_launches_.reserve(num_angle_sets);
  std::vector<CBCD_FLUDS*> fluds_by_angle_set;
  fluds_by_angle_set.reserve(num_angle_sets);
  for (auto& as : *(groupset.angle_agg))
  {
    auto* angle_set = dynamic_cast<CBCD_AngleSet*>(as.get());
    auto* fluds = dynamic_cast<CBCD_FLUDS*>(&(angle_set->GetFLUDS()));
    angle_sets_.push_back(angle_set);

    const auto stride = fluds->GetStrideSize();
    const auto grid_size_x =
      gpu_kernel::GetCBCDStrideBlocks(stride, gpu_kernel::threshold, max_launch_blocks_);
    if (grid_size_x == 0)
      throw std::runtime_error("Device CBC: angle set " + std::to_string(angle_sets_.size() - 1) +
                               " has an unsupported angle-group stride of " +
                               std::to_string(stride) + " for a fused launch.");
    const auto block_stride =
      static_cast<unsigned int>(std::min<std::size_t>(stride, gpu_kernel::threshold));
    const auto block_size_x = std::min(gpu_kernel::RoundUp(block_stride), gpu_kernel::threshold);
    const auto block_size_y = gpu_kernel::threshold / block_size_x;

    const auto& common_data = fluds->GetCommonData();
    const bool lagged =
      not common_data.GetLaggedRemoteFaceIndices(FaceDirection::INCOMING).empty() or
      not common_data.GetLaggedRemoteFaceIndices(FaceDirection::OUTGOING).empty();
    const auto num_cells = common_data.GetNumLocalCells();
    if (num_cells > CBCD_REMOTE_FACE_BIT)
      throw std::runtime_error("Device CBC: too many local cells for the launch metadata.");
    const bool remote = lagged or not common_data.GetOutgoingNonlocalFaces().empty() or
                        common_data.GetNumIncomingNonlocalFaces() != 0;
    if (remote)
      for (std::uint32_t cell = 0; cell < num_cells; ++cell)
      {
        const auto [incoming, outgoing] =
          lagged ? CountRemoteFaces<true>(common_data, cell) : CountRemoteFaces(common_data, cell);
        if (not gpu_kernel::CBCD_Launch::Fits(1, std::uint64_t{1} + incoming + outgoing))
          throw std::runtime_error("Device CBC: a cell has more nonlocal faces than a fused launch "
                                   "can hold.");
      }
    angle_set_launches_.push_back(
      {crb::Dim3(block_size_x, block_size_y), grid_size_x, fluds, 0, remote});
    fluds_by_angle_set.push_back(fluds);
  }
  return fluds_by_angle_set;
}

void
CBCDSweepChunk::SelectKernels(const LBSGroupset& groupset)
{
  auto& problem = problem_;
  using namespace gpu_kernel;
  static_assert(CBCD_NUM_LAUNCH_CLASSES == 2);
  const auto ndofs =
    min_num_cell_dofs_ == max_num_cell_dofs_ ? max_num_cell_dofs_ : CBCD_ALL_CELL_DOFS;
  launch_functions_ = CBCDFixedSweepLaunches(ndofs, time_dependent_);
  const bool fixed = launch_functions_.back() != nullptr;
  std::array<CBCDRangeKernel, CBCD_NUM_LAUNCH_CLASSES> range_kernels{};
  if (not fixed)
  {
    const auto SelectRange = [&]<std::size_t launch_class>()
    {
      return time_dependent_ ? SelectCBCDRangeKernel<launch_class, true>(max_num_cell_dofs_)
                             : SelectCBCDRangeKernel<launch_class>(max_num_cell_dofs_);
    };
    range_kernels = { SelectRange.template operator()<0>(), SelectRange.template operator()<1>() };
    for (std::size_t i = 0; i < range_kernels.size(); ++i)
      launch_functions_[i] = range_kernels[i].launch;
    log.LogAllVerbose1() << "Device CBC: groupset " << groupset.id
                         << " uses runtime DOF dispatch for a local maximum of "
                         << max_num_cell_dofs_;
  }
#if defined(__NVCC__) || defined(__HIPCC__)
  wave_width_ = crb::get_warp_size();
  if (min_num_cell_dofs_ == max_num_cell_dofs_ and
      std::ranges::any_of(angle_set_launches_,
                          [&](const auto& plan)
                          { return plan.fluds->GetStrideSize() < wave_width_; }))
  {
    const auto blocks =
      fixed ? CBCDFixedResidentBlocks(ndofs, time_dependent_)
            : std::array{range_kernels[0].resident_blocks(), range_kernels[1].resident_blocks()};
    const auto units = crb::get_num_compute_units(crb::get_current_device());
    for (std::size_t i = 0; i < blocks.size(); ++i)
      resident_grid_[i] = std::uint64_t{units} * blocks[i];
  }
#endif
  const auto groups = groupset.GetNumGroups();
  const auto rows = SelectRowKernel(
    problem,
    groups,
    ndofs,
    [&](bool row_streamed, bool packed_rows, unsigned int tile_width, CellType shape)
    {
#if defined(__NVCC__) || defined(__HIPCC__)
      return std::uint64_t{threshold} *
             CBCDSweepResidentBlocks(ndofs,
                                     row_streamed ? shape : CellType::GHOST,
                                     packed_rows,
                                     tile_width,
                                     time_dependent_);
#else
      static_cast<void>(ndofs);
      static_cast<void>(row_streamed);
      static_cast<void>(packed_rows);
      static_cast<void>(tile_width);
      static_cast<void>(shape);
      return std::uint64_t{threshold};
#endif
    });
  const char* row_kernel_name = nullptr;
  if (rows.tile_width != 0)
  {
    const auto width = rows.tile_width;
    const auto packed_rows = rows.packed;
    if (packed_rows)
    {
      row_launch_.tile_width = width;
      row_launch_.items_per_block = threshold / width;
      row_launch_.grid_limit =
        std::min(max_launch_blocks_,
                 std::numeric_limits<std::uint32_t>::max() / row_launch_.items_per_block);
      for (auto& plan : angle_set_launches_)
      {
        const auto directions = plan.fluds->GetStrideSize() / groups;
        plan.row_tiles_per_cell = directions * GetRowTilesPerAngle(groups, width);
        if (GetRowBlocks(1, plan.row_tiles_per_cell, row_launch_.items_per_block) >
            row_launch_.grid_limit)
        {
          row_launch_.tile_width = 0;
          break;
        }
      }
    }
    if (not packed_rows or row_launch_.tile_width != 0)
    {
      if (not packed_rows)
        row_launch_.grid_limit = max_launch_blocks_;
      row_launch_.functions = CBCDRowSweepLaunches(rows.shape, packed_rows, time_dependent_);
      row_kernel_name = rows.name;
    }
    else
      row_launch_.grid_limit = 0;
  }

  if (row_kernel_name != nullptr)
    log.LogAllVerbose1() << "Device CBC: groupset " << groupset.id << ": selected "
                         << row_kernel_name << ", tile width "
                         << (row_launch_.tile_width != 0 ? row_launch_.tile_width
                                                         : gpu_kernel::ROW_WAVE_SIZE);
  else if (fixed)
    log.LogAllVerbose1() << "Device CBC: groupset " << groupset.id << ": fixed-DOF kernel for "
                         << ndofs << "-DOF cells";
}

void
CBCDSweepChunk::BuildLanes(const LBSGroupset& groupset,
                           const std::vector<CBCD_FLUDS*>& fluds_by_angle_set)
{
  const auto num_angle_sets = angle_sets_.size();
  const auto message_size = problem_.GetOptions().max_mpi_message_size;
  const auto num_workers = CBCD_NumSweepWorkers(num_angle_sets, problem_.GetGPUCBCSweepWorkers());
  async_comm_ =
    std::make_unique<CBCD_AsynchronousCommunicator>(fluds_by_angle_set,
                                                    groupset.id,
                                                    angle_sets_.front()->GetSweepCommunicator(),
                                                    num_workers,
                                                    message_size);
  const auto num_destination_peers = async_comm_->GetNumDestinationPeers();
  for (std::size_t worker = 0; worker < num_workers; ++worker)
  {
    lanes_.push_back(std::make_unique<FusedLane>());
    lanes_.back()->destinations.resize(num_destination_peers);
  }
}

PsiLocalStorage*
CBCDSweepChunk::GetAngularFluxStore()
{
  if (not time_dependent_)
    return SweepChunk::GetAngularFluxStore();
  return transient_angular_flux_.GetStore(*this);
}

void
CBCDSweepChunk::SetDestinationsFromAngularFlux(const AngleAggregation& angle_agg)
{
  if (not time_dependent_)
  {
    SweepChunk::SetDestinationsFromAngularFlux(angle_agg);
    return;
  }
  transient_angular_flux_.RebuildDestinations(*this, angle_agg, problem_.GetTheta());
}

void
CBCDSweepChunk::CopyDestinationPsiToHost()
{
  if (auto* store = GetAngularFluxStore())
    store->CopyToHost(groupset_.id);
}

void
CBCDSweepChunk::StartCommunicator()
{
  for (auto* angle_set : angle_sets_)
    angle_set->SetCommunicator(*async_comm_);
  async_comm_->Start();
}

void
CBCDSweepChunk::StopCommunicator()
{
  async_comm_->Stop();
}

void
CBCDSweepChunk::PollLane(const std::size_t worker_id)
{
  auto& lane = *lanes_[worker_id];
  lane.Poll();
  if (not lane.completed or lane.submitted_destination_peers.empty())
    return;

  CALI_CXX_MARK_SCOPE("CBCDSweepChunk::PublishCompletedFaces");
  auto& comm = *async_comm_;
  for (const auto peer : lane.submitted_destination_peers)
    comm.PublishFaces(peer, worker_id, lane.destinations[peer].next_face);
  lane.submitted_destination_peers.clear();
}

void
CBCDSweepChunk::PrepareDeviceSweep()
{
  if (time_dependent_)
    destination_psi_.CopyToDeviceIfHostChanged(groupset_.id);
  if (has_delayed_boundary_flux_)
    problem_.GetBoundaryCarrier()->UploadCBCDDelayedFlux(groupset_.id);
  RefreshKernelArguments();
}

void
CBCDSweepChunk::RefreshKernelArguments()
{
  CALI_CXX_MARK_SCOPE("CBCDSweepChunk::RefreshKernelArguments");

  host_arguments_.clear();
  auto* store = GetAngularFluxStore();
  for (std::size_t angle_set_id = 0; angle_set_id < angle_sets_.size(); ++angle_set_id)
  {
    host_arguments_.emplace_back(problem_,
                                 groupset_,
                                 *angle_sets_[angle_set_id],
                                 *angle_set_launches_[angle_set_id].fluds,
                                 IsSurfaceSourceActive());
    gpu_kernel::SetAngularFluxArguments(host_arguments_.back(),
                                        problem_,
                                        store,
                                        groupset_.id,
                                        angle_sets_[angle_set_id]->GetAngleIndices().front(),
                                        time_dependent_,
                                        include_rhs_time_term_);
  }
  crb::copy(device_arguments_, host_arguments_, host_arguments_.size());
}

void
CBCDSweepChunk::ExchangeLaggedFaces()
{
  const auto& comm = angle_sets_.front()->GetSweepCommunicator().GetCommunicator();
  detail::RunSweepCollectiveSequence(
    [&] { lagged_exchange_->Exchange(); }, "Device CBC lagged exchange", comm);
}

void
CBCDSweepChunk::AddBatchSlot(const std::size_t worker_id,
                             const std::size_t angle_set_id,
                             const std::uint32_t* local_cell_ids,
                             const std::uint32_t num_ready_cells)
{
  AddBatchSlotImpl<false>(worker_id, angle_set_id, local_cell_ids, num_ready_cells);
}

void
CBCDSweepChunk::AddLaggedBatchSlot(const std::size_t worker_id,
                                   const std::size_t angle_set_id,
                                   const std::uint32_t* local_cell_ids,
                                   const std::uint32_t num_ready_cells)
{
  AddBatchSlotImpl<true>(worker_id, angle_set_id, local_cell_ids, num_ready_cells);
}

template <bool lagged>
[[gnu::always_inline]] inline void
CBCDSweepChunk::AddBatchSlotImpl(const std::size_t worker_id,
                                 const std::size_t angle_set_id,
                                 const std::uint32_t* local_cell_ids,
                                 const std::uint32_t num_ready_cells)
{
  using namespace gpu_kernel;
  using Launch = CBCD_Launch;
  auto& lane = *lanes_[worker_id];
  const auto& launch = angle_set_launches_[angle_set_id];
  auto& fluds = *launch.fluds;
  const auto& common_data = fluds.GetCommonData();
  const auto& outgoing_faces = common_data.GetOutgoingNonlocalFaces();
  const auto* incoming_offsets = fluds.GetIncomingPayloadOffsets();
  const auto stride = fluds.GetStrideSize();
  const std::uint64_t cells_per_block = launch.threads_per_block.y;

  struct SlotSize
  {
    std::uint32_t cells = 0;
    std::uint32_t entries = 0;
    std::uint32_t incoming = 0;
    std::uint32_t faces = 0;
  };
  const auto CountCells = [&](std::span<const std::uint32_t> cells,
                              std::uint32_t limit,
                              std::uint32_t num_free) -> SlotSize
  {
    auto [num_cells, num_entries, num_incoming, num_faces] = SlotSize{};
    if (launch.has_remote_faces)
    {
      while (num_cells < limit)
      {
        std::uint64_t incoming = 0;
        std::uint64_t outgoing = 0;
        if (CBCDReadyCellHasRemoteFace(cells[num_cells]))
          std::tie(incoming, outgoing) =
            CountRemoteFaces<lagged>(common_data, CBCDReadyCellID(cells[num_cells]));
        const auto faces = num_faces + incoming + outgoing;
        const auto entries =
          faces != 0 ? num_cells + 1 + faces : CBCDLocalCellEntries(num_cells + 1);
        if (entries > num_free)
          break;
        ++num_cells;
        num_entries = static_cast<std::uint32_t>(entries);
        num_incoming += static_cast<std::uint32_t>(incoming);
        num_faces = static_cast<std::uint32_t>(faces);
      }
    }
    else
    {
      num_cells = limit;
      num_entries = CBCDLocalCellEntries(limit);
    }
    return {num_cells, num_entries, num_incoming, num_faces};
  };
  const auto EncodeCells = [&](Launch& next,
                               std::span<const std::uint32_t> cells,
                               std::uint32_t first_entry,
                               std::uint32_t num_incoming,
                               std::uint32_t num_faces)
  {
    const auto num_cells = cells.size();
    auto* cell_data = next.words.data() + first_entry;
    if (num_faces == 0)
    {
      for (std::uint32_t i = 0; i < num_cells; i += 2)
        cell_data[i / 2] = EncodeCBCDLocalCells(
          CBCDReadyCellID(cells[i]), i + 1 < num_cells ? CBCDReadyCellID(cells[i + 1]) : 0);
    }
    else
    {
      auto* incoming_payload_offsets = cell_data + num_cells;
      auto* outgoing_payload_offsets = incoming_payload_offsets + num_incoming;
      std::uint32_t first_incoming = 0;
      std::uint32_t first_outgoing = 0;
      for (std::uint32_t i = 0; i < num_cells; ++i)
      {
        const auto cell = CBCDReadyCellID(cells[i]);
        cell_data[i] = Launch::EncodeCellData(cell, first_incoming, first_outgoing);
        if (not CBCDReadyCellHasRemoteFace(cells[i]))
          continue;
        const auto incoming_begin = common_data.GetIncomingNonlocalFaceBegin(cell);
        const auto incoming_end = common_data.GetIncomingNonlocalFaceBegin(cell + 1);
        if (incoming_begin != incoming_end)
          std::copy(incoming_offsets + incoming_begin,
                    incoming_offsets + incoming_end,
                    incoming_payload_offsets + first_incoming);
        first_incoming += incoming_end - incoming_begin;
        if constexpr (lagged)
        {
          const auto [begin, end] =
            common_data.GetLaggedRemoteFaceRange(FaceDirection::INCOMING, cell);
          const auto base = fluds.GetLaggedRemoteBank()->incoming_begin;
          const auto& offsets = fluds.GetLaggedIncomingOffsets();
          for (auto f = begin; f < end; ++f)
            incoming_payload_offsets[first_incoming++] = base + offsets[f];
        }
        const auto outgoing_end = common_data.GetOutgoingNonlocalFaceBegin(cell + 1);
        for (auto f = common_data.GetOutgoingNonlocalFaceBegin(cell); f < outgoing_end; ++f)
        {
          const auto& face = outgoing_faces[f];
          const auto destination_peer = fluds.GetOutgoingBankRange(face.destination_index);
          auto& values = lane.destinations[destination_peer].values;
          if (values == 0)
            lane.destination_peers.push_back(destination_peer);
          outgoing_payload_offsets[first_outgoing] = values;
          const auto num_values = std::size_t{face.num_face_nodes} * stride;
          lane.outgoing_faces.push_back(
            {static_cast<std::uint32_t>(lane.num_launches - 1),
             static_cast<std::uint32_t>(outgoing_payload_offsets + first_outgoing -
                                        next.words.data()),
             destination_peer,
             {static_cast<std::uint32_t>(angle_set_id),
              face.destination_face_index,
              0,
              num_values}});
          ++first_outgoing;
          values += num_values;
        }
        if constexpr (lagged)
        {
          const auto [begin, end] =
            common_data.GetLaggedRemoteFaceRange(FaceDirection::OUTGOING, cell);
          const auto& offsets = fluds.GetLaggedOutgoingOffsets();
          for (auto f = begin; f < end; ++f)
            outgoing_payload_offsets[first_outgoing++] = offsets[f];
        }
      }
    }
  };

  const auto LaunchBlocks = [](const Launch& l) -> std::uint64_t
  { return l.num_slots == 0 ? 0 : l.GetSlotBlockEnd(l.num_slots - 1); };
  auto cells = std::span(local_cell_ids, num_ready_cells);
  while (not cells.empty())
  {
    auto first_cell_entries = std::uint64_t{1};
    const bool remote = launch.has_remote_faces and CBCDReadyCellHasRemoteFace(cells[0]);
    if (remote)
    {
      const auto [incoming, outgoing] =
        CountRemoteFaces<lagged>(common_data, CBCDReadyCellID(cells[0]));
      first_cell_entries += incoming + outgoing;
    }
    if (lane.num_launches == 0 or
        not Launch::Fits(lane.launches[lane.num_launches - 1].num_slots + std::uint64_t{1},
                         lane.launches[lane.num_launches - 1].num_entries + first_cell_entries) or
        max_launch_blocks_ - LaunchBlocks(lane.launches[lane.num_launches - 1]) <
          launch.num_stride_blocks or
        (row_launch_.tile_width != 0 and
         row_launch_.grid_limit - lane.row_blocks <
           GetRowBlocks(1, launch.row_tiles_per_cell, row_launch_.items_per_block)))
    {
      if (lane.num_launches == lane.launches.size())
        lane.launches.emplace_back();
      auto& next = lane.launches[lane.num_launches++];
      next.num_slots = 0;
      next.num_entries = 0;
      lane.row_blocks = 0;
    }
    auto& next = lane.launches[lane.num_launches - 1];

    const std::uint64_t block_begin = LaunchBlocks(next);
    std::uint64_t max_cells =
      (max_launch_blocks_ - block_begin) / launch.num_stride_blocks * cells_per_block;
    if (row_launch_.tile_width != 0)
      max_cells = std::min(max_cells,
                           std::uint64_t{row_launch_.grid_limit - lane.row_blocks} *
                             row_launch_.items_per_block / launch.row_tiles_per_cell);
    const auto num_free =
      static_cast<std::uint32_t>(Launch::FreeWords(next.num_slots + 1, next.num_entries));
    // Two packed local cell IDs per metadata entry.
    constexpr std::uint64_t local_cells_per_entry = 2;
    const auto limit = static_cast<std::uint32_t>(
      std::min({max_cells, std::uint64_t{cells.size()}, local_cells_per_entry * num_free}));
    const auto [num_cells, num_entries, num_incoming, num_faces] =
      CountCells(cells, limit, num_free);
    assert(num_cells != 0);
    const auto first_entry = Launch::num_words - next.num_entries - num_entries;
    EncodeCells(next, cells.first(num_cells), first_entry, num_incoming, num_faces);

    const auto num_cell_blocks = (num_cells + cells_per_block - 1) / cells_per_block;
    const auto block_end = block_begin + num_cell_blocks * launch.num_stride_blocks;
    next.SetSlot(next.num_slots++,
                 {static_cast<std::uint32_t>(block_end),
                  first_entry,
                  num_cells,
                  num_faces == 0 ? CBCD_LOCAL_ONLY : num_incoming,
                  static_cast<std::uint32_t>(angle_set_id),
                  static_cast<std::uint16_t>(launch.threads_per_block.x),
                  static_cast<std::uint16_t>(launch.num_stride_blocks)});
    next.num_entries += num_entries;
    if (row_launch_.tile_width != 0)
      lane.row_blocks +=
        GetRowBlocks(num_cells, launch.row_tiles_per_cell, row_launch_.items_per_block);
    cells = cells.subspan(num_cells);
  }
}

#if defined(__NVCC__) || defined(__HIPCC__)
void
CBCDSweepChunk::SelectPackedGrid(gpu_kernel::CBCD_Launch& launch, std::size_t launch_class)
{
  using namespace gpu_kernel;
  const auto Stride = [&](const CBCD_BatchSlot& slot)
  { return angle_set_launches_[slot.angle_set_id].fluds->GetStrideSize(); };
  SelectCBCDShortStrideGrid(launch, resident_grid_[launch_class], threshold, wave_width_, Stride);
}
#endif

void
CBCDSweepChunk::SubmitFusedLaunch(const std::size_t worker_id)
{
  auto& lane = *lanes_[worker_id];
  if (lane.in_flight or lane.num_launches == 0)
    return;
  assert(lane.submitted_destination_peers.empty());
  CALI_CXX_MARK_SCOPE("CBCDSweepChunk::SubmitFusedLaunch");
  auto& outgoing_bank = *angle_set_launches_.front().fluds->GetNonLocalOutgoingPsiBank();
  for (const auto peer : lane.destination_peers)
  {
    auto& destination = lane.destinations[peer];
    destination.values = outgoing_bank.Reserve(peer, destination.values);
    const auto space = async_comm_->GetOutgoingFaceSpace(peer, worker_id);
    destination.next_face = space.data();
    destination.end = space.data() + space.size();
  }
  for (const auto& face : lane.outgoing_faces)
  {
    auto& destination = lane.destinations[face.destination_peer];
    auto& payload_offset = lane.launches[face.launch].words[face.data_entry];
    payload_offset += destination.values;
    auto record = face.record;
    record.offset = payload_offset;
    assert(destination.next_face != destination.end);
    *destination.next_face = record;
    ++destination.next_face;
  }
  lane.outgoing_faces.clear();
  for (const auto peer : lane.destination_peers)
    lane.destinations[peer].values = 0;
  const auto* arguments = device_arguments_.get();
  // Each lane must wait once per source evaluation, before its first launch.
  problem_.WaitForDeviceSource(lane.stream, lane.source_wait);
#if defined(SYCL_LANGUAGE_VERSION) && defined(__INTEL_LLVM_COMPILER)
  lane.upload_launches.swap(lane.launches);
  auto& launches = lane.upload_launches;
#else
  auto& launches = lane.launches;
#endif
  for (std::size_t i = 0; i < lane.num_launches; ++i)
  {
    auto& launch = launches[i];
    const auto launch_class = gpu_kernel::GetCBCDLaunchClass(
      gpu_kernel::CBCD_LAUNCH_BYTES, launch.num_slots, launch.num_entries);
    const bool rows = row_launch_.grid_limit != 0;
    if (rows)
    {
      if (row_launch_.tile_width != 0)
      {
        std::uint32_t block_end = 0;
        for (std::uint32_t j = 0; j < launch.num_slots; ++j)
        {
          auto slot = launch.GetSlot(j);
          const auto tiles = angle_set_launches_[slot.angle_set_id].row_tiles_per_cell;
          block_end += GetRowBlocks(slot.num_cells, tiles, row_launch_.items_per_block);
          slot.block_end = block_end;
          slot.block_size_x = static_cast<std::uint16_t>(row_launch_.tile_width);
          launch.SetSlot(j, slot);
        }
      }
    }
#if defined(SYCL_LANGUAGE_VERSION) && defined(__INTEL_LLVM_COMPILER)
    lane.stream.memcpy(lane.device_launch.get(), &launch, sizeof(launch));
    gpu_kernel::CBCD_LaunchStream stream{lane.stream, lane.device_launch.get(), lane.grid_blocks};
#else
    if (not rows)
      SelectPackedGrid(launch, launch_class);
    auto& stream = lane.stream;
#endif
    (rows ? row_launch_.functions : launch_functions_)[launch_class](launch, arguments, stream);
  }
  // Record after the final launch so retirement can publish its flux buffers to MPI.
  lane.stream.record_event(lane.completion_event);
  lane.submitted_destination_peers.swap(lane.destination_peers);
  lane.num_launches = 0;
  lane.in_flight = true;
}

} // namespace opensn
