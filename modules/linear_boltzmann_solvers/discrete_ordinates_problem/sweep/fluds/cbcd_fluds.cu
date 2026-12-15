// SPDX-FileCopyrightText: 2025 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep/fluds/cbcd_fluds.h"
#include "framework/utils/error.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep/fluds/cbcd_face_rows.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/discrete_ordinates_problem.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep/angle_set/cbcd_angle_set.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep/boundary/sweep_boundary.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep/spds/cbc.h"
#include "framework/mesh/mesh/mesh.h"
#include <span>
#include <algorithm>
#include <array>
#include <bit>
#include <deque>
#include <limits>
#include <map>
#include <numeric>
#include <set>
#include <string>
#include <unordered_map>
#include <vector>

namespace opensn
{

namespace
{

constexpr auto max_bank_values = std::numeric_limits<std::size_t>::max() / sizeof(double);

std::size_t
CheckedBankValueCount(std::size_t nodes, std::size_t stride, const char* diagnostic)
{
  if (stride != 0 and nodes > max_bank_values / stride)
    throw std::length_error(diagnostic);
  return nodes * stride;
}

std::size_t
LocalBankValueCount(const CBCD_FLUDSCommonData& common_data, std::size_t stride)
{
  const auto* diagnostic = "Device CBC: the local flux bank exceeds the allocation limit.";
  const auto flux_values =
    CheckedBankValueCount(common_data.GetLocalBankNodes(), stride, diagnostic);
  const auto addresses = common_data.GetNumReceivedChains();
  if (addresses > max_bank_values - flux_values)
    throw std::length_error(diagnostic);
  return flux_values + addresses;
}

} // namespace

struct detail::CBCD_StagedMPI::Storage
{
  Storage(std::size_t ordinary, std::size_t tail_size) : tail_begin(ordinary), tail(tail_size) {}

  const std::size_t tail_begin;
  crb::HostVector<double> tail;
  std::deque<crb::HostVector<double>> slots;
  std::array<std::vector<double*>, std::numeric_limits<int>::digits + 1> available;
  std::unordered_map<double*, std::size_t> slot_buckets;
  crb::Stream stream{crb::StreamCreationFlag::NonBlocking};
  crb::Event copies;
};

detail::CBCD_StagedMPI::CBCD_StagedMPI() = default;
detail::CBCD_StagedMPI::~CBCD_StagedMPI() = default;

void
detail::CBCD_StagedMPI::Allocate(std::size_t ordinary, std::size_t tail)
{
  storage_ = std::make_unique<Storage>(ordinary, tail);
}

double*
detail::CBCD_StagedMPI::TailData(double* /*device*/, std::size_t offset) const
{
  return storage_->tail.data() + (offset - storage_->tail_begin);
}

double*
detail::CBCD_StagedMPI::Acquire(double* device, std::size_t count, Slot& slot)
{
  OpenSnInvalidArgumentIf(count == 0, "Device CBC: empty payload chunk.");
  // Round the capacity only. MPI and the copy use the exact chunk size.
  const auto bucket = std::bit_width(count - 1);
  auto& available = storage_->available;
  auto* const free = std::find_if(available.begin() + bucket,
                                  available.end(),
                                  [](const auto& blocks) { return not blocks.empty(); });
  double* host = nullptr;
  if (free != available.end())
  {
    host = free->back();
    free->pop_back();
  }
  else
  {
    host = storage_->slots.emplace_back(std::bit_ceil(count)).data();
    storage_->slot_buckets.emplace(host, bucket);
  }
  slot = {{host, count}, device};
  return slot.host.data();
}

void
detail::CBCD_StagedMPI::Release(Slot slot)
{
  storage_->available[storage_->slot_buckets.at(slot.host.data())].push_back(slot.host.data());
}

void
detail::CBCD_StagedMPI::CopyToHost(Slot slot)
{
  crb::copy(slot.host, slot.device, storage_->stream);
}

void
detail::CBCD_StagedMPI::CopyToDevice(Slot slot)
{
  crb::copy(slot.device, slot.host, storage_->stream);
}

void
detail::CBCD_StagedMPI::Record()
{
  storage_->stream.record_event(storage_->copies);
}

bool
detail::CBCD_StagedMPI::Complete() const
{
  return storage_->copies.is_completed();
}

void
detail::CBCD_StagedMPI::PrepareSend(double* device, std::size_t offset, std::size_t count)
{
  auto& stream = storage_->stream;
  crb::copy(std::span(TailData(device, offset), count), device + offset, stream);
  stream.synchronize();
}

void
detail::CBCD_StagedMPI::FinishReceive(double* device, std::size_t offset, std::size_t count)
{
  auto& stream = storage_->stream;
  crb::copy(device + offset, std::span(TailData(device, offset), count), stream);
  stream.synchronize();
}

CBCD_NonLocalBank::CBCD_NonLocalBank(const std::vector<std::size_t>& range_sizes,
                                     std::size_t tail_size)
  : range_begin_(range_sizes.size() + 1, 0),
    reserved_(std::make_unique<std::atomic<std::size_t>[]>(range_sizes.size()))
{
  for (std::size_t range = 0; range < range_sizes.size(); ++range)
  {
    if (range_sizes[range] > max_bank_values - range_begin_[range])
      throw std::length_error("Device CBC: the remote flux bank exceeds the allocation limit.");
    range_begin_[range + 1] = range_begin_[range] + range_sizes[range];
  }
  if (tail_size > max_bank_values - range_begin_.back())
    throw std::length_error("Device CBC: the remote flux bank exceeds the allocation limit.");
  const auto size = range_begin_.back() + tail_size;
  if (size == 0)
    return;
  device_storage_ = crb::DeviceMemory<double>(size);
  mpi_buffer_.Allocate(range_begin_.back(), tail_size);
}

void
CBCD_NonLocalBank::Reset()
{
  for (std::size_t range = 0; range < GetNumRanges(); ++range)
    reserved_[range].store(0, std::memory_order_relaxed);
}

void
CBCD_FLUDS::BuildNonLocalBanks(const std::vector<CBCD_FLUDS*>& fluds)
{
  std::set<int> partition_set;
  for (const auto* angle_set_fluds : fluds)
  {
    const auto& partitions = angle_set_fluds->common_data_.GetDestinationPartitions();
    partition_set.insert(partitions.begin(), partitions.end());
  }
  const std::vector<int> partitions(partition_set.begin(), partition_set.end());
  std::vector<std::size_t> outgoing_sizes(partitions.size(), 0);
  std::size_t num_incoming_values = 0;
  for (auto* angle_set_fluds : fluds)
  {
    const auto& common_data = angle_set_fluds->common_data_;
    auto& ranges = angle_set_fluds->outgoing_bank_ranges_;
    ranges.clear();
    for (const auto partition : common_data.GetDestinationPartitions())
      ranges.push_back(static_cast<std::size_t>(
        std::lower_bound(partitions.begin(), partitions.end(), partition) - partitions.begin()));
    const auto stride = angle_set_fluds->GetStrideSize();
    const auto Add = [&](std::size_t& offset, std::size_t nodes)
    {
      const auto count = CheckedBankValueCount(
        nodes, stride, "Device CBC: the remote flux bank exceeds the allocation limit.");
      if (count > max_bank_values - offset)
        throw std::length_error("Device CBC: the remote flux bank exceeds the allocation limit.");
      offset += count;
    };
    for (const auto& face : common_data.GetOutgoingNonlocalFaces())
      Add(outgoing_sizes[ranges[face.destination_index]], face.num_face_nodes);
    Add(num_incoming_values, common_data.GetNumIncomingNonlocalNodes());
  }
  const auto has_remote_lag =
    std::ranges::any_of(fluds,
                        [](const CBCD_FLUDS* flud)
                        {
                          const auto& layout = flud->common_data_.GetLaggedLayout();
                          return not layout.sources.empty() or not layout.destinations.empty();
                        });
  std::shared_ptr<CBCD_LaggedRemoteBank> lagged;
  std::size_t num_lagged_outgoing = 0;
  if (has_remote_lag)
  {
    lagged = std::make_shared<CBCD_LaggedRemoteBank>();
    lagged->incoming_size = BuildLaggedRemoteLayout(fluds, FaceDirection::INCOMING, 0, *lagged);
    const auto num_outgoing_values = std::accumulate(
      outgoing_sizes.begin(),
      outgoing_sizes.end(),
      std::size_t{0},
      [](std::size_t sum, std::size_t size)
      {
        if (size > max_bank_values - sum)
          throw std::length_error("Device CBC: the remote flux bank exceeds the allocation limit.");
        return sum + size;
      });
    lagged->incoming_begin = num_incoming_values;
    if (lagged->incoming_size > max_bank_values / 2)
      throw std::length_error("Device CBC: the lagged receive bank exceeds the allocation limit.");
    num_lagged_outgoing =
      BuildLaggedRemoteLayout(fluds, FaceDirection::OUTGOING, num_outgoing_values, *lagged);
  }
  const auto incoming_tail = lagged ? 2 * lagged->incoming_size : 0;
  const auto incoming = std::make_shared<CBCD_NonLocalBank>(
    std::vector<std::size_t>{num_incoming_values}, incoming_tail);
  const auto outgoing = std::make_shared<CBCD_NonLocalBank>(outgoing_sizes, num_lagged_outgoing);
  if (lagged)
  {
    lagged->incoming = incoming;
    lagged->outgoing = outgoing;
    if (lagged->incoming_size != 0)
      crb::DeviceMemory<double>::zero_fill(lagged->GetReceiveValues(FluxVersion::OLD),
                                           incoming_tail);
  }
  for (auto* angle_set_fluds : fluds)
  {
    angle_set_fluds->nonlocal_incoming_psi_bank_ = incoming;
    angle_set_fluds->nonlocal_outgoing_psi_bank_ = outgoing;
    angle_set_fluds->lagged_remote_bank_ = lagged;
  }
}

std::size_t
CBCD_FLUDS::BuildLaggedRemoteLayout(const std::vector<CBCD_FLUDS*>& fluds,
                                    FaceDirection direction,
                                    std::size_t begin,
                                    CBCD_LaggedRemoteBank& bank)
{
  struct Segment
  {
    std::size_t stride;
    std::size_t nodes;
    std::size_t& offset;
  };
  struct AngleSetLayout
  {
    CBCD_FLUDS& fluds;
    std::vector<std::size_t>& peer_offsets;
    std::vector<std::uint64_t>& face_offsets;
  };

  const bool outgoing = direction == FaceDirection::OUTGOING;
  std::vector<std::vector<std::size_t>> outgoing_offsets(outgoing ? fluds.size() : 0);
  std::vector<AngleSetLayout> layouts;
  layouts.reserve(fluds.size());
  std::map<int, std::vector<Segment>> peers;
  for (std::size_t a = 0; a < fluds.size(); ++a)
  {
    auto& flud = *fluds[a];
    auto& layout = layouts.emplace_back(
      flud,
      outgoing ? outgoing_offsets[a] : flud.lagged_receive_peer_offsets_,
      outgoing ? flud.lagged_outgoing_offsets_ : flud.lagged_incoming_offsets_);
    const auto& lagged = flud.common_data_.GetLaggedLayout();
    const auto& ranges = outgoing ? lagged.destinations : lagged.sources;
    layout.peer_offsets.resize(ranges.size());
    for (std::size_t p = 0; p < ranges.size(); ++p)
      peers[ranges[p].rank].push_back(
        {flud.GetStrideSize(), ranges[p].nodes, layout.peer_offsets[p]});
  }

  auto& ranges = outgoing ? bank.sends : bank.receives;
  auto offset = begin;
  for (const auto& [peer, segments] : peers)
  {
    const auto peer_begin = offset;
    for (const auto& segment : segments)
    {
      const auto size =
        CheckedBankValueCount(segment.nodes,
                              segment.stride,
                              "Device CBC: the lagged flux bank exceeds the allocation limit.");
      if (size > max_bank_values - offset)
        throw std::length_error("Device CBC: the remote flux bank exceeds the allocation limit.");
      segment.offset = offset;
      offset += size;
    }
    ranges.push_back({peer, peer_begin, offset - peer_begin});
  }

  for (auto& [flud, peer_offsets, face_offsets] : layouts)
  {
    const auto& layout = flud.common_data_.GetLaggedLayout();
    const auto& faces = outgoing ? layout.outgoing : layout.incoming;
    const auto& indices = flud.common_data_.GetLaggedRemoteFaceIndices(direction);
    face_offsets.resize(indices.size());
    for (std::size_t i = 0; i < indices.size(); ++i)
    {
      const auto& face = faces[indices[i]];
      face_offsets[i] = peer_offsets[face.peer_index] + face.node_offset * flud.GetStrideSize();
    }
  }
  return offset - begin;
}

double*
CBCD_FLUDS::GetLaggedRemoteReceiveValues(FluxVersion version, std::size_t peer) const
{
  return lagged_remote_bank_->GetReceiveValues(version) + lagged_receive_peer_offsets_[peer];
}

std::uint64_t
CBCD_FLUDS::GetDelayedPsiLayoutIdentifier() const
{
  const auto& layout = common_data_.GetLaggedLayout();
  if (layout.local.empty() and layout.incoming.empty())
    return 0;
  return detail::HashCBCLaggedLayout(
    dynamic_cast<const CBC_SPDS&>(spds_), layout, num_angles_, num_groups_);
}

CBCD_FLUDS::CBCD_FLUDS(std::size_t num_groups,
                       std::size_t num_angles,
                       const CBCD_FLUDSCommonData& common_data)
  : FLUDS(num_groups, num_angles, common_data.GetSPDS()),
    common_data_(common_data),
    local_psi_(LocalBankValueCount(common_data, num_groups_and_angles_)),
    incoming_payload_offsets_(common_data.GetNumIncomingNonlocalFaces())
{
  if (const auto count = GetLaggedLocalValueCount(); count != 0)
    crb::DeviceMemory<double>::zero_fill(GetLaggedLocalFlux(true), 2 * count);
}

namespace
{

auto
GetBoundaryFaceAddress(const CBCD_BoundaryFace& face,
                       SweepBoundary& boundary,
                       AngleSet& angle_set,
                       FaceDirection direction)
{
  const auto NodeOffset = [&](unsigned int node)
  {
    return boundary.GetOffsetToAngleset(FaceNode(face.cell_local_id, face.face_id, node),
                                        angle_set,
                                        direction == FaceDirection::OUTGOING);
  };
  const auto FaceName = [&]
  {
    return "face " + std::to_string(face.face_id) + " of local cell " +
           std::to_string(face.cell_local_id) + " on boundary " + std::to_string(face.boundary_id);
  };
  const auto first = NodeOffset(0);
  std::uint64_t stride = 0;
  if (face.num_face_nodes > 1)
  {
    auto previous = NodeOffset(1);
    OpenSnLogicalErrorIf(previous < first or
                           previous - first > CBCD_BoundaryFaceAddress::stride_mask,
                         "Device CBC: " + FaceName() + " has an out-of-range node stride.");
    stride = previous - first;
    for (unsigned int node = 2; node < face.num_face_nodes; ++node)
    {
      const auto offset = NodeOffset(node);
      OpenSnLogicalErrorIf(offset < previous or offset - previous != stride,
                           "Device CBC: " + FaceName() + " has inconsistent node strides.");
      previous = offset;
    }
  }
  return std::pair{first, stride};
}

template <typename T>
crb::DeviceMemory<T>
UploadBoundaryMap(const std::vector<T>& host)
{
  if (host.empty())
    return {};
  crb::DeviceMemory<T> device(host.size());
  crb::copy(device, host, host.size());
  return device;
}

using BoundaryRun = std::pair<std::size_t, std::uint64_t>;
using StaticBoundaryMaps =
  std::map<std::vector<BoundaryRun>, std::shared_ptr<CBCD_BoundaryFaceAddress>>;

std::shared_ptr<CBCD_BoundaryFaceAddress>
BuildStaticIncomingMap(std::span<const CBCD_BoundaryFace> incoming,
                       AngleSet& angle_set,
                       StaticBoundaryMaps& cache,
                       std::vector<BoundaryRun>& runs)
{
  const auto& boundaries = angle_set.GetBoundaries();
  runs.clear();
  std::size_t end = 0;
  for (const auto& face : incoming)
  {
    auto& boundary = *boundaries.at(face.boundary_id);
    const auto type = boundary.GetType();
    if (type != LBSBoundaryType::VACUUM and type != LBSBoundaryType::ISOTROPIC)
      return {};

    const auto offset =
      boundary.GetOffsetToAngleset(FaceNode(face.cell_local_id, face.face_id, 0), angle_set, false);
    ++end;
    if (not runs.empty() and runs.back().second == offset)
      runs.back().first = end;
    else
      runs.emplace_back(end, offset);
  }

  const auto [entry, inserted] = cache.try_emplace(runs);
  if (inserted)
  {
    std::vector<CBCD_BoundaryFaceAddress> addresses;
    addresses.reserve(incoming.size());
    std::size_t begin = 0;
    for (const auto& [run_end, offset] : entry->first)
    {
      addresses.insert(addresses.end(), run_end - begin, {offset, 0});
      begin = run_end;
    }
    entry->second = UploadBoundaryMap(addresses);
  }
  return entry->second;
}

std::shared_ptr<CBCD_BoundaryFaceAddress>
BuildIncomingMap(std::span<const CBCD_BoundaryFace> incoming,
                 AngleSet& angle_set,
                 StaticBoundaryMaps& cache,
                 std::vector<BoundaryRun>& runs)
{
  if (incoming.empty())
    return {};
  if (auto shared = BuildStaticIncomingMap(incoming, angle_set, cache, runs))
    return shared;

  const auto& boundaries = angle_set.GetBoundaries();
  std::vector<CBCD_BoundaryFaceAddress> addresses;
  addresses.reserve(incoming.size());
  for (const auto& face : incoming)
  {
    auto& boundary = *boundaries.at(face.boundary_id);
    const auto [offset, stride] =
      GetBoundaryFaceAddress(face, boundary, angle_set, FaceDirection::INCOMING);
    addresses.push_back(
      {offset,
       stride | (boundary.IsReflecting() ? CBCD_BoundaryFaceAddress::reflecting : 0) |
         (boundary.IsAngleDependent() ? CBCD_BoundaryFaceAddress::angle_dependent : 0)});
  }
  return UploadBoundaryMap(addresses);
}

crb::DeviceMemory<std::uint64_t>
BuildOutgoingMap(std::span<const CBCD_BoundaryFace> outgoing,
                 AngleSet& angle_set,
                 std::size_t num_words)
{
  const auto& boundaries = angle_set.GetBoundaries();
  std::vector<std::uint64_t> addresses;
  std::size_t next = 0;
  for (const auto& face : outgoing)
  {
    auto& boundary = *boundaries.at(face.boundary_id);
    if (boundary.IsReflecting())
    {
      if (addresses.empty())
        addresses.resize(num_words, CBCD_NONREFLECTING_OUTPUT);
      const auto [offset, stride] =
        GetBoundaryFaceAddress(face, boundary, angle_set, FaceDirection::OUTGOING);
      addresses[next] = offset;
      if (face.num_face_nodes > 1)
        addresses[next + 1] = stride;
    }
    next += cbcd_rows::BoundaryOutputWords(face.num_face_nodes);
  }
  return UploadBoundaryMap(addresses);
}

} // namespace

void
CBCD_FLUDS::BuildGroupsetBoundaryMaps(const std::vector<CBCD_AngleSet*>& angle_sets)
{
  StaticBoundaryMaps static_inputs;
  std::vector<BoundaryRun> runs;
  for (auto* angle_set : angle_sets)
  {
    auto& fluds = dynamic_cast<CBCD_FLUDS&>(angle_set->GetFLUDS());
    const auto& common_data = fluds.common_data_;
    fluds.incoming_boundary_map_ =
      BuildIncomingMap(common_data.GetIncomingBoundaryFaces(), *angle_set, static_inputs, runs);
    fluds.outgoing_boundary_map_ = BuildOutgoingMap(common_data.GetOutgoingBoundaryFaces(),
                                                    *angle_set,
                                                    common_data.GetNumOutgoingBoundaryWords());
  }
}

CBCD_FLUDSPointerSet
CBCD_FLUDS::GetDevicePointerSet() const
{
  CBCD_FLUDSPointerSet pointer_set;
  const auto& mesh = common_data_.GetFaceNodeLayout();
  pointer_set.permutations = mesh.table.get();
  pointer_set.faces_per_cell = mesh.faces_per_cell;
  pointer_set.local_psi = local_psi_.get();
  if (nonlocal_incoming_psi_bank_)
    pointer_set.nonlocal_incoming_psi = nonlocal_incoming_psi_bank_->GetData();
  if (nonlocal_outgoing_psi_bank_)
    pointer_set.nonlocal_outgoing_psi = nonlocal_outgoing_psi_bank_->GetData();
  pointer_set.incoming_boundary_map = incoming_boundary_map_.get();
  pointer_set.outgoing_boundary_map = outgoing_boundary_map_.get();
  pointer_set.stride_size = num_groups_and_angles_;
  return pointer_set;
}

double*
CBCD_FLUDS::GetDeviceChainAddresses() const
{
  return common_data_.GetNumReceivedChains() == 0
           ? nullptr
           : local_psi_.get() + common_data_.GetLocalBankNodes() * GetStrideSize();
}

double*
CBCD_FLUDS::GetLaggedLocalFlux(bool old) const
{
  return local_psi_.get() + common_data_.GetLaggedLocalNodeOffset(old) * GetStrideSize();
}

} // namespace opensn
