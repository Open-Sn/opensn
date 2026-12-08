// SPDX-FileCopyrightText: 2025 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep/fluds/cbcd_fluds.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep/fluds/cbcd_face_rows.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/discrete_ordinates_problem.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep/angle_set/cbcd_angle_set.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep/boundary/sweep_boundary.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep/spds/cbc.h"
#include "modules/linear_boltzmann_solvers/lbs_problem/device/carrier/mesh_carrier.h"
#include "modules/linear_boltzmann_solvers/lbs_problem/groupset/lbs_groupset.h"
#include "framework/mesh/mesh/mesh.h"
#include "framework/gpu/device_memory.h"
#include "framework/math/unknown_manager/unknown_manager.h"
#include "framework/math/spatial_discretization/spatial_discretization.h"
#include "caliper/cali.h"
#include <algorithm>
#include <span>
#include <cstring>
#include <limits>
#include <map>
#include <numeric>
#include <set>
#include <vector>

namespace opensn
{

namespace
{

constexpr auto max_bank_values = std::numeric_limits<std::size_t>::max() / sizeof(double);

std::size_t
LaggedValueCount(std::size_t nodes, std::size_t stride)
{
  if (stride != 0 and nodes > max_bank_values / stride)
    throw std::length_error("Device CBC: the lagged flux bank exceeds the allocation limit.");
  return nodes * stride;
}

std::size_t
LocalBankValueCount(const CBCD_FLUDSCommonData& common_data, std::size_t stride)
{
  const auto flux_values = LaggedValueCount(common_data.GetLocalBankNodes(), stride);
  const auto addresses = common_data.GetNumReceivedChains();
  if (addresses > max_bank_values - flux_values)
    throw std::length_error("Device CBC: the local flux bank exceeds the allocation limit.");
  return flux_values + addresses;
}

} // namespace

struct detail::CBCD_StagedMPI::Storage
{
  explicit Storage(std::size_t size) : values(size), stream(crb::StreamCreationFlag::NonBlocking) {}

  crb::HostVector<double> values;
  /// On SYCL, the queue uses the context of the default queue that allocated the host and device
  /// banks.
  crb::Stream stream;
};

detail::CBCD_StagedMPI::CBCD_StagedMPI() = default;
detail::CBCD_StagedMPI::~CBCD_StagedMPI() = default;

void
detail::CBCD_StagedMPI::Allocate(std::size_t size)
{
  DeviceMemoryScope memory_scope(DeviceMemoryCategory::COMM_STAGING);
  storage_ = std::make_unique<Storage>(size);
}

double*
detail::CBCD_StagedMPI::GetData(double* /*device*/) const
{
  return storage_ ? storage_->values.data() : nullptr;
}

void
detail::CBCD_StagedMPI::PrepareSend(const double* device, std::size_t offset, std::size_t count)
{
  auto& stream = storage_->stream;
  crb::copy_d2h(storage_->values.data() + offset, device + offset, count, stream);
  stream.synchronize();
}

void
detail::CBCD_StagedMPI::FinishReceive(double* device, ReceiveOffset offset, std::size_t count)
{
  auto& stream = storage_->stream;
  crb::copy_h2d(device + offset, storage_->values.data() + offset, count, stream);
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
  mpi_buffer_.Allocate(size);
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
  DeviceMemoryScope memory_scope(DeviceMemoryCategory::SWEEP_BANKS);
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
    const auto add = [&](std::size_t& offset, std::size_t nodes)
    {
      const auto count = LaggedValueCount(nodes, stride);
      if (count > max_bank_values - offset)
        throw std::length_error("Device CBC: the remote flux bank exceeds the allocation limit.");
      offset += count;
    };
    for (const auto& face : common_data.GetOutgoingNonlocalFaces())
      add(outgoing_sizes[ranges[face.destination_index]], face.num_face_nodes);
    add(num_incoming_values, common_data.GetNumIncomingNonlocalNodes());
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
    lagged->incoming_size = BuildLaggedRemoteLayout(fluds, false, 0, *lagged);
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
    num_lagged_outgoing = BuildLaggedRemoteLayout(fluds, true, num_outgoing_values, *lagged);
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
      crb::zero_device_memory(lagged->GetReceiveValues(true), incoming_tail * sizeof(double));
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
                                    bool outgoing,
                                    std::size_t begin,
                                    CBCD_LaggedRemoteBank& bank)
{
  struct Segment
  {
    std::size_t angle_set;
    std::size_t peer_index;
    std::size_t nodes;
  };
  std::map<int, std::vector<Segment>> peers;
  std::vector<std::vector<std::size_t>> outgoing_offsets;
  if (outgoing)
    outgoing_offsets.resize(fluds.size());
  for (std::size_t a = 0; a < fluds.size(); ++a)
  {
    auto& flud = *fluds[a];
    const auto& layout = flud.common_data_.GetLaggedLayout();
    const auto& ranges = outgoing ? layout.destinations : layout.sources;
    auto& offsets = outgoing ? outgoing_offsets[a] : flud.lagged_receive_peer_offsets_;
    offsets.resize(ranges.size());
    for (std::size_t p = 0; p < ranges.size(); ++p)
      peers[ranges[p].rank].push_back({a, p, ranges[p].nodes});
  }

  auto& ranges = outgoing ? bank.sends : bank.receives;
  auto offset = begin;
  for (const auto& [peer, segments] : peers)
  {
    const auto peer_begin = offset;
    for (const auto& segment : segments)
    {
      auto& flud = *fluds[segment.angle_set];
      const auto stride = flud.GetStrideSize();
      const auto size = LaggedValueCount(segment.nodes, stride);
      if (size > max_bank_values - offset)
        throw std::length_error("Device CBC: the remote flux bank exceeds the allocation limit.");
      if (outgoing)
        outgoing_offsets[segment.angle_set][segment.peer_index] = offset;
      else
        flud.lagged_receive_peer_offsets_[segment.peer_index] = offset;
      offset += size;
    }
    ranges.push_back({peer, peer_begin, offset - peer_begin});
  }

  for (std::size_t a = 0; a < fluds.size(); ++a)
  {
    auto& flud = *fluds[a];
    const auto& layout = flud.common_data_.GetLaggedLayout();
    const auto& faces = outgoing ? layout.outgoing : layout.incoming;
    const auto& peers = outgoing ? outgoing_offsets[a] : flud.lagged_receive_peer_offsets_;
    const auto& indices = flud.common_data_.GetLaggedRemoteFaceIndices(outgoing);
    auto& offsets = outgoing ? flud.lagged_outgoing_offsets_ : flud.lagged_incoming_offsets_;
    offsets.resize(indices.size());
    for (std::size_t i = 0; i < indices.size(); ++i)
    {
      const auto& face = faces[indices[i]];
      offsets[i] = peers[face.peer_index] + face.node_offset * flud.GetStrideSize();
    }
  }
  return offset - begin;
}

double*
CBCD_FLUDS::GetLaggedRemoteReceiveValues(bool old, std::size_t peer) const
{
  return lagged_remote_bank_->GetReceiveValues(old) + lagged_receive_peer_offsets_[peer];
}

std::uint64_t
CBCD_FLUDS::GetDelayedPsiLayoutIdentifier() const
{
  const auto& layout = common_data_.GetLaggedLayout();
  if (layout.local.empty() and layout.incoming.empty())
    return 0;
  return CBC_FLUDSCommonData::HashLaggedLayout(
    dynamic_cast<const CBC_SPDS&>(spds_), layout, num_angles_, num_groups_);
}

CBCD_FLUDS::CBCD_FLUDS(std::size_t num_groups,
                       std::size_t num_angles,
                       const CBCD_FLUDSCommonData& common_data,
                       const SpatialDiscretization& sdm)
  : FLUDS(num_groups, num_angles, common_data.GetSPDS()),
    common_data_(common_data),
    num_saved_psi_values_(sdm.GetNumLocalNodes() * num_groups_and_angles_),
    local_psi_(LocalBankValueCount(common_data, num_groups_and_angles_)),
    incoming_payload_offsets_(common_data.GetNumIncomingNonlocalFaces())
{
  if (const auto count = GetLaggedLocalValueCount(); count != 0)
    crb::zero_device_memory(GetLaggedLocalFlux(true), 2 * count * sizeof(double));
}

void
CBCD_FLUDS::SetSaveAngularFlux(bool save)
{
  if (save == save_angular_flux_)
    return;
  DeviceMemoryScope memory_scope(DeviceMemoryCategory::SWEEP_BANKS);
  host_saved_psi_ =
    save ? crb::HostVector<double>(num_saved_psi_values_) : crb::HostVector<double>();
  device_saved_psi_ =
    save ? crb::DeviceMemory<double>(num_saved_psi_values_) : crb::DeviceMemory<double>();
  save_angular_flux_ = save;
}

void
CBCD_FLUDS::BuildGroupsetBoundaryMaps(const std::vector<CBCD_AngleSet*>& angle_sets)
{
  DeviceMemoryScope memory_scope(DeviceMemoryCategory::FACE_TABLES);
  // Reflecting boundaries assign consecutive IDs to the nodes of each face.
  // Other boundary types give all nodes of a face the same value.
  const auto address =
    [](const CBCD_BoundaryFace& face, SweepBoundary& boundary, AngleSet& angle_set, bool outgoing)
  {
    const auto node_offset = [&](unsigned int node)
    {
      return boundary.GetOffsetToAngleset(
        FaceNode(face.cell_local_id, face.face_id, node), angle_set, outgoing);
    };
    const auto first = node_offset(0);
    std::uint64_t stride = 0;
    if (face.num_face_nodes > 1)
    {
      auto previous = node_offset(1);
      if (previous < first or previous - first > CBCD_BoundaryFaceAddress::stride_mask)
        throw std::logic_error("Device CBC boundary stride is out of range.");
      stride = previous - first;
      for (unsigned int node = 2; node < face.num_face_nodes; ++node)
      {
        const auto offset = node_offset(node);
        if (offset < previous or offset - previous != stride)
          throw std::logic_error("Device CBC boundary face offsets have inconsistent strides.");
        previous = offset;
      }
    }
    return std::pair{first, stride};
  };

  const auto Upload = []<typename T>(crb::DeviceMemory<T>& device, const std::vector<T>& host)
  {
    device = host.empty() ? crb::DeviceMemory<T>() : crb::DeviceMemory<T>(host.size());
    if (not host.empty())
      crb::copy(device, host, host.size());
  };
  // A static run records its end face index and its source offset in the boundary bank.
  using Run = std::pair<std::size_t, std::uint64_t>;
  std::map<std::vector<Run>, std::shared_ptr<CBCD_BoundaryFaceAddress>> static_inputs;
  std::vector<Run> runs;
  for (auto* angle_set : angle_sets)
  {
    auto& fluds = dynamic_cast<CBCD_FLUDS&>(angle_set->GetFLUDS());
    const auto& boundaries = angle_set->GetBoundaries();
    const auto& incoming = fluds.common_data_.GetIncomingBoundaryFaces();

    runs.clear();
    std::size_t end = 0;
    for (const auto& face : incoming)
    {
      auto& boundary = *boundaries.at(face.boundary_id);
      const auto type = boundary.GetType();
      if (type != LBSBoundaryType::VACUUM and type != LBSBoundaryType::ISOTROPIC)
        break;

      const auto offset = boundary.GetOffsetToAngleset(
        FaceNode(face.cell_local_id, face.face_id, 0), *angle_set, false);
      ++end;
      if (not runs.empty() and runs.back().second == offset)
        runs.back().first = end;
      else
        runs.emplace_back(end, offset);
    }

    if (end == incoming.size())
    {
      const auto [entry, inserted] = static_inputs.try_emplace(runs);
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
        crb::DeviceMemory<CBCD_BoundaryFaceAddress> device;
        Upload(device, addresses);
        entry->second = std::move(device);
      }
      fluds.incoming_boundary_map_ = entry->second;
    }
    else
    {
      std::vector<CBCD_BoundaryFaceAddress> addresses;
      addresses.reserve(incoming.size());
      for (const auto& face : incoming)
      {
        auto& boundary = *boundaries.at(face.boundary_id);
        const auto [offset, stride] = address(face, boundary, *angle_set, false);
        addresses.push_back(
          {offset,
           stride | (boundary.IsReflecting() ? CBCD_BoundaryFaceAddress::reflecting : 0) |
             (boundary.IsAngleDependent() ? CBCD_BoundaryFaceAddress::angle_dependent : 0)});
      }
      crb::DeviceMemory<CBCD_BoundaryFaceAddress> device;
      Upload(device, addresses);
      fluds.incoming_boundary_map_ = std::move(device);
    }

    std::vector<std::uint64_t> addresses;
    std::size_t next = 0;
    for (const auto& face : fluds.common_data_.GetOutgoingBoundaryFaces())
    {
      auto& boundary = *boundaries.at(face.boundary_id);
      if (boundary.IsReflecting())
      {
        if (addresses.empty())
          addresses.resize(fluds.common_data_.GetNumOutgoingBoundaryWords(),
                           CBCD_NONREFLECTING_OUTPUT);
        const auto [offset, stride] = address(face, boundary, *angle_set, true);
        addresses[next] = offset;
        if (face.num_face_nodes > 1)
          addresses[next + 1] = stride;
      }
      next += cbcd_rows::BoundaryOutputWords(face.num_face_nodes);
    }
    Upload(fluds.outgoing_boundary_map_, addresses);
  }
}

CBCD_FLUDSPointerSet
CBCD_FLUDS::GetDevicePointerSet() const
{
  CBCD_FLUDSPointerSet pointer_set;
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

void
CBCD_FLUDS::CopySaveAngularFluxToDestinationPsi(DiscreteOrdinatesProblem& problem,
                                                const LBSGroupset& groupset,
                                                AngleSet& angle_set,
                                                crb::Stream& stream)
{
  CALI_CXX_MARK_SCOPE("CBCD_FLUDS::CopySaveAngularFluxToDestinationPsi");

  crb::copy(host_saved_psi_, device_saved_psi_, host_saved_psi_.size(), 0, 0, stream);
  stream.synchronize();

  auto* mesh = problem.GetMeshCarrier();
  auto& destination_psi = problem.GetPsiNewLocal()[groupset.id];
  const auto& discretization = problem.GetSpatialDiscretization();
  const std::size_t groupset_angle_group_stride =
    groupset.psi_uk_man_.GetNumberOfUnknowns() * groupset.GetNumGroups();
  const auto& angle_indices = angle_set.GetAngleIndices();
  const auto num_angles = angle_set.GetNumAngles();
  const std::size_t groups_bytes = num_groups_ * sizeof(double);
  for (const auto& cell_ptr : GetSPDS().GetGrid()->GetLocalCells())
  {
    const auto& cell = *cell_ptr;
    double* dst_psi =
      &destination_psi[discretization.MapDOFLocal(cell, 0, groupset.psi_uk_man_, 0, 0)];
    double* src_psi =
      host_saved_psi_.data() + mesh->saved_psi_offset[cell.local_id] * GetStrideSize();
    const std::uint32_t num_cell_nodes = discretization.GetCellMapping(cell).GetNumNodes();
    for (std::uint32_t i = 0; i < num_cell_nodes; ++i)
    {
      for (std::uint32_t angle_offset = 0; angle_offset < num_angles; ++angle_offset)
      {
        const auto direction_num = angle_indices[angle_offset];
        double* dst = dst_psi + static_cast<std::size_t>(direction_num) * num_groups_;
        double* src = src_psi + static_cast<std::size_t>(angle_offset) * num_groups_;
        std::memcpy(dst, src, groups_bytes);
      }
      dst_psi += groupset_angle_group_stride;
      src_psi += num_groups_and_angles_;
    }
  }
}

} // namespace opensn
