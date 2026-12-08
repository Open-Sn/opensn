// SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep/boundary/boundary_carrier.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep/boundary/boundary_bank.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep/boundary/reflecting_boundary.h"
#include "modules/linear_boltzmann_solvers/lbs_problem/groupset/lbs_groupset.h"
#include "framework/utils/caliper_scopes.h"
#include "framework/utils/error.h"
#include <algorithm>

namespace opensn
{

BoundaryCarrier::BoundaryCarrier(BoundaryBank& bank, const std::vector<LBSGroupset>& groupsets)
  : bank_(bank)
{
  if (not bank.IsAllocationDisabled())
    throw std::runtime_error("Cannot create a BoundaryCarrier while BoundaryBank allocation is "
                             "enabled.");

  device_boundary_flux_.reserve(groupsets.size());
  device_boundary_flux_.resize(groupsets.size());

  for (const auto& groupset : groupsets)
  {
    auto& host_data = bank[groupset.id].boundary_flux;
    device_boundary_flux_[groupset.id] = crb::DeviceMemory<double>(host_data.size());
  }
}

void
BoundaryCarrier::UploadToDevice(int groupset_id)
{
  auto& host_data = bank_[groupset_id].boundary_flux;
  auto& device_data = device_boundary_flux_[groupset_id];
  if (not cbcd_transfers_.empty() and cbcd_transfers_[groupset_id].stale_unlagged_count != 0)
  {
    UploadCBCDBoundarySources(groupset_id);
    for (const auto& [offset, size] : cbcd_transfers_[groupset_id].delayed_old)
      crb::copy(device_data, host_data, size, offset, offset);
    return;
  }
  crb::copy(device_data, host_data, host_data.size());
  if (not cbcd_transfers_.empty())
  {
    auto& transfers = cbcd_transfers_[groupset_id];
    if (transfers.source_transfer)
      transfers.source_transfer->Record({std::span(host_data).first(transfers.source_size)});
  }
}

void
BoundaryCarrier::DownloadToHost(int groupset_id)
{
  if (not cbcd_transfers_.empty())
  {
    auto& transfers = cbcd_transfers_[groupset_id];
    if (transfers.stale_unlagged_count != 0)
      for (auto& range : transfers.unlagged)
        DownloadCBCDReflectingRange(groupset_id, transfers, range);
    return;
  }

  auto& host_data = bank_[groupset_id].boundary_flux;
  const auto& device_data = device_boundary_flux_[groupset_id];
  crb::copy(host_data, device_data, host_data.size());
}

void
BoundaryCarrier::SetUpCBCDTransfers(
  const std::map<std::uint64_t, std::shared_ptr<SweepBoundary>>& boundaries,
  const std::vector<LBSGroupset>& groupsets,
  bool track_sources)
{
  cbcd_transfers_.resize(bank_.GetSize());
  for (const auto& groupset : groupsets)
  {
    const auto groupset_id = groupset.id;
    auto& transfers = cbcd_transfers_[groupset_id];
    const auto& bank_data = bank_[groupset_id];
    const auto& host = bank_data.boundary_flux;
    transfers.source_size = host.size();
    if (track_sources)
      transfers.source_transfer.emplace();
    for (const auto& [id, boundary] : boundaries)
    {
      if (not boundary->IsReflecting())
        continue;
      const auto& reflecting = dynamic_cast<const ReflectingBoundary&>(*boundary);
      const auto offset =
        static_cast<std::size_t>(reflecting.GetBoundaryFlux(groupset_id) - host.data());
      const auto size = reflecting.GetAngularFluxFieldSize(groupset_id);
      // The source boundaries reserve their storage before reflection adds its flux fields.
      transfers.source_size = std::min(transfers.source_size, offset);
      if (size == 0)
        continue;
      if (reflecting.CountDelayedAngularDOFsOld(groupset_id) == 0)
      {
        transfers.unlagged.push_back({id, {offset, size}});
        continue;
      }

      const auto old_offset = offset + size;
      transfers.delayed_old.push_back({old_offset, size});

      // Each lagged boundary stores NEW before OLD. Extend the spans across adjacent boundaries.
      // The upload can include intervening NEW because the sweep replaces it.
      // The download can include intervening OLD because its value matches the host copy.
      auto& spans = transfers.lagged_transfers;
      if (not spans.empty() and spans.back().upload.offset + spans.back().upload.size == offset)
      {
        auto& [upload, download] = spans.back();
        upload.size = old_offset + size - upload.offset;
        download.size = old_offset - download.offset;
      }
      else
        spans.push_back({{old_offset, size}, {offset, size}});
    }

    for (const auto& [id, boundary] : boundaries)
    {
      if (boundary->IsReflecting())
        continue;
      const auto offset =
        static_cast<std::size_t>(boundary->GetBoundaryFlux(groupset_id) - host.data());
      // Vacuum uses the shared zero row. Isotropic sources use one row.
      const auto rows =
        boundary->GetType() == LBSBoundaryType::ARBITRARY ? groupset.quadrature->GetNumAngles() : 1;
      const auto size = rows * bank_data.groupset_size;
      OpenSnLogicalErrorIf(offset > transfers.source_size or size > transfers.source_size - offset,
                           "Device CBC boundary " + std::to_string(id) +
                             " has storage outside the source prefix.");
    }
  }
}

bool
BoundaryCarrier::HasCBCDDelayedFlux(int groupset_id) const
{
  return not cbcd_transfers_.empty() and not cbcd_transfers_[groupset_id].lagged_transfers.empty();
}

bool
BoundaryCarrier::HasCBCDReflectingFlux(int groupset_id) const
{
  return not cbcd_transfers_.empty() and
         (not cbcd_transfers_[groupset_id].unlagged.empty() or HasCBCDDelayedFlux(groupset_id));
}

void
BoundaryCarrier::UploadCBCDDelayedFlux(int groupset_id)
{
  CaliperRegionScope cali_gpu_transfer_scope("GPUTransfer", CaliperGPUTransferScopeDepth());
  const auto& host = bank_[groupset_id].boundary_flux;
  auto& device = device_boundary_flux_[groupset_id];
  for (const auto& span : cbcd_transfers_[groupset_id].lagged_transfers)
  {
    const auto [offset, size] = span.upload;
    crb::copy(device, host, size, offset, offset);
  }
}

void
BoundaryCarrier::CompleteCBCDBoundarySweep(int groupset_id)
{
  auto& transfers = cbcd_transfers_[groupset_id];
  transfers.stale_unlagged_count = transfers.unlagged.size();
  if (not transfers.unlagged.empty() and ++transfers.sweep_generation == 0)
  {
    // Clear the saved generations before the counter starts again.
    for (auto& range : transfers.unlagged)
      range.host_generation = 0;
    ++transfers.sweep_generation;
  }

  if (transfers.lagged_transfers.empty())
    return;
  CaliperRegionScope cali_gpu_transfer_scope("GPUTransfer", CaliperGPUTransferScopeDepth());
  auto& host = bank_[groupset_id].boundary_flux;
  const auto& device = device_boundary_flux_[groupset_id];
  for (const auto& span : transfers.lagged_transfers)
  {
    const auto [offset, size] = span.download;
    crb::copy(host, device, size, offset, offset);
  }
}

void
BoundaryCarrier::UploadCBCDBoundarySources(int groupset_id)
{
  const auto& host = bank_[groupset_id].boundary_flux;
  auto& device = device_boundary_flux_[groupset_id];
  auto& transfers = cbcd_transfers_[groupset_id];
  const FixedSource source{std::span(host).first(transfers.source_size)};
  if (transfers.source_transfer and transfers.source_transfer->IsCurrent(source, device.get()))
    return;
  crb::copy(device, host, source.values.size());
  if (transfers.source_transfer)
    transfers.source_transfer->Record(source);
}

void
BoundaryCarrier::DownloadCBCDReflectingFlux(int groupset_id, std::uint64_t boundary_id)
{
  auto& transfers = cbcd_transfers_[groupset_id];
  if (transfers.stale_unlagged_count == 0)
    return;
  const auto range =
    std::ranges::find(transfers.unlagged, boundary_id, &UnlaggedRange::boundary_id);
  if (range != transfers.unlagged.end())
    DownloadCBCDReflectingRange(groupset_id, transfers, *range);
}

void
BoundaryCarrier::DownloadCBCDReflectingRange(int groupset_id,
                                             CBCDTransfers& transfers,
                                             UnlaggedRange& range)
{
  if (range.host_generation == transfers.sweep_generation)
    return;

  CaliperRegionScope cali_gpu_transfer_scope("GPUTransfer", CaliperGPUTransferScopeDepth());
  const auto [offset, size] = range.flux;
  auto& host = bank_[groupset_id].boundary_flux;
  const auto& device = device_boundary_flux_[groupset_id];
  crb::copy(host, device, size, offset, offset);
  range.host_generation = transfers.sweep_generation;
  --transfers.stale_unlagged_count;
}

} // namespace opensn
