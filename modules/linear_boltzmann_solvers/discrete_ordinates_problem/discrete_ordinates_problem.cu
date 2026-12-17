// SPDX-FileCopyrightText: 2025 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/discrete_ordinates_problem.h"
#include "modules/linear_boltzmann_solvers/lbs_problem/device/device_vector_mirror.h"
#include "modules/linear_boltzmann_solvers/lbs_problem/device/carrier/total_xs_carrier.h"
#include "modules/linear_boltzmann_solvers/lbs_problem/outflow/outflow_carrier.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep/angle_aggregation/angle_aggregation.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep/fluds/fluds.h"
#include <type_traits>
#include "framework/utils/caliper_scopes.h"
#include "framework/utils/error.h"

#include "modules/linear_boltzmann_solvers/lbs_problem/device/carrier/material_source_carrier.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/source_functions/source_function.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/source_functions/transient_source_function.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/iterative_methods/wgs_context.h"
#include "modules/linear_boltzmann_solvers/lbs_problem/compute/lbs_compute.h"
#include "framework/utils/collective_error.h"
#include <algorithm>
#include <cstdint>
#include <cmath>
#include <cstring>
#include <optional>
#include <span>
#include <utility>

namespace opensn
{

namespace
{

template <bool to_sweep>
void
TransferAAHDelayedFlux(const LBSGroupset& groupset,
                       std::span<std::conditional_t<to_sweep, const double, double>> tail)
{
  if (tail.empty())
    return;

  auto stream = caribou::Stream::get_null_stream();
  const auto Transfer = [&](std::span<double> bank, bool on_device)
  {
    OpenSnLogicalErrorIf(bank.size() > tail.size(), "The AAH delayed flux tail is too small.");
    if (bank.empty())
      return;
    if constexpr (to_sweep)
    {
      if (on_device)
        caribou::copy(bank.data(), tail.data(), bank.size(), stream);
      else
        caribou::copy(bank, tail.data(), stream);
    }
    else
    {
      if (on_device)
        caribou::copy(tail.data(), bank.data(), bank.size(), stream);
      else
        caribou::copy(tail.data(), bank, stream);
    }
    tail = tail.subspan(bank.size());
  };

  // Match the standard AngleAggregation order. The resident path excludes reflecting banks.
  const bool integrated = LBSProblem::HasIntegratedMemory();
  for (auto& angle_set : *groupset.angle_agg)
  {
    auto& fluds = angle_set->GetFLUDS();
    Transfer(to_sweep ? fluds.DelayedLocalPsiOld() : fluds.DelayedLocalPsi(), integrated);
  }
  for (auto& angle_set : *groupset.angle_agg)
  {
    auto& fluds = angle_set->GetFLUDS();
    const auto& banks =
      to_sweep ? fluds.DelayedPrelocIOutgoingPsiOld() : fluds.DelayedPrelocIOutgoingPsi();
    for (const auto bank : banks)
      Transfer(bank, LBSProblem::use_gpu_aware_mpi and integrated);
  }
  stream.synchronize();
  OpenSnLogicalErrorIf(not tail.empty(), "The AAH delayed flux tail is too large.");
}

} // namespace

void
DiscreteOrdinatesProblem::ImportDeviceWGSDelayedFlux(const LBSGroupset& groupset,
                                                     std::span<const double> tail)
{
  if (sweep_type_ == "CBC")
    groupset.angle_agg->SetOldDelayedAngularDOFsFromDevice(tail);
  else
    TransferAAHDelayedFlux<true>(groupset, tail);
}

void
DiscreteOrdinatesProblem::ExportDeviceWGSDelayedFlux(const LBSGroupset& groupset,
                                                     std::span<double> tail)
{
  if (sweep_type_ == "CBC")
    groupset.angle_agg->CopyNewDelayedAngularDOFsToDevice(tail);
  else
    TransferAAHDelayedFlux<false>(groupset, tail);
}

DiscreteOrdinatesProblem::DeviceSweepDestination
DiscreteOrdinatesProblem::PrepareDeviceSweep(const LBSGroupset& groupset, bool source_on_device)
{
  CaliperRegionScope transfer("GPUTransfer", CaliperGPUTransferScopeDepth());
  total_xs_carrier_->Refresh(*this);
  const auto block = GetFluxBlock(groupset);
  auto* phi = GetPhiPinner();
  if (source_on_device)
  {
    OpenSnLogicalErrorIf(phi->GetSize() != phi_new_local_.Size() or
                           phi->GetSize() != GetSourceMomentsPinner()->GetSize(),
                         "Device sweep destination extent mismatch.");
  }
  else
  {
    if (not TakeSourceBlockOnDevice(block))
      GetSourceMomentsPinner()->CopyBlockToDevice(block);
    if (device_wgs_sweep_flux_.empty())
      phi->ZeroBlockOnDevice(block);
    else
      caribou::impl::memset_device(device_wgs_sweep_flux_.data(), device_wgs_sweep_flux_.size());
  }
  DeviceSweepDestination destination{{}, source_on_device ? phi->GetDevicePtr() : nullptr};
  if (sweep_type_ == "AAH")
    TransferDeviceBoundaryData(groupset.id, true);
  if (not TalliesOutflowOnDevice())
    return destination;

  destination.outflow =
    outflow_carrier_->BeginSweep(groupset.first_group, groupset.last_group, num_groups_);
  if (not source_on_device)
    OutflowCarrier::ClearOnDevice(
      destination.outflow, groupset.first_group, groupset.GetNumGroups(), num_groups_);
  return destination;
}

void
DiscreteOrdinatesProblem::CopyDeviceSourceMomentsToHost(const LBSGroupset& groupset)
{
  GetSourceMomentsPinner()->CopyBlockFromDevice(GetFluxBlock(groupset));
}

void
DiscreteOrdinatesProblem::FinishDeviceSweep(const LBSGroupset& groupset)
{
  CaliperRegionScope transfer("GPUTransfer", CaliperGPUTransferScopeDepth());
  const auto block = GetFluxBlock(groupset);
  if (not IsSweepFluxOnDevice(block))
  {
    GetPhiPinner()->CopyBlockFromDevice(block);
    if (material_source_carrier_)
      material_source_carrier_->CaptureFlux(*this, block);
  }
  if (TalliesOutflowOnDevice())
    outflow_carrier_->CompleteSweep(groupset.first_group, groupset.last_group);
}

double*
DiscreteOrdinatesProblem::GetPhiBlockDevicePtr(std::size_t flux_block)
{
  return use_gpus_ ? GetPhiPinner()->GetBlockDevicePtr(flux_block) : nullptr;
}

ScopedRestore
DiscreteOrdinatesProblem::BeginDevicePIFissionSource(std::span<const double> phi, double scale)
{
  ScopedRestore scope(
    [this]
    {
      if (material_source_carrier_)
        material_source_carrier_->ClearPIFissionBase();
    });
  RunWithCollectiveErrors([&] { material_source_carrier_->SetPIFissionBase(*this, phi, scale); });
  return scope;
}

void
DiscreteOrdinatesProblem::WaitForDeviceSource(caribou::Stream& stream, std::uint64_t& waited)
{
  if (material_source_carrier_)
    material_source_carrier_->WaitBeforeSweep(stream, waited);
}

void
DiscreteOrdinatesProblem::CheckPIFissionSource()
{
  if (material_source_carrier_)
    material_source_carrier_->CheckPIFissionBase(*this);
}

bool
DiscreteOrdinatesProblem::TryDeviceSource(const LBSGroupset& groupset,
                                          SourceFlags flags,
                                          SourceFunction& source,
                                          const SweepPreparation& prepare,
                                          bool zero_base,
                                          double fission_scale)
{
  for (const auto& [block, xs] : GetBlockID2XSMap())
    OpenSnInvalidArgumentIf(xs->GetNumGroups() < num_groups_,
                            "Device source cross sections for block " + std::to_string(block) +
                              " have too few groups.");

  auto unsupported = flags;
  for (const auto flag : {APPLY_FIXED_SOURCES,
                          APPLY_WGS_SCATTER_SOURCES,
                          APPLY_AGS_SCATTER_SOURCES,
                          APPLY_WGS_FISSION_SOURCES,
                          APPLY_AGS_FISSION_SOURCES,
                          SUPPRESS_WG_SCATTER,
                          ZERO_INCOMING_DELAYED_PSI,
                          APPLY_PREVIOUS_PRECURSOR_SOURCES})
    unsupported.Unset(flag);
  if (not unsupported.Empty())
    return false;
  const auto block = GetFluxBlock(groupset);
  const auto* pi_base = not zero_base and material_source_carrier_
                          ? material_source_carrier_->ActivePIFissionBase()
                          : nullptr;
  const auto q = std::as_const(q_moments_local_).Block(block);
  const bool host_base = not zero_base and not pi_base and
                         std::ranges::any_of(q, [](double value) { return value != 0.0; });

  FixedSource fixed_source;
  const FixedSource* fixed = nullptr;
  if (flags & APPLY_FIXED_SOURCES)
  {
    if (options_.use_src_moments)
    {
      const auto& layout = GetFluxMomentLayout();
      const auto& ext_src_moments = ext_src_moments_local_.Get();
      if (ext_src_moments.empty() and SuppliesSourceMoments())
        return false;
      OpenSnLogicalErrorIf(ext_src_moments.size() != layout.GetStorageSize(),
                           "Device source external source moment extent mismatch.");
      fixed_source = {std::span<const double>(ext_src_moments)
                        .subspan(layout.GetBlockOffset(block), layout.GetBlockSize(block)),
                      ext_src_moments_local_.GetRevision(),
                      block};
      fixed = &fixed_source;
    }
    else if (not GetPointSources().empty() or not GetVolumetricSources().empty())
    {
      const auto HasSourceFunction = [](const auto& object) { return object->HasFunction(); };
      if (std::ranges::any_of(GetPointSources(), HasSourceFunction) or
          std::ranges::any_of(GetVolumetricSources(), HasSourceFunction))
        return false;
      auto& projected = material_source_carrier_->ProjectedFixedSource();
      const auto& layout = GetFluxMomentLayout();
      source.AddAdditionalSources(groupset,
                                  GroupsetBlockedSpan<double>(std::span<double>(projected), layout),
                                  phi_old_local_.ConstBlocks(),
                                  flags);
      // Forward compaction of P0 rows never overwrites an unread source row.
      const auto width = groupset.GetNumGroups();
      const auto nodes = static_cast<std::size_t>(layout.GetNumLocalNodes());
      for (std::size_t node = 0; node < nodes; ++node)
      {
        const auto source_index = layout.MapDOF(node, 0, groupset.first_group);
        if (source_index != node * width)
          std::memmove(projected.data() + node * width,
                       projected.data() + source_index,
                       width * sizeof(double));
      }
      projected.resize(nodes * width);
      if (std::ranges::any_of(projected, [](double value) { return not std::isfinite(value); }))
        return false;
      fixed_source = {projected, 0, 0};
      fixed = &fixed_source;
    }
  }

  const auto effective_dt = dynamic_cast<const TransientSourceFunction*>(&source)
                              ? std::optional<double>{GetTheta() * GetTimeStep()}
                              : std::nullopt;
  material_source_carrier_->Assemble(
    {groupset, flags, effective_dt, fixed, prepare, pi_base, host_base, fission_scale});
  return true;
}
} // namespace opensn
