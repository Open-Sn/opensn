// SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/discrete_ordinates_problem.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep/boundary/boundary_carrier.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep/fluds/aahd_fluds.h"
#include "framework/utils/caliper_scopes.h"
#include "framework/utils/collective_error.h"
#include "framework/gpu/device_memory.h"

namespace opensn
{

void
DiscreteOrdinatesProblem::InitializeBoundaryCarrier()
{
  if (not use_gpus_)
    return;
  CaliperRegionScope cali_gpu_setup_scope("GPUSetup", CaliperGPUSetupScopeDepth());
  DeviceMemoryScope memory_scope(DeviceMemoryCategory::BOUNDARIES);
  boundary_carrier_ = std::make_shared<BoundaryCarrier>(boundary_bank_, groupsets_);
  if (sweep_type_ == "CBC")
    boundary_carrier_->SetUpCBCDTransfers(
      sweep_boundaries_, groupsets_, has_time_dependent_boundaries_);
  for (const auto& groupset : groupsets_)
    boundary_carrier_->UploadToDevice(groupset.id);
}

void
DiscreteOrdinatesProblem::TransferDeviceBoundaryData(int groupset_id,
                                                     bool host_to_device,
                                                     bool force)
{
  if (not use_gpus_ or (not has_reflecting_boundaries_ and not force))
    return;
  CaliperRegionScope cali_gpu_transfer_scope("GPUTransfer", CaliperGPUTransferScopeDepth());
  if (host_to_device)
    boundary_carrier_->UploadToDevice(groupset_id);
  else
    boundary_carrier_->DownloadToHost(groupset_id);
}

void
DiscreteOrdinatesProblem::UploadDeviceBoundarySources(int groupset_id)
{
  if (sweep_type_ == "CBC")
  {
    CaliperRegionScope transfer("GPUTransfer", CaliperGPUTransferScopeDepth());
    boundary_carrier_->UploadCBCDBoundarySources(groupset_id);
  }
  else
    TransferDeviceBoundaryData(groupset_id, true, true);
}

void
DiscreteOrdinatesProblem::SynchronizeCBCDReflectingFlux(int groupset_id,
                                                        std::span<const uint64_t> boundary_ids)
{
  if (not use_gpus_ or sweep_type_ != "CBC" or not has_reflecting_boundaries_)
    return;
  RunWithCollectiveErrors(
    [&]
    {
      for (const auto boundary_id : boundary_ids)
        boundary_carrier_->DownloadCBCDReflectingFlux(groupset_id, boundary_id);
    });
}

void
DiscreteOrdinatesProblem::ResetBoundaryCarrier()
{
  boundary_carrier_.reset();
}

void
DiscreteOrdinatesProblem::UpdateAAHD_FLUDSCommonDataWithBoundary()
{
  for (auto& [quadrature, fluds_commondata_list] : quadrature_fluds_commondata_map_)
  {
    for (auto& fluds_commondata : fluds_commondata_list)
    {
      auto* aahdfluds_commondata = dynamic_cast<AAHD_FLUDSCommonData*>(fluds_commondata.get());
      aahdfluds_commondata->UpdateBoundaryAndSyncWithDevice(*discretization_, sweep_boundaries_);
    }
  }
}

} // namespace opensn
