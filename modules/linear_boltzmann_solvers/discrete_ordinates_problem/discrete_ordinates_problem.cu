// SPDX-FileCopyrightText: 2025 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/discrete_ordinates_problem.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/source_functions/device_source.h"
#include "modules/linear_boltzmann_solvers/lbs_problem/device/device_vector_mirror.h"
#include "modules/linear_boltzmann_solvers/lbs_problem/device/carrier/total_xs_carrier.h"
#include "modules/linear_boltzmann_solvers/lbs_problem/outflow/outflow_carrier.h"
#include "framework/utils/caliper_scopes.h"
#include "framework/utils/error.h"

namespace opensn
{

void
DiscreteOrdinatesProblem::PrepareDeviceSweep(const LBSGroupset& groupset)
{
  CaliperRegionScope transfer("GPUTransfer", CaliperGPUTransferScopeDepth());
  total_xs_carrier_->Refresh(*this);
  const auto block = GetFluxBlock(groupset);
  if (not TakeSourceBlockOnDevice(block))
    GetSourceMomentsPinner()->CopyBlockToDevice(block);
  if (sweep_type_ == "AAH")
    TransferDeviceBoundaryData(groupset.id, true);

  GetPhiPinner()->ZeroBlockOnDevice(block);
  if (TalliesOutflowOnDevice())
    outflow_carrier_->BeginSweep(groupset.first_group, groupset.last_group, num_groups_);
  GetOrCreateDeviceSource().OrderSourceBeforeSweep();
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
    CaptureDeviceSweptFlux(groupset);
  }
  if (TalliesOutflowOnDevice())
    outflow_carrier_->CompleteSweep(groupset.first_group, groupset.last_group);
}

void
DiscreteOrdinatesProblem::CopyPhiAndSrcToDevice(std::size_t flux_block)
{
  if (!use_gpus_)
    return;
  CaliperRegionScope cali_gpu_transfer_scope("GPUTransfer", CaliperGPUTransferScopeDepth());
  total_xs_carrier_->Refresh(*this);
  auto* src = GetSourceMomentsPinner();
  if (not TakeSourceBlockOnDevice(flux_block))
    src->CopyBlockToDevice(flux_block);
  // A sweep adds to the destination flux, which starts at zero. The destination is zeroed on the
  // device, and CopyPhiAndOutflowBackToHost copies all of it to the host.
  GetPhiPinner()->ZeroBlockOnDevice(flux_block);
  caribou::Stream::get_null_stream().synchronize();
  outflow_carrier_->CopyToDevice();
}

void
DiscreteOrdinatesProblem::CopyPhiAndOutflowBackToHost(std::size_t flux_block)
{
  if (!use_gpus_)
    return;
  CaliperRegionScope cali_gpu_transfer_scope("GPUTransfer", CaliperGPUTransferScopeDepth());
  auto* phi = GetPhiPinner();
  if (not IsSweepFluxOnDevice(flux_block))
    phi->CopyBlockFromDevice(flux_block);
  outflow_carrier_->CopyFromDevice();
}

double*
DiscreteOrdinatesProblem::GetPhiBlockDevicePtr(std::size_t flux_block)
{
  return use_gpus_ ? GetPhiPinner()->GetBlockDevicePtr(flux_block) : nullptr;
}

} // namespace opensn
