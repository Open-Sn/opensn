// SPDX-FileCopyrightText: 2025 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#include "modules/linear_boltzmann_solvers/lbs_problem/lbs_problem.h"
#include "modules/linear_boltzmann_solvers/lbs_problem/device/carrier/mesh_carrier.h"
#include "modules/linear_boltzmann_solvers/lbs_problem/device/carrier/material_source_carrier.h"
#include "modules/linear_boltzmann_solvers/lbs_problem/device/carrier/total_xs_carrier.h"
#include "modules/linear_boltzmann_solvers/lbs_problem/device/device_vector_mirror.h"
#include "modules/linear_boltzmann_solvers/lbs_problem/outflow/outflow_carrier.h"
#include "framework/utils/error.h"
#include "framework/utils/collective_error.h"
#include "framework/utils/caliper_scopes.h"

#include "caribou/main.hpp"
namespace crb = caribou;

namespace opensn
{

namespace
{

bool
CheckIntegratedMemory()
{
  // SYCL reports false: a USM device allocation is not accessible from the host.
  return crb::is_integrated(crb::get_current_device());
}

} // namespace

bool
LBSProblem::HasIntegratedMemory()
{
  static const bool has_integrated_memory = CheckIntegratedMemory();
  return has_integrated_memory;
}

void
LBSProblem::InitializeLocalGPUExtras()
{
  CaliperRegionScope cali_gpu_setup_scope("GPUSetup", CaliperGPUSetupScopeDepth());
  // initialize carriers
  total_xs_carrier_ = std::make_shared<TotalXSCarrier>(*this);
  if (not outflow_carrier_)
    outflow_carrier_ = std::make_shared<OutflowCarrier>(*this);
  mesh_carrier_ = std::make_shared<MeshCarrier>(*this, *total_xs_carrier_, *outflow_carrier_);
  material_source_carrier_ = std::make_shared<MaterialSourceCarrier>(*this);
  source_block_on_device_.reset();
  // initialize pinners
  source_pinner_ = std::make_shared<DeviceVectorMirror<double>>(q_moments_local_);
  phi_pinner_ = std::make_shared<DeviceVectorMirror<double>>(phi_new_local_);
}

void
LBSProblem::InitializeGPUExtras()
{
  if (not use_gpus_)
    return;

  unsigned int global_gpu_dofs = 0;
  mpi_comm.all_reduce(max_cell_dof_count_, global_gpu_dofs, mpi::op::max<unsigned int>());
  if (global_gpu_dofs > max_dofs_gpu)
    throw std::runtime_error(
      GetName() + ": GPU mesh has a cell with " + std::to_string(global_gpu_dofs) +
      " DOFs. The maximum supported per cell is " + std::to_string(max_dofs_gpu) + ".");

  RunWithCollectiveErrors([this] { InitializeLocalGPUExtras(); });
}

void
LBSProblem::ResetGPUCarriers()
{
  // exit if GPU acceleration is not enabled
  if (!use_gpus_)
  {
    return;
  }
  // delete carriers
  total_xs_carrier_.reset();
  outflow_carrier_.reset();
  mesh_carrier_.reset();
  material_source_carrier_.reset();
  source_block_on_device_.reset();
  // delete pinners
  source_pinner_.reset();
  phi_pinner_.reset();
}

void
LBSProblem::RebuildOutflowDependentGPUCarriers()
{
  // exit if GPU acceleration is not enabled
  if (not use_gpus_)
    return;

  RunWithCollectiveErrors(
    [this]
    {
      if (not total_xs_carrier_)
      {
        ResetGPUCarriers();
        InitializeLocalGPUExtras();
        return;
      }
      outflow_carrier_.reset();
      mesh_carrier_.reset();
      outflow_carrier_ = std::make_shared<OutflowCarrier>(*this);
      mesh_carrier_ = std::make_shared<MeshCarrier>(*this, *total_xs_carrier_, *outflow_carrier_);
    });
}

bool
LBSProblem::BuildSourceMomentsOnDevice(const LBSGroupset& groupset,
                                       const GroupsetBlockedSpan<const double>& phi,
                                       SourceFlags terms,
                                       const double* own_block_device,
                                       std::span<const double> initial_block,
                                       const double* initial_block_device) const
{
  if (not SupportsDeviceSourceMoments(terms))
    return false;
  CaliperRegionScope cali_source_scope("GPUSource", CaliperGPUTransferScopeDepth());
  material_source_carrier_->Apply(groupset,
                                  phi,
                                  source_pinner_->GetDevicePtr(),
                                  terms,
                                  own_block_device,
                                  initial_block,
                                  initial_block_device);
  source_block_on_device_ = flux_moment_layout_.GetGroupBlock(groupset.first_group);
  return true;
}

const double*
LBSProblem::GetSourceBlockDevicePtr(std::size_t block) const
{
  return use_gpus_ and source_pinner_ ? source_pinner_->GetBlockDevicePtr(block) : nullptr;
}

bool
LBSProblem::SupportsDeviceSourceMoments(SourceFlags terms) const
{
  return use_gpus_ and material_source_carrier_ and source_pinner_ and
         material_source_carrier_->Supports(*this, terms);
}

bool
LBSProblem::HasCapableDevices()
{
  return crb::get_num_gpus() > 0;
}

} // namespace opensn
