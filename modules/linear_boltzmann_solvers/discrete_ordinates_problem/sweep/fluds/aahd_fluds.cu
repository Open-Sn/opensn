// SPDX-FileCopyrightText: 2025 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep/fluds/aahd_fluds.h"
#include "modules/linear_boltzmann_solvers/lbs_problem/device/carrier/mesh_carrier.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/discrete_ordinates_problem.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep/angle_set/aahd_angle_set.h"
#include "framework/math/quadratures/angular/angular_quadrature.h"
#include "framework/mesh/mesh/mesh.h"
#include <algorithm>
#include <cstring>
#include <numeric>

namespace opensn
{
AAHD_Bank::AAHD_Bank(const AAHD_Bank& other)
  : host_storage(other.host_storage), device_storage(other.device_storage.size())
{
  crb::copy(device_storage, other.device_storage, device_storage.size());
}

AAHD_Bank&
AAHD_Bank::operator=(const AAHD_Bank& other)
{
  if (this != &other)
  {
    host_storage = other.host_storage;
    if (device_storage.size() != other.device_storage.size())
      device_storage = crb::DeviceMemory<double>(other.device_storage.size());
    crb::copy(device_storage, other.device_storage, device_storage.size());
  }
  return *this;
}

void
AAHD_Bank::UploadToDevice()
{
  crb::copy(device_storage, host_storage, host_storage.size());
}

void
AAHD_Bank::UploadToDevice(crb::Stream& stream)
{
  crb::copy(device_storage, host_storage, host_storage.size(), 0, 0, stream);
}

void
AAHD_Bank::DownloadToHost()
{
  crb::copy(host_storage, device_storage, host_storage.size());
}

void
AAHD_Bank::DownloadToHost(crb::Stream& stream)
{
  crb::copy(host_storage, device_storage, host_storage.size(), 0, 0, stream);
}

void
AAHD_Bank::Clear()
{
  host_storage.clear();
  device_storage.reset();
}

AAHD_NonLocalBank::AAHD_NonLocalBank(const std::vector<std::size_t>& loc_sizes,
                                     const std::vector<std::size_t>& loc_offsets,
                                     std::size_t stride)
  : location_sizes(&loc_sizes), location_offsets(&loc_offsets), stride_size(stride)
{
  if constexpr (not LBSProblem::use_gpu_aware_mpi)
    host_storage = crb::HostVector<double>(loc_offsets.back() * stride_size, 0.0);
  device_storage = crb::DeviceMemory<double>(loc_offsets.back() * stride_size);
}

AAHD_DelayedLocalBank::AAHD_DelayedLocalBank(std::size_t size, std::size_t stride_size)
{
  std::size_t num_unknowns = size * stride_size;
  // The sweep reads the old values and writes the new values in the same kernels, through
  // restrict-qualified pointers, so the two must never share storage.
  device_storage = crb::DeviceMemory<double>(num_unknowns);
  device_old_storage = crb::DeviceMemory<double>(num_unknowns);
  if (not LBSProblem::HasIntegratedMemory())
  {
    host_storage = crb::HostVector<double>(num_unknowns);
    host_old_storage = crb::HostVector<double>(num_unknowns);
  }
}

void
AAHD_DelayedLocalBank::UpdateViews(std::span<double>& view, std::span<double>& old_view)
{
  if (LBSProblem::HasIntegratedMemory())
  {
    view = std::span<double>(device_storage.get(), device_storage.size());
    old_view = std::span<double>(device_old_storage.get(), device_old_storage.size());
  }
  else
  {
    view = std::span<double>(host_storage);
    old_view = std::span<double>(host_old_storage);
  }
}

void
AAHD_DelayedLocalBank::SetOldToNew()
{
  if (LBSProblem::HasIntegratedMemory())
    crb::copy(device_storage, device_old_storage, device_storage.size());
  else
    std::memcpy(host_storage.data(), host_old_storage.data(), host_storage.size() * sizeof(double));
}

void
AAHD_DelayedLocalBank::SetNewToOld()
{
  if (LBSProblem::HasIntegratedMemory())
    crb::copy(device_old_storage, device_storage, device_old_storage.size());
  else
    std::memcpy(
      host_old_storage.data(), host_storage.data(), host_old_storage.size() * sizeof(double));
}

void
AAHD_DelayedLocalBank::UploadOldToDevice(crb::Stream& stream)
{
  crb::copy(device_old_storage, host_old_storage, host_old_storage.size(), 0, 0, stream);
}

double*
AAHD_DelayedLocalBank::GetOldDeviceStorage() const
{
  return device_old_storage.get();
}

void
AAHD_NonLocalBank::UpdateViews(std::vector<std::span<double>>& views)
{
  views.resize(location_sizes->size());
  for (std::size_t i = 0; i < location_sizes->size(); ++i)
  {
    if constexpr (LBSProblem::use_gpu_aware_mpi)
    {
      views[i] = std::span<double>(device_storage.get() + (*location_offsets)[i] * stride_size,
                                   (*location_sizes)[i] * stride_size);
    }
    else
    {
      views[i] = std::span<double>(host_storage.data() + (*location_offsets)[i] * stride_size,
                                   (*location_sizes)[i] * stride_size);
    }
  }
}

AAHD_NonLocalDelayedBank::AAHD_NonLocalDelayedBank(const std::vector<std::size_t>& loc_sizes,
                                                   const std::vector<std::size_t>& loc_offsets,
                                                   std::size_t stride)
  : AAHD_NonLocalBank(loc_sizes, loc_offsets, stride)
{
  if (LBSProblem::use_gpu_aware_mpi and LBSProblem::HasIntegratedMemory())
  {
    device_current_storage = crb::DeviceMemory<double>(loc_offsets.back() * stride_size);
  }
  else
  {
    host_current_storage = crb::HostVector<double>(loc_offsets.back() * stride_size, 0.0);
    host_storage = crb::HostVector<double>(loc_offsets.back() * stride_size, 0.0);
  }
}

void
AAHD_NonLocalDelayedBank::UpdateViews(std::vector<std::span<double>>& current_delayed_views,
                                      std::vector<std::span<double>>& old_delayed_views)
{
  current_delayed_views.resize(location_sizes->size());
  old_delayed_views.resize(location_sizes->size());
  if (LBSProblem::use_gpu_aware_mpi and LBSProblem::HasIntegratedMemory())
  {
    for (std::size_t i = 0; i < location_sizes->size(); ++i)
    {
      current_delayed_views[i] =
        std::span<double>(device_current_storage.get() + (*location_offsets)[i] * stride_size,
                          (*location_sizes)[i] * stride_size);
      old_delayed_views[i] =
        std::span<double>(device_storage.get() + (*location_offsets)[i] * stride_size,
                          (*location_sizes)[i] * stride_size);
    }
  }
  else
  {
    for (std::size_t i = 0; i < location_sizes->size(); ++i)
    {
      current_delayed_views[i] =
        std::span<double>(host_current_storage.data() + (*location_offsets)[i] * stride_size,
                          (*location_sizes)[i] * stride_size);
      old_delayed_views[i] =
        std::span<double>(host_storage.data() + (*location_offsets)[i] * stride_size,
                          (*location_sizes)[i] * stride_size);
    }
  }
}

void
AAHD_NonLocalDelayedBank::SetOldToNew()
{
  if (LBSProblem::use_gpu_aware_mpi and LBSProblem::HasIntegratedMemory())
    crb::copy(device_current_storage, device_storage, device_storage.size());
  else
    std::memcpy(
      host_current_storage.data(), host_storage.data(), host_storage.size() * sizeof(double));
}

void
AAHD_NonLocalDelayedBank::SetNewToOld()
{
  if (LBSProblem::use_gpu_aware_mpi and LBSProblem::HasIntegratedMemory())
    crb::copy(device_storage, device_current_storage, device_storage.size());
  else
    std::memcpy(
      host_storage.data(), host_current_storage.data(), host_storage.size() * sizeof(double));
}

AAHD_FLUDS::AAHD_FLUDS(unsigned int num_groups,
                       std::size_t num_angles,
                       const AAHD_FLUDSCommonData& common_data,
                       bool energy_slope)
  : FLUDS(num_groups, num_angles, common_data.GetSPDS()),
    common_data_(common_data),
    node_stride_((energy_slope ? 2 : 1) * num_groups_and_angles_),
    local_psi_(common_data_.GetLocalNodeStackSize() * node_stride_),
    nonlocal_incoming_psi_bank_(common_data_.GetNumNonLocalIncomingNodes(),
                                common_data_.GetNonLocalIncomingNodeOffsets(),
                                node_stride_),
    nonlocal_outgoing_psi_bank_(common_data_.GetNumNonLocalOutgoingNodes(),
                                common_data_.GetNonLocalOutgoingNodeOffsets(),
                                node_stride_)
{
  nonlocal_outgoing_psi_bank_.UpdateViews(deplocI_outgoing_psi_view_);
  nonlocal_incoming_psi_bank_.UpdateViews(prelocI_outgoing_psi_view_);
}

void
AAHD_FLUDS::AllocateDelayedLocalPsi()
{
  delayed_local_psi_bank_ =
    AAHD_DelayedLocalBank(common_data_.GetNumDelayedLocalNodes(), node_stride_);
  delayed_local_psi_bank_.UpdateViews(delayed_local_psi_view_, delayed_local_psi_old_view_);
}

void
AAHD_FLUDS::AllocateDelayedPrelocIOutgoingPsi()
{
  nonlocal_delayed_incoming_psi_bank_ =
    AAHD_NonLocalDelayedBank(common_data_.GetNumNonLocalDelayedIncomingNodes(),
                             common_data_.GetNonLocalDelayedIncomingNodeOffsets(),
                             node_stride_);
  nonlocal_delayed_incoming_psi_bank_.UpdateViews(delayed_prelocI_outgoing_psi_view_,
                                                  delayed_prelocI_outgoing_psi_old_view_);
}

void
AAHD_FLUDS::SetDelayedOutgoingPsiOldToNew()
{
  nonlocal_delayed_incoming_psi_bank_.SetOldToNew();
}

void
AAHD_FLUDS::SetDelayedOutgoingPsiNewToOld()
{
  nonlocal_delayed_incoming_psi_bank_.SetNewToOld();
}

void
AAHD_FLUDS::SetDelayedLocalPsiOldToNew()
{
  delayed_local_psi_bank_.SetOldToNew();
}

void
AAHD_FLUDS::SetDelayedLocalPsiNewToOld()
{
  delayed_local_psi_bank_.SetNewToOld();
}

template <typename Fn>
void
AAHD_FLUDS::ForEachDelayedIncomingNode(const Fn& fn) const
{
  // An incoming face node of the reading (downwind) cell maps to its delayed storage slot. Each
  // slot holds every direction and group of the angle set, direction-major, and then their energy
  // slopes if stored.
  for (const auto& node : common_data_.GetDelayedIncomingNodes())
    fn(node.cell_local_id,
       node.face,
       node.face_node,
       node.location,
       static_cast<std::size_t>(node.node) * node_stride_);
}

void
AAHD_FLUDS::AddToNewDelayedValues(const DelayedFluxCorrection& correction,
                                  const std::size_t slot_offset)
{
  ForEachDelayedIncomingNode(
    [&](
      std::uint32_t cell_local_id, unsigned int f, unsigned int fnode, int loc, std::size_t offset)
    {
      double* slot = (loc < 0 ? delayed_local_psi_view_.data()
                              : delayed_prelocI_outgoing_psi_view_[loc].data()) +
                     offset + slot_offset;
      for (unsigned int g = 0; g < num_groups_; ++g)
      {
        const double delta = correction(cell_local_id, f, fnode, g);
        if (delta == 0.0)
          continue;
        for (std::size_t n = 0; n < num_angles_; ++n)
          slot[n * num_groups_ + g] += delta;
      }
    });
}

void
AAHD_FLUDS::CorrectNewDelayedAngularFlux(const DelayedFluxCorrection& correction)
{
  AddToNewDelayedValues(correction, 0);
}

void
AAHD_FLUDS::AddToNewDelayedAngularSlope(const DelayedFluxCorrection& correction)
{
  if (node_stride_ > num_groups_and_angles_)
    AddToNewDelayedValues(correction, num_groups_and_angles_);
}

void
AAHD_FLUDS::TallyDelayedIncomingCurrent(const AngularQuadrature& quadrature,
                                        const std::vector<std::uint32_t>& angle_indices,
                                        const bool subtract_old,
                                        const DelayedCurrentTally& tally) const
{
  OpenSnLogicalErrorIf(angle_indices.size() != num_angles_,
                       "AAHD_FLUDS: the number of directions does not match the FLUDS.");
  const auto& grid = *spds_.GetGrid();
  const auto& omegas = quadrature.GetOmegas();
  const auto& weights = quadrature.GetWeights();

  std::vector<double> inward_weights(num_angles_);
  ForEachDelayedIncomingNode(
    [&](
      std::uint32_t cell_local_id, unsigned int f, unsigned int fnode, int loc, std::size_t offset)
    {
      const double* psi_new = (loc < 0 ? delayed_local_psi_view_.data()
                                       : delayed_prelocI_outgoing_psi_view_[loc].data()) +
                              offset;
      const double* psi_old = (loc < 0 ? delayed_local_psi_old_view_.data()
                                       : delayed_prelocI_outgoing_psi_old_view_[loc].data()) +
                              offset;

      // -w_n Omega_n . n, the factor of the upwind flux in the face term of the sweep
      const auto& normal = grid.GetLocalCell(cell_local_id).faces[f].normal;
      for (std::size_t n = 0; n < num_angles_; ++n)
        inward_weights[n] = -weights[angle_indices[n]] * omegas[angle_indices[n]].Dot(normal);

      for (unsigned int g = 0; g < num_groups_; ++g)
      {
        double current = 0.0;
        for (std::size_t n = 0; n < num_angles_; ++n)
        {
          const auto idx = n * num_groups_ + g;
          current +=
            inward_weights[n] * (subtract_old ? psi_new[idx] - psi_old[idx] : psi_new[idx]);
        }
        tally(cell_local_id, f, fnode, g, current);
      }
    });
}

void
AAHD_FLUDS::CopyDelayedPsiToDevice()
{
  if (not LBSProblem::HasIntegratedMemory())
    delayed_local_psi_bank_.UploadOldToDevice(stream_);
  if (not(LBSProblem::use_gpu_aware_mpi and LBSProblem::HasIntegratedMemory()))
    nonlocal_delayed_incoming_psi_bank_.UploadToDevice(stream_);
}

void
AAHD_FLUDS::CopyNonLocalIncomingPsiToDevice()
{
  if constexpr (not LBSProblem::use_gpu_aware_mpi)
    nonlocal_incoming_psi_bank_.UploadToDevice(stream_);
}

AAHD_FLUDSPointerSet
AAHD_FLUDS::GetDevicePointerSet()
{
  AAHD_FLUDSPointerSet pointer_set;
  // local psi
  pointer_set.local_psi = local_psi_.get();
  if (common_data_.GetLocalNodeStackSize() > 0)
    assert(pointer_set.local_psi != nullptr);
  // delayed local psi
  pointer_set.delayed_local_psi = delayed_local_psi_bank_.device_storage.get();
  pointer_set.delayed_local_psi_old = delayed_local_psi_bank_.GetOldDeviceStorage();
  if (common_data_.GetNumDelayedLocalNodes() > 0)
  {
    assert(pointer_set.delayed_local_psi != nullptr);
    assert(pointer_set.delayed_local_psi_old != nullptr);
  }
  // non-local psi
  pointer_set.nonlocal_incoming_psi = nonlocal_incoming_psi_bank_.device_storage.get();
  if (common_data_.GetNonLocalIncomingNodeOffsets().back() > 0)
  {
    assert(pointer_set.nonlocal_incoming_psi != nullptr);
  }
  pointer_set.nonlocal_delayed_incoming_psi_old =
    nonlocal_delayed_incoming_psi_bank_.device_storage.get();
  if (common_data_.GetNonLocalDelayedIncomingNodeOffsets().back() > 0)
  {
    assert(pointer_set.nonlocal_delayed_incoming_psi_old != nullptr);
  }
  pointer_set.nonlocal_outgoing_psi = nonlocal_outgoing_psi_bank_.device_storage.get();
  if (common_data_.GetNonLocalOutgoingNodeOffsets().back() > 0)
  {
    assert(pointer_set.nonlocal_outgoing_psi != nullptr);
  }
  // stride size
  pointer_set.stride_size = num_groups_and_angles_;
  pointer_set.node_stride = node_stride_;
  return pointer_set;
}

void
AAHD_FLUDS::CopyPsiFromDevice()
{
  if constexpr (not LBSProblem::use_gpu_aware_mpi)
    nonlocal_outgoing_psi_bank_.DownloadToHost(stream_);
  if (not LBSProblem::HasIntegratedMemory())
    delayed_local_psi_bank_.DownloadToHost(stream_);
}

} // namespace opensn
