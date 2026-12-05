// SPDX-FileCopyrightText: 2024 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep/fluds/cbc_fluds.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep/spds/cbc.h"
#include "framework/math/quadratures/angular/angular_quadrature.h"
#include "framework/mesh/mesh/mesh.h"
#include "framework/utils/error.h"
#include <algorithm>
#include <limits>

namespace opensn
{

namespace
{

std::size_t
CheckedOrdinarySize(std::size_t nodes, unsigned int groups, std::size_t angles)
{
  if (groups != 0 and angles > std::numeric_limits<std::size_t>::max() / groups)
    throw std::length_error("CBC groups times directions exceeds the stride limit.");
  const auto stride = groups * angles;
  if (nodes != 0 and (stride == 0 or nodes > std::vector<double>().max_size() / stride))
    throw std::length_error("CBC ordinary flux exceeds the allocation limit.");
  return nodes * stride;
}

std::size_t
CheckedLaggedSize(const std::size_t nodes, const std::size_t stride)
{
  if (nodes != 0 and (stride == 0 or nodes > std::vector<double>().max_size() / stride))
    throw std::length_error("CBC lagged flux exceeds the allocation limit.");
  return nodes * stride;
}

void
UpdateSpanVector(std::vector<std::vector<double>>& data, std::vector<std::span<double>>& views)
{
  views.resize(data.size());
  for (std::size_t i = 0; i < data.size(); ++i)
    views[i] = std::span<double>(data[i]);
}

} // namespace

CBC_FLUDS::CBC_FLUDS(unsigned int num_groups,
                     std::size_t num_angles,
                     const CBC_FLUDSCommonData& common_data)
  : FLUDS(num_groups, num_angles, common_data.GetSPDS()),
    common_data_((common_data.CheckFinalized(), common_data)),
    ordinary_psi_data_(
      CheckedOrdinarySize(common_data.GetTotalOrdinaryFaceSlotNodes(), num_groups, num_angles)),
    incoming_nonlocal_psi_offsets_(common_data.NumIncomingFaces()),
    incoming_psi_epoch_(common_data.NumIncomingFaces(), 0)
{
  if (not incoming_nonlocal_psi_offsets_.empty())
    for (const auto& cell : spds_.GetGrid()->GetLocalCells())
      for (unsigned int f = 0; f < cell->faces.size(); ++f)
      {
        const auto slot = common_data_.IncomingFaceSlot(cell->local_id, f);
        if (slot != CBC_FLUDSCommonData::INVALID_FACE_SLOT)
          incoming_nonlocal_psi_offsets_[slot] =
            common_data_.GetFaceSlotNodeOffset(cell->local_id, f) * num_groups_and_angles_;
      }
  CBC_FLUDS::AllocateDelayedLocalPsi();
  CBC_FLUDS::AllocateDelayedPrelocIOutgoingPsi();
}

const CBC_FLUDSCommonData&
CBC_FLUDS::GetCommonData() const
{
  return common_data_;
}

double*
CBC_FLUDS::UpwindPsi(std::uint32_t cell_local_id,
                     unsigned int face_id,
                     unsigned int face_node_mapped,
                     std::size_t as_ss_idx) noexcept
{
  const auto slot_node_offset = common_data_.GetFaceSlotNodeOffset(cell_local_id, face_id);
  const auto index =
    (slot_node_offset + face_node_mapped) * num_groups_and_angles_ + as_ss_idx * num_groups_;
  return &ordinary_psi_data_[index];
}

double*
CBC_FLUDS::DelayedUpwindPsi(std::uint32_t cell_local_id,
                            unsigned int face_id,
                            unsigned int face_node_mapped,
                            std::size_t as_ss_idx)
{
  const auto& info = common_data_.GetDelayedLocalFace(cell_local_id, face_id);
  const auto index =
    (info.slot_address + face_node_mapped) * num_groups_and_angles_ + as_ss_idx * num_groups_;
  return &delayed_local_psi_old_[index];
}

double*
CBC_FLUDS::OutgoingPsi(std::uint32_t cell_local_id,
                       unsigned int face_id,
                       unsigned int face_node,
                       std::size_t as_ss_idx) noexcept
{
  const auto slot_node_offset = common_data_.GetFaceSlotNodeOffset(cell_local_id, face_id);
  const auto index =
    (slot_node_offset + face_node) * num_groups_and_angles_ + as_ss_idx * num_groups_;
  return &ordinary_psi_data_[index];
}

double*
CBC_FLUDS::DelayedLocalOutgoingPsi(std::uint32_t cell_local_id,
                                   unsigned int face_id,
                                   unsigned int face_node,
                                   std::size_t as_ss_idx)
{
  const auto& info = common_data_.GetDelayedLocalFace(cell_local_id, face_id);
  const auto index =
    (info.slot_address + face_node) * num_groups_and_angles_ + as_ss_idx * num_groups_;
  return &delayed_local_psi_[index];
}

double*
CBC_FLUDS::NLUpwindPsi(std::size_t incoming_face_slot,
                       unsigned int face_node_mapped,
                       std::size_t as_ss_idx)
{
  if (incoming_face_slot == CBC_FLUDSCommonData::INVALID_FACE_SLOT or
      incoming_psi_epoch_[incoming_face_slot] != current_psi_epoch_)
    return nullptr;

  const auto slot_offset = incoming_nonlocal_psi_offsets_[incoming_face_slot];
  const auto dof_map =
    face_node_mapped * num_groups_and_angles_ + //  Offset to start of data for face_node_mapped
    as_ss_idx * num_groups_;                    // Offset to start of data for angle_set_index

  return &ordinary_psi_data_[slot_offset + dof_map];
}

double*
CBC_FLUDS::DelayedNLUpwindPsi(const CBC_FLUDSCommonData::DelayedNonlocalFaceInfo& info,
                              unsigned int face_node_mapped,
                              std::size_t as_ss_idx)
{
  auto& psi = delayed_prelocI_outgoing_psi_old_[info.prelocI];
  const auto index =
    (info.slot_address + face_node_mapped) * num_groups_and_angles_ + as_ss_idx * num_groups_;
  return &psi[index];
}

double*
CBC_FLUDS::NLOutgoingPsi(double* psi_nonlocal_outgoing,
                         std::size_t face_node,
                         std::size_t as_ss_idx)
{
  const auto addr_offset = face_node * num_groups_and_angles_ + as_ss_idx * num_groups_;
  return psi_nonlocal_outgoing + addr_offset;
}

void
CBC_FLUDS::ClearLocalAndReceivePsi()
{
  if (current_psi_epoch_ == std::numeric_limits<std::uint32_t>::max())
  {
    std::fill(incoming_psi_epoch_.begin(), incoming_psi_epoch_.end(), 0);
    current_psi_epoch_ = 1;
  }
  else
    ++current_psi_epoch_;
}

double*
CBC_FLUDS::GetDelayedRemoteSendFace(std::uint32_t cell, unsigned int face)
{
  const auto& info = common_data_.GetDelayedNonlocalOutgoingFace(cell, face);
  return delayed_remote_sends_[info.peer_index].data() + info.node_offset * num_groups_and_angles_;
}

void
CBC_FLUDS::OrderDelayedRemoteSendRange(std::size_t peer)
{
  auto* values = delayed_remote_sends_[peer].data();
  for (const auto& [first, second] : common_data_.GetDelayedSendSwaps(peer))
  {
    auto* from = values + first * num_groups_and_angles_;
    auto* to = values + second * num_groups_and_angles_;
    std::swap_ranges(from, from + num_groups_and_angles_, to);
  }
}

std::span<const double>
CBC_FLUDS::GetDelayedRemoteSendRange(std::size_t peer) const
{
  return delayed_remote_sends_[peer];
}

std::uint64_t
CBC_FLUDS::GetDelayedPsiLayoutIdentifier() const
{
  return common_data_.GetDelayedLayoutIdentifier(num_angles_, num_groups_);
}

void
CBC_FLUDS::AllocateDelayedLocalPsi()
{
  const auto size =
    CheckedLaggedSize(common_data_.GetNumDelayedLocalFaceNodes(), num_groups_and_angles_);
  delayed_local_psi_.assign(size, 0.0);
  delayed_local_psi_old_.assign(size, 0.0);
  delayed_local_psi_view_ = std::span<double>(delayed_local_psi_);
  delayed_local_psi_old_view_ = std::span<double>(delayed_local_psi_old_);
}

void
CBC_FLUDS::AllocateDelayedPrelocIOutgoingPsi()
{
  const auto& layout = common_data_.GetLaggedLayout();
  const auto num_delayed_dependencies = layout.sources.size();
  delayed_prelocI_outgoing_psi_.resize(num_delayed_dependencies);
  delayed_prelocI_outgoing_psi_old_.resize(num_delayed_dependencies);

  for (std::size_t prelocI = 0; prelocI < num_delayed_dependencies; ++prelocI)
  {
    const auto size = CheckedLaggedSize(layout.sources[prelocI].nodes, num_groups_and_angles_);
    delayed_prelocI_outgoing_psi_[prelocI].assign(size, 0.0);
    delayed_prelocI_outgoing_psi_old_[prelocI].assign(size, 0.0);
  }

  delayed_remote_sends_.resize(layout.destinations.size());
  for (std::size_t peer = 0; peer < layout.destinations.size(); ++peer)
    delayed_remote_sends_[peer].resize(
      CheckedLaggedSize(layout.destinations[peer].nodes, num_groups_and_angles_));
  UpdateSpanVector(delayed_prelocI_outgoing_psi_, delayed_prelocI_outgoing_psi_view_);
  UpdateSpanVector(delayed_prelocI_outgoing_psi_old_, delayed_prelocI_outgoing_psi_old_view_);
}

void
CBC_FLUDS::SetDelayedLocalPsiOldToNew()
{
  delayed_local_psi_ = delayed_local_psi_old_;
  delayed_local_psi_view_ = std::span<double>(delayed_local_psi_);
}

void
CBC_FLUDS::SetDelayedLocalPsiNewToOld()
{
  delayed_local_psi_old_ = delayed_local_psi_;
  delayed_local_psi_old_view_ = std::span<double>(delayed_local_psi_old_);
}

void
CBC_FLUDS::SetDelayedOutgoingPsiOldToNew()
{
  delayed_prelocI_outgoing_psi_ = delayed_prelocI_outgoing_psi_old_;
  UpdateSpanVector(delayed_prelocI_outgoing_psi_, delayed_prelocI_outgoing_psi_view_);
}

void
CBC_FLUDS::SetDelayedOutgoingPsiNewToOld()
{
  delayed_prelocI_outgoing_psi_old_ = delayed_prelocI_outgoing_psi_;
  UpdateSpanVector(delayed_prelocI_outgoing_psi_old_, delayed_prelocI_outgoing_psi_old_view_);
}

void
CBC_FLUDS::CorrectNewDelayedAngularFlux(const DelayedFluxCorrection& correction)
{
  if (delayed_local_psi_.empty() and delayed_prelocI_outgoing_psi_.empty())
    return;

  const auto& grid = *spds_.GetGrid();
  for (const auto& cell_ptr : grid.GetLocalCells())
  {
    const auto cell_local_id = static_cast<std::uint32_t>(cell_ptr->local_id);
    for (unsigned int f = 0; f < cell_ptr->faces.size(); ++f)
    {
      // Evaluate corrections in downwind node order. The local delayed bank uses upwind node order.
      double* delayed_psi = nullptr;
      std::size_t slot_address = 0;
      const auto local = common_data_.IsDelayedLocalIncomingFace(cell_local_id, f);
      if (local)
      {
        delayed_psi = delayed_local_psi_.data();
        slot_address = common_data_.GetDelayedLocalFace(cell_local_id, f).slot_address;
      }
      else if (common_data_.IsDelayedNonlocalIncomingFace(cell_local_id, f))
      {
        const auto& info = common_data_.GetDelayedNonlocalFaceByLocalFace(cell_local_id, f);
        delayed_psi = delayed_prelocI_outgoing_psi_[info.prelocI].data();
        slot_address = info.slot_address;
      }
      else
        continue;

      const auto& face_node_mapping =
        common_data_.GetFaceNodalMapping(cell_local_id, f).face_node_mapping_;
      for (unsigned int fj = 0; fj < face_node_mapping.size(); ++fj)
      {
        const auto node_offset =
          (slot_address + (local ? static_cast<std::size_t>(face_node_mapping[fj]) : fj)) *
          num_groups_and_angles_;
        for (unsigned int g = 0; g < num_groups_; ++g)
        {
          const double delta = correction(cell_local_id, f, fj, g);
          if (delta == 0.0)
            continue;
          for (std::size_t n = 0; n < num_angles_; ++n)
            delayed_psi[node_offset + n * num_groups_ + g] += delta;
        }
      }
    }
  }
}

void
CBC_FLUDS::TallyDelayedIncomingCurrent(const AngularQuadrature& quadrature,
                                       const std::vector<std::uint32_t>& angle_indices,
                                       const bool subtract_old,
                                       const DelayedCurrentTally& tally) const
{
  if (delayed_local_psi_.empty() and delayed_prelocI_outgoing_psi_.empty())
    return;
  OpenSnLogicalErrorIf(angle_indices.size() != num_angles_,
                       "The number of directions does not match the CBC FLUDS.");

  const auto& grid = *spds_.GetGrid();
  const auto& omegas = quadrature.GetOmegas();
  const auto& weights = quadrature.GetWeights();
  std::vector<double> inward_weights(num_angles_);
  for (const auto& cell_ptr : grid.GetLocalCells())
  {
    const auto cell_local_id = static_cast<std::uint32_t>(cell_ptr->local_id);
    for (unsigned int f = 0; f < cell_ptr->faces.size(); ++f)
    {
      const double* psi_new = nullptr;
      const double* psi_old = nullptr;
      std::size_t slot_address = 0;
      const auto local = common_data_.IsDelayedLocalIncomingFace(cell_local_id, f);
      if (local)
      {
        psi_new = delayed_local_psi_.data();
        psi_old = delayed_local_psi_old_.data();
        slot_address = common_data_.GetDelayedLocalFace(cell_local_id, f).slot_address;
      }
      else if (common_data_.IsDelayedNonlocalIncomingFace(cell_local_id, f))
      {
        const auto& info = common_data_.GetDelayedNonlocalFaceByLocalFace(cell_local_id, f);
        psi_new = delayed_prelocI_outgoing_psi_[info.prelocI].data();
        psi_old = delayed_prelocI_outgoing_psi_old_[info.prelocI].data();
        slot_address = info.slot_address;
      }
      else
        continue;

      const auto& normal = cell_ptr->faces[f].normal;
      for (std::size_t n = 0; n < num_angles_; ++n)
        inward_weights[n] = -weights[angle_indices[n]] * omegas[angle_indices[n]].Dot(normal);

      const auto& face_node_mapping =
        common_data_.GetFaceNodalMapping(cell_local_id, f).face_node_mapping_;
      for (unsigned int fj = 0; fj < face_node_mapping.size(); ++fj)
      {
        const auto node_offset =
          (slot_address + (local ? static_cast<std::size_t>(face_node_mapping[fj]) : fj)) *
          num_groups_and_angles_;
        for (unsigned int g = 0; g < num_groups_; ++g)
        {
          double current = 0.0;
          for (std::size_t n = 0; n < num_angles_; ++n)
          {
            const auto idx = node_offset + n * num_groups_ + g;
            current +=
              inward_weights[n] * (subtract_old ? psi_new[idx] - psi_old[idx] : psi_new[idx]);
          }
          tally(cell_local_id, f, fj, g, current);
        }
      }
    }
  }
}

CBC_FLUDS::IncomingNonlocalPsi
CBC_FLUDS::PrepareIncomingNonlocalPsiBySlot(std::size_t incoming_face_slot, std::size_t data_size)
{
  const auto slot_begin = incoming_nonlocal_psi_offsets_[incoming_face_slot];

  incoming_psi_epoch_[incoming_face_slot] = current_psi_epoch_;

  return {std::span<double>(ordinary_psi_data_.data() + slot_begin, data_size),
          common_data_.IncomingFaceCell(incoming_face_slot)};
}

std::size_t
CBC_FLUDS::GetIncomingNonlocalPsiSize(std::uint32_t cell_local_id, unsigned int face_id) const
{
  return common_data_.GetFaceNodalMapping(cell_local_id, face_id).face_node_mapping_.size() *
         num_groups_and_angles_;
}

} // namespace opensn
