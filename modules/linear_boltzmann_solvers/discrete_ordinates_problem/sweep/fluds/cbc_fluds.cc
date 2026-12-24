// SPDX-FileCopyrightText: 2024 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep/fluds/cbc_fluds.h"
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
CheckedFluxSize(std::size_t nodes, std::size_t stride, const char* error)
{
  if (nodes != 0 and (stride == 0 or nodes > SimdVector<double>().max_size() / stride))
    throw std::length_error(error);
  return nodes * stride;
}

std::size_t
CheckedFaceNodeStride(std::size_t direction_stride, std::size_t angles)
{
  if (direction_stride != 0 and angles > std::numeric_limits<std::size_t>::max() / direction_stride)
    throw std::length_error("CBC groups times directions exceeds the stride limit.");
  return direction_stride * angles;
}

void
UpdateSpanVector(std::vector<SimdVector<double>>& data, std::vector<std::span<double>>& views)
{
  views.resize(data.size());
  for (std::size_t i = 0; i < data.size(); ++i)
    views[i] = std::span<double>(data[i]);
}

} // namespace

CBC_FLUDS::CBC_FLUDS(unsigned int num_groups,
                     std::size_t num_angles,
                     const CBC_FLUDSCommonData& common_data,
                     const bool csda_enabled)
  : FLUDS(num_groups, num_angles, common_data.GetSPDS()),
    common_data_((common_data.CheckFinalized(), common_data)),
    direction_stride_((csda_enabled ? 2 : 1) * static_cast<std::size_t>(num_groups)),
    face_node_stride_(CheckedFaceNodeStride(direction_stride_, num_angles)),
    ordinary_psi_data_(CheckedFluxSize(common_data.GetTotalOrdinaryFaceSlotNodes(),
                                       face_node_stride_,
                                       "CBC ordinary flux exceeds the allocation limit.")),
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
            common_data_.GetFaceSlotNodeOffset(cell->local_id, f) * face_node_stride_;
      }
  CBC_FLUDS::AllocateDelayedLocalPsi();
  CBC_FLUDS::AllocateDelayedPrelocIOutgoingPsi();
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
  return delayed_remote_sends_[info.peer_index].data() + info.node_offset * face_node_stride_;
}

void
CBC_FLUDS::OrderDelayedRemoteSendRange(std::size_t peer)
{
  auto* values = delayed_remote_sends_[peer].data();
  for (const auto& [first, second] : common_data_.GetDelayedSendSwaps(peer))
  {
    auto* from = values + first * face_node_stride_;
    auto* to = values + second * face_node_stride_;
    std::swap_ranges(from, from + face_node_stride_, to);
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
  const auto size = CheckedFluxSize(common_data_.GetNumDelayedLocalFaceNodes(),
                                    face_node_stride_,
                                    "CBC lagged flux exceeds the allocation limit.");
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
    const auto size = CheckedFluxSize(layout.sources[prelocI].nodes,
                                      face_node_stride_,
                                      "CBC lagged flux exceeds the allocation limit.");
    delayed_prelocI_outgoing_psi_[prelocI].assign(size, 0.0);
    delayed_prelocI_outgoing_psi_old_[prelocI].assign(size, 0.0);
  }

  delayed_remote_sends_.resize(layout.destinations.size());
  for (std::size_t peer = 0; peer < layout.destinations.size(); ++peer)
    delayed_remote_sends_[peer].resize(
      CheckedFluxSize(layout.destinations[peer].nodes,
                      face_node_stride_,
                      "CBC lagged flux exceeds the allocation limit."));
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
  AddToNewDelayedValues(correction, 0);
}

void
CBC_FLUDS::AddToNewDelayedAngularSlope(const DelayedFluxCorrection& correction)
{
  if (direction_stride_ > num_groups_)
    AddToNewDelayedValues(correction, num_groups_);
}

void
CBC_FLUDS::AddToNewDelayedValues(const DelayedFluxCorrection& correction,
                                 const std::size_t group_offset)
{
  if (delayed_local_psi_.empty() and delayed_prelocI_outgoing_psi_.empty())
    return;

  for (const auto& face : common_data_.GetDelayedIncomingFaces())
  {
    // Evaluate corrections in downwind node order. The local delayed bank uses upwind node order.
    const auto cell_local_id = face.cell_local_id;
    const auto f = face.face;
    const auto local = face.prelocI < 0;
    double* delayed_psi =
      local ? delayed_local_psi_.data() : delayed_prelocI_outgoing_psi_[face.prelocI].data();
    const std::size_t slot_address = face.slot_address;

    const auto& face_node_mapping =
      common_data_.GetFaceNodalMapping(cell_local_id, f).face_node_mapping_;
    for (unsigned int fj = 0; fj < face_node_mapping.size(); ++fj)
    {
      const auto node_offset =
        (slot_address + (local ? static_cast<std::size_t>(face_node_mapping[fj]) : fj)) *
        face_node_stride_;
      for (unsigned int g = 0; g < num_groups_; ++g)
      {
        const double delta = correction(cell_local_id, f, fj, g);
        if (delta == 0.0)
          continue;
        for (std::size_t n = 0; n < num_angles_; ++n)
          delayed_psi[node_offset + n * direction_stride_ + group_offset + g] += delta;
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
  for (const auto& face : common_data_.GetDelayedIncomingFaces())
  {
    const auto cell_local_id = face.cell_local_id;
    const auto f = face.face;
    const auto local = face.prelocI < 0;
    const double* psi_new =
      local ? delayed_local_psi_.data() : delayed_prelocI_outgoing_psi_[face.prelocI].data();
    const double* psi_old = local ? delayed_local_psi_old_.data()
                                  : delayed_prelocI_outgoing_psi_old_[face.prelocI].data();
    const std::size_t slot_address = face.slot_address;

    const auto& normal = grid.GetLocalCell(cell_local_id).faces[f].normal;
    for (std::size_t n = 0; n < num_angles_; ++n)
      inward_weights[n] = -weights[angle_indices[n]] * omegas[angle_indices[n]].Dot(normal);

    const auto& face_node_mapping =
      common_data_.GetFaceNodalMapping(cell_local_id, f).face_node_mapping_;
    for (unsigned int fj = 0; fj < face_node_mapping.size(); ++fj)
    {
      const auto node_offset =
        (slot_address + (local ? static_cast<std::size_t>(face_node_mapping[fj]) : fj)) *
        face_node_stride_;
      for (unsigned int g = 0; g < num_groups_; ++g)
      {
        double current = 0.0;
        for (std::size_t n = 0; n < num_angles_; ++n)
        {
          const auto idx = node_offset + n * direction_stride_ + g;
          current +=
            inward_weights[n] * (subtract_old ? psi_new[idx] - psi_old[idx] : psi_new[idx]);
        }
        tally(cell_local_id, f, fj, g, current);
      }
    }
  }
}

CBC_FLUDS::IncomingNonlocalPsi
CBC_FLUDS::PrepareIncomingNonlocalPsiBySlot(std::size_t incoming_face_slot, std::size_t data_size)
{
  const auto slot_begin = incoming_nonlocal_psi_offsets_[incoming_face_slot];

  return {std::span<double>(ordinary_psi_data_.data() + slot_begin, data_size),
          common_data_.IncomingFaceCell(incoming_face_slot)};
}

void
CBC_FLUDS::PublishIncomingNonlocalPsi(std::size_t incoming_face_slot)
{
  incoming_psi_epoch_[incoming_face_slot] = current_psi_epoch_;
}

std::size_t
CBC_FLUDS::GetIncomingNonlocalPsiSize(std::uint32_t cell_local_id, unsigned int face_id) const
{
  return common_data_.GetFaceNodalMapping(cell_local_id, face_id).face_node_mapping_.size() *
         face_node_stride_;
}

} // namespace opensn
