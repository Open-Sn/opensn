// SPDX-FileCopyrightText: 2024 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep/fluds/aah_fluds.h"
#include "framework/logging/log.h"
#include "framework/math/quadratures/angular/angular_quadrature.h"
#include "framework/mesh/mesh/mesh.h"
#include "framework/math/math.h"
#include "framework/runtime.h"
#include "framework/utils/error.h"
#include <utility>

namespace opensn
{

namespace
{

inline void
UpdateRange(std::vector<std::vector<double>>& target, std::vector<std::span<double>>& view)
{
  view.resize(target.size());
  for (std::size_t i = 0; i < target.size(); ++i)
  {
    view[i] = std::span<double>(target[i]);
  }
}

} // namespace

AAH_FLUDS::AAH_FLUDS(unsigned int num_groups,
                     size_t num_angles,
                     const AAH_FLUDSCommonData& common_data,
                     const bool csda_enabled)
  : FLUDS(num_groups, num_angles, common_data.GetSPDS()),
    common_data_(common_data),
    csda_enabled_(csda_enabled),
    delayed_local_psi_Gn_block_strideG_(0)
{
  OpenSnInternalErrorIf(not common_data_.IsFinalized(),
                        "AAH FLUDS: The common data must be finalized before use.");

  delayed_local_psi_Gn_block_strideG_ =
    common_data_.delayed_local_psi_Gn_block_stride_ * num_groups_;

  // Adjusting for different group aggregate
  for (const auto& val : common_data_.local_psi_n_block_stride_)
    local_psi_Gn_block_strideG_.push_back(val * num_groups_);
}

double*
AAH_FLUDS::OutgoingPsi(std::size_t cell_so_index,
                       int outb_face_counter,
                       std::size_t face_dof,
                       std::size_t n)
{
  const std::size_t k = common_data_.outb_face_offsets_[cell_so_index] + outb_face_counter;
  const int fc = common_data_.outb_face_categories_[k];
  const std::size_t slot = common_data_.outb_face_slots_[k];

  if (fc >= 0)
  {
    size_t index = local_psi_Gn_block_strideG_[fc] * n +
                   slot * common_data_.local_psi_stride_[fc] * num_groups_ + face_dof * num_groups_;

    return &local_psi_[fc][index];
  }
  else
  {
    size_t index = delayed_local_psi_Gn_block_strideG_ * n +
                   slot * common_data_.delayed_local_psi_stride_ * num_groups_ +
                   face_dof * num_groups_;

    return &delayed_local_psi_[index];
  }
}

double*
AAH_FLUDS::OutgoingPsiE(std::size_t cell_so_index,
                        int outb_face_counter,
                        std::size_t face_dof,
                        std::size_t n)
{
  const std::size_t k = common_data_.outb_face_offsets_[cell_so_index] + outb_face_counter;
  const int fc = common_data_.outb_face_categories_[k];
  const std::size_t slot = common_data_.outb_face_slots_[k];

  if (fc >= 0)
  {
    size_t index = local_psi_Gn_block_strideG_[fc] * n +
                   slot * common_data_.local_psi_stride_[fc] * num_groups_ + face_dof * num_groups_;

    return &local_psiE_[fc][index];
  }
  else
  {
    size_t index = delayed_local_psi_Gn_block_strideG_ * n +
                   slot * common_data_.delayed_local_psi_stride_ * num_groups_ +
                   face_dof * num_groups_;

    return &delayed_local_psiE_[index];
  }
}

double*
AAH_FLUDS::NLOutgoingPsi(int outb_face_counter, std::size_t face_dof, std::size_t n)
{
  if (outb_face_counter < 0 or
      std::cmp_greater_equal(outb_face_counter,
                             common_data_.nonlocal_outb_face_deplocI_slot_.size()))
  {
    std::ostringstream oss;
    oss << "AAH FLUDS: Non-local outgoing face " << outb_face_counter
        << " is out of range. The FLUDS has "
        << common_data_.nonlocal_outb_face_deplocI_slot_.size() << " non-local outgoing faces.";
    OpenSnRuntimeError(oss.str());
  }

  int depLocI = common_data_.nonlocal_outb_face_deplocI_slot_[outb_face_counter].first;
  int slot = common_data_.nonlocal_outb_face_deplocI_slot_[outb_face_counter].second;
  auto nonlocal_psi_Gn_blockstride = common_data_.deplocI_face_dof_count_[depLocI];

  std::size_t index = nonlocal_psi_Gn_blockstride * num_groups_ * n +
                      static_cast<std::size_t>(slot) * num_groups_ + face_dof * num_groups_;

  if (index >= deplocI_outgoing_psi_[depLocI].size())
  {
    std::stringstream oss;
    oss << "AAH FLUDS: Index " << index << " of the non-local outgoing psi is out of range. "
        << "The buffer has " << deplocI_outgoing_psi_[depLocI].size() << " values.";
    OpenSnRuntimeError(oss.str());
  }

  return &deplocI_outgoing_psi_[depLocI][index];
}

double*
AAH_FLUDS::NLOutgoingPsiE(int outb_face_counter, std::size_t face_dof, std::size_t n)
{
  if (outb_face_counter < 0 or
      std::cmp_greater_equal(outb_face_counter,
                             common_data_.nonlocal_outb_face_deplocI_slot_.size()))
  {
    std::ostringstream oss;
    oss << "AAH FLUDS: Non-local outgoing face " << outb_face_counter
        << " is out of range. The FLUDS has "
        << common_data_.nonlocal_outb_face_deplocI_slot_.size() << " non-local outgoing faces.";
    OpenSnRuntimeError(oss.str());
  }

  int depLocI = common_data_.nonlocal_outb_face_deplocI_slot_[outb_face_counter].first;
  int slot = common_data_.nonlocal_outb_face_deplocI_slot_[outb_face_counter].second;
  auto nonlocal_psi_Gn_blockstride = common_data_.deplocI_face_dof_count_[depLocI];

  std::size_t index = nonlocal_psi_Gn_blockstride * num_groups_ * n +
                      static_cast<std::size_t>(slot) * num_groups_ + face_dof * num_groups_;

  if (index >= deplocI_outgoing_psiE_[depLocI].size())
  {
    std::stringstream oss;
    oss << "AAH FLUDS: Index " << index << " of the non-local outgoing psiE is out of range. "
        << "The buffer has " << deplocI_outgoing_psiE_[depLocI].size() << " values.";
    OpenSnRuntimeError(oss.str());
  }

  return &deplocI_outgoing_psiE_[depLocI][index];
}

double*
AAH_FLUDS::UpwindPsi(std::size_t cell_so_index,
                     int inc_face_counter,
                     std::size_t face_dof,
                     unsigned int g,
                     std::size_t n)
{
  const std::size_t k = common_data_.inco_face_offsets_[cell_so_index] + inc_face_counter;
  const int fc = common_data_.inco_face_categories_[k];
  const std::size_t slot = common_data_.inco_face_slots_[k];
  const auto upwind_dof =
    static_cast<std::size_t>(common_data_.inco_face_upwind_dofs_[k][face_dof]);

  if (fc >= 0)
  {
    size_t index = local_psi_Gn_block_strideG_[fc] * n +
                   slot * common_data_.local_psi_stride_[fc] * num_groups_ +
                   upwind_dof * num_groups_ + g;

    return &local_psi_[fc][index];
  }
  else
  {
    size_t index = delayed_local_psi_Gn_block_strideG_ * n +
                   slot * common_data_.delayed_local_psi_stride_ * num_groups_ +
                   upwind_dof * num_groups_ + g;

    return &delayed_local_psi_old_[index];
  }
}

double*
AAH_FLUDS::UpwindPsiE(std::size_t cell_so_index,
                      int inc_face_counter,
                      std::size_t face_dof,
                      unsigned int g,
                      std::size_t n)
{
  const std::size_t k = common_data_.inco_face_offsets_[cell_so_index] + inc_face_counter;
  const int fc = common_data_.inco_face_categories_[k];
  const std::size_t slot = common_data_.inco_face_slots_[k];
  const auto upwind_dof =
    static_cast<std::size_t>(common_data_.inco_face_upwind_dofs_[k][face_dof]);

  if (fc >= 0)
  {
    size_t index = local_psi_Gn_block_strideG_[fc] * n +
                   slot * common_data_.local_psi_stride_[fc] * num_groups_ +
                   upwind_dof * num_groups_ + g;

    return &local_psiE_[fc][index];
  }
  else
  {
    size_t index = delayed_local_psi_Gn_block_strideG_ * n +
                   slot * common_data_.delayed_local_psi_stride_ * num_groups_ +
                   upwind_dof * num_groups_ + g;

    return &delayed_local_psiE_old_[index];
  }
}

double*
AAH_FLUDS::NLUpwindPsi(int nonl_inc_face_counter,
                       std::size_t face_dof,
                       unsigned int g,
                       std::size_t n)
{
  int prelocI = common_data_.nonlocal_inc_face_prelocI_slot_dof_[nonl_inc_face_counter].first;

  if (prelocI >= 0)
  {
    std::size_t nonlocal_psi_Gn_blockstride = common_data_.prelocI_face_dof_count_[prelocI];
    auto slot =
      common_data_.nonlocal_inc_face_prelocI_slot_dof_[nonl_inc_face_counter].second.first;

    auto mapped_dof = common_data_.nonlocal_inc_face_prelocI_slot_dof_[nonl_inc_face_counter]
                        .second.second[face_dof];

    std::size_t index = nonlocal_psi_Gn_blockstride * num_groups_ * n + slot * num_groups_ +
                        mapped_dof * num_groups_ + g;

    return &prelocI_outgoing_psi_[prelocI][index];
  }
  else
  {
    prelocI = common_data_.delayed_nonlocal_inc_face_prelocI_slot_dof_[nonl_inc_face_counter].first;

    std::size_t nonlocal_psi_Gn_blockstride = common_data_.delayed_prelocI_face_dof_count_[prelocI];
    auto slot =
      common_data_.delayed_nonlocal_inc_face_prelocI_slot_dof_[nonl_inc_face_counter].second.first;

    auto mapped_dof =
      common_data_.delayed_nonlocal_inc_face_prelocI_slot_dof_[nonl_inc_face_counter]
        .second.second[face_dof];

    std::size_t index = nonlocal_psi_Gn_blockstride * num_groups_ * n + slot * num_groups_ +
                        mapped_dof * num_groups_ + g;

    return &delayed_prelocI_outgoing_psi_old_[prelocI][index];
  }
}

double*
AAH_FLUDS::NLUpwindPsiE(int nonl_inc_face_counter,
                        std::size_t face_dof,
                        unsigned int g,
                        std::size_t n)
{
  int prelocI = common_data_.nonlocal_inc_face_prelocI_slot_dof_[nonl_inc_face_counter].first;

  if (prelocI >= 0)
  {
    std::size_t nonlocal_psi_Gn_blockstride = common_data_.prelocI_face_dof_count_[prelocI];
    auto slot =
      common_data_.nonlocal_inc_face_prelocI_slot_dof_[nonl_inc_face_counter].second.first;

    auto mapped_dof = common_data_.nonlocal_inc_face_prelocI_slot_dof_[nonl_inc_face_counter]
                        .second.second[face_dof];

    std::size_t index = nonlocal_psi_Gn_blockstride * num_groups_ * n + slot * num_groups_ +
                        mapped_dof * num_groups_ + g;

    return &prelocI_outgoing_psiE_[prelocI][index];
  }
  else
  {
    prelocI = common_data_.delayed_nonlocal_inc_face_prelocI_slot_dof_[nonl_inc_face_counter].first;

    std::size_t nonlocal_psi_Gn_blockstride = common_data_.delayed_prelocI_face_dof_count_[prelocI];
    auto slot =
      common_data_.delayed_nonlocal_inc_face_prelocI_slot_dof_[nonl_inc_face_counter].second.first;

    auto mapped_dof =
      common_data_.delayed_nonlocal_inc_face_prelocI_slot_dof_[nonl_inc_face_counter]
        .second.second[face_dof];

    std::size_t index = nonlocal_psi_Gn_blockstride * num_groups_ * n + slot * num_groups_ +
                        mapped_dof * num_groups_ + g;

    return &delayed_prelocI_outgoing_psiE_old_[prelocI][index];
  }
}

size_t
AAH_FLUDS::GetPrelocIFaceDOFCount(std::size_t prelocI) const
{
  return common_data_.prelocI_face_dof_count_[prelocI];
}

size_t
AAH_FLUDS::GetDelayedPrelocIFaceDOFCount(std::size_t prelocI) const
{
  return common_data_.delayed_prelocI_face_dof_count_[prelocI];
}

size_t
AAH_FLUDS::GetDeplocIFaceDOFCount(std::size_t deplocI) const
{
  return common_data_.deplocI_face_dof_count_[deplocI];
}

void
AAH_FLUDS::ClearLocalAndReceivePsi()
{
  local_psi_.clear();
  local_psiE_.clear();
  prelocI_outgoing_psi_.clear();
  prelocI_outgoing_psiE_.clear();
  prelocI_outgoing_psi_view_.clear();
  prelocI_outgoing_psiE_view_.clear();
}

void
AAH_FLUDS::ClearSendPsi()
{
  deplocI_outgoing_psi_.clear();
  deplocI_outgoing_psiE_.clear();
  deplocI_outgoing_psi_view_.clear();
  deplocI_outgoing_psiE_view_.clear();
}

void
AAH_FLUDS::AllocateInternalLocalPsi()
{
  local_psi_.resize(common_data_.num_face_categories_);
  if (csda_enabled_)
    local_psiE_.resize(common_data_.num_face_categories_);
  // fc = face category
  for (size_t fc = 0; fc < common_data_.num_face_categories_; ++fc)
  {
    local_psi_[fc].resize(common_data_.local_psi_stride_[fc] *
                            common_data_.local_psi_max_elements_[fc] * num_groups_and_angles_,
                          0.0);
    if (csda_enabled_)
      local_psiE_[fc].resize(common_data_.local_psi_stride_[fc] *
                               common_data_.local_psi_max_elements_[fc] * num_groups_and_angles_,
                             0.0);
  }
}

void
AAH_FLUDS::AllocateOutgoingPsi()
{
  std::size_t num_loc_sucs = spds_.GetLocationSuccessors().size();
  deplocI_outgoing_psi_.resize(num_loc_sucs, std::vector<double>());
  if (csda_enabled_)
    deplocI_outgoing_psiE_.resize(num_loc_sucs, std::vector<double>());
  for (size_t deplocI = 0; deplocI < num_loc_sucs; ++deplocI)
  {
    deplocI_outgoing_psi_[deplocI].resize(
      common_data_.deplocI_face_dof_count_[deplocI] * num_groups_and_angles_, 0.0);
    if (csda_enabled_)
      deplocI_outgoing_psiE_[deplocI].resize(
        common_data_.deplocI_face_dof_count_[deplocI] * num_groups_and_angles_, 0.0);
  }
  UpdateRange(deplocI_outgoing_psi_, deplocI_outgoing_psi_view_);
  if (csda_enabled_)
    UpdateRange(deplocI_outgoing_psiE_, deplocI_outgoing_psiE_view_);
}

void
AAH_FLUDS::AllocateDelayedLocalPsi()
{
  std::size_t delayed_local_psi_size = common_data_.delayed_local_psi_stride_ *
                                       common_data_.delayed_local_psi_max_elements_ *
                                       num_groups_and_angles_;
  delayed_local_psi_.resize(delayed_local_psi_size, 0.0);
  delayed_local_psi_view_ = std::span<double>(delayed_local_psi_);

  delayed_local_psi_old_.resize(delayed_local_psi_size, 0.0);
  delayed_local_psi_old_view_ = std::span<double>(delayed_local_psi_old_);

  if (csda_enabled_)
  {
    delayed_local_psiE_.resize(delayed_local_psi_size, 0.0);
    delayed_local_psiE_view_ = std::span<double>(delayed_local_psiE_);
    delayed_local_psiE_old_.resize(delayed_local_psi_size, 0.0);
    delayed_local_psiE_old_view_ = std::span<double>(delayed_local_psiE_old_);
  }
}

void
AAH_FLUDS::AllocatePrelocIOutgoingPsi()
{
  std::size_t num_loc_deps = spds_.GetLocationDependencies().size();
  prelocI_outgoing_psi_.resize(num_loc_deps, std::vector<double>());
  if (csda_enabled_)
    prelocI_outgoing_psiE_.resize(num_loc_deps, std::vector<double>());
  for (size_t prelocI = 0; prelocI < num_loc_deps; ++prelocI)
  {
    prelocI_outgoing_psi_[prelocI].resize(
      common_data_.prelocI_face_dof_count_[prelocI] * num_groups_and_angles_, 0.0);
    if (csda_enabled_)
      prelocI_outgoing_psiE_[prelocI].resize(
        common_data_.prelocI_face_dof_count_[prelocI] * num_groups_and_angles_, 0.0);
  }
  UpdateRange(prelocI_outgoing_psi_, prelocI_outgoing_psi_view_);
  if (csda_enabled_)
    UpdateRange(prelocI_outgoing_psiE_, prelocI_outgoing_psiE_view_);
}

void
AAH_FLUDS::AllocateDelayedPrelocIOutgoingPsi()
{
  std::size_t num_loc_deps = spds_.GetDelayedLocationDependencies().size();
  delayed_prelocI_outgoing_psi_.resize(num_loc_deps);
  delayed_prelocI_outgoing_psi_old_.resize(num_loc_deps);
  if (csda_enabled_)
  {
    delayed_prelocI_outgoing_psiE_.resize(num_loc_deps);
    delayed_prelocI_outgoing_psiE_old_.resize(num_loc_deps);
  }

  for (size_t prelocI = 0; prelocI < num_loc_deps; ++prelocI)
  {
    const auto num_nodes = common_data_.delayed_prelocI_face_dof_count_[prelocI];

    uint64_t buff_size = num_nodes * num_groups_and_angles_;

    delayed_prelocI_outgoing_psi_[prelocI].resize(buff_size, 0.0);
    delayed_prelocI_outgoing_psi_old_[prelocI].resize(buff_size, 0.0);
    if (csda_enabled_)
    {
      delayed_prelocI_outgoing_psiE_[prelocI].resize(buff_size, 0.0);
      delayed_prelocI_outgoing_psiE_old_[prelocI].resize(buff_size, 0.0);
    }
  }
  UpdateRange(delayed_prelocI_outgoing_psi_, delayed_prelocI_outgoing_psi_view_);
  UpdateRange(delayed_prelocI_outgoing_psi_old_, delayed_prelocI_outgoing_psi_old_view_);
  if (csda_enabled_)
  {
    UpdateRange(delayed_prelocI_outgoing_psiE_, delayed_prelocI_outgoing_psiE_view_);
    UpdateRange(delayed_prelocI_outgoing_psiE_old_, delayed_prelocI_outgoing_psiE_old_view_);
  }
}

void
AAH_FLUDS::SetDelayedOutgoingPsiNewToOld()
{
  delayed_prelocI_outgoing_psi_old_ = delayed_prelocI_outgoing_psi_;
  UpdateRange(delayed_prelocI_outgoing_psi_old_, delayed_prelocI_outgoing_psi_old_view_);
  delayed_prelocI_outgoing_psiE_old_ = delayed_prelocI_outgoing_psiE_;
  UpdateRange(delayed_prelocI_outgoing_psiE_old_, delayed_prelocI_outgoing_psiE_old_view_);
}

void
AAH_FLUDS::SetDelayedOutgoingPsiOldToNew()
{
  delayed_prelocI_outgoing_psi_ = delayed_prelocI_outgoing_psi_old_;
  UpdateRange(delayed_prelocI_outgoing_psi_, delayed_prelocI_outgoing_psi_view_);
  delayed_prelocI_outgoing_psiE_ = delayed_prelocI_outgoing_psiE_old_;
  UpdateRange(delayed_prelocI_outgoing_psiE_, delayed_prelocI_outgoing_psiE_view_);
}

void
AAH_FLUDS::SetDelayedLocalPsiNewToOld()
{
  delayed_local_psi_old_ = delayed_local_psi_;
  delayed_local_psi_old_view_ = std::span<double>(delayed_local_psi_old_);
  delayed_local_psiE_old_ = delayed_local_psiE_;
  delayed_local_psiE_old_view_ = std::span<double>(delayed_local_psiE_old_);
}

void
AAH_FLUDS::SetDelayedLocalPsiOldToNew()
{
  delayed_local_psi_ = delayed_local_psi_old_;
  delayed_local_psi_view_ = std::span<double>(delayed_local_psi_);
  delayed_local_psiE_ = delayed_local_psiE_old_;
  delayed_local_psiE_view_ = std::span<double>(delayed_local_psiE_);
}

void
AAH_FLUDS::CorrectNewDelayedAngularFlux(const DelayedFluxCorrection& correction)
{
  AddToNewDelayedValues(correction, false);
}

void
AAH_FLUDS::AddToNewDelayedAngularSlope(const DelayedFluxCorrection& correction)
{
  if (csda_enabled_)
    AddToNewDelayedValues(correction, true);
}

template <typename Fn>
void
AAH_FLUDS::ForEachDelayedIncomingFace(const Fn& fn) const
{
  // Per-direction block stride, and the offset of each face node's group block within a direction
  // block, as in UpwindPsi and NLUpwindPsi.
  std::vector<std::size_t> node_offsets;
  for (const auto& face : common_data_.delayed_incoming_faces_)
  {
    const std::size_t block_stride =
      face.prelocI < 0
        ? delayed_local_psi_Gn_block_strideG_
        : static_cast<std::size_t>(common_data_.delayed_prelocI_face_dof_count_[face.prelocI]) *
            num_groups_;
    node_offsets.resize(face.face_dofs.size());
    for (std::size_t fj = 0; fj < face.face_dofs.size(); ++fj)
      node_offsets[fj] = face.face_dofs[fj] * num_groups_;
    fn(face.cell_local_id, face.face, face.prelocI, block_stride, node_offsets);
  }
}

void
AAH_FLUDS::AddToNewDelayedValues(const DelayedFluxCorrection& correction, const bool energy_slope)
{
  ForEachDelayedIncomingFace(
    [&](std::uint32_t cell_local_id,
        unsigned int f,
        int prelocI,
        std::size_t block_stride,
        const std::vector<std::size_t>& node_offsets)
    {
      // The energy slopes share the layout of the angular fluxes.
      double* delayed_psi = nullptr;
      if (prelocI < 0)
        delayed_psi = energy_slope ? delayed_local_psiE_.data() : delayed_local_psi_.data();
      else
        delayed_psi = energy_slope ? delayed_prelocI_outgoing_psiE_[prelocI].data()
                                   : delayed_prelocI_outgoing_psi_[prelocI].data();

      for (std::size_t fj = 0; fj < node_offsets.size(); ++fj)
        for (unsigned int g = 0; g < num_groups_; ++g)
        {
          const double delta = correction(cell_local_id, f, static_cast<unsigned int>(fj), g);
          if (delta == 0.0)
            continue;
          for (std::size_t n = 0; n < num_angles_; ++n)
            delayed_psi[block_stride * n + node_offsets[fj] + g] += delta;
        }
    });
}

void
AAH_FLUDS::TallyDelayedIncomingCurrent(const AngularQuadrature& quadrature,
                                       const std::vector<std::uint32_t>& angle_indices,
                                       const bool subtract_old,
                                       const DelayedCurrentTally& tally) const
{
  OpenSnInternalErrorIf(angle_indices.size() != num_angles_,
                        "AAH FLUDS: " + std::to_string(angle_indices.size()) +
                          " directions were given. The FLUDS has " + std::to_string(num_angles_) +
                          ".");
  const auto& grid = *spds_.GetGrid();
  const auto& omegas = quadrature.GetOmegas();
  const auto& weights = quadrature.GetWeights();

  std::vector<double> inward_weights(num_angles_);
  ForEachDelayedIncomingFace(
    [&](std::uint32_t cell_local_id,
        unsigned int f,
        int prelocI,
        std::size_t block_stride,
        const std::vector<std::size_t>& node_offsets)
    {
      const double* psi_new =
        prelocI < 0 ? delayed_local_psi_.data() : delayed_prelocI_outgoing_psi_[prelocI].data();
      const double* psi_old = prelocI < 0 ? delayed_local_psi_old_.data()
                                          : delayed_prelocI_outgoing_psi_old_[prelocI].data();

      // -w_n Omega_n . n, the factor of the upwind flux in the face term of the sweep
      const auto& normal = grid.GetLocalCell(cell_local_id).faces[f].normal;
      for (std::size_t n = 0; n < num_angles_; ++n)
        inward_weights[n] = -weights[angle_indices[n]] * omegas[angle_indices[n]].Dot(normal);

      for (std::size_t fj = 0; fj < node_offsets.size(); ++fj)
        for (unsigned int g = 0; g < num_groups_; ++g)
        {
          double current = 0.0;
          for (std::size_t n = 0; n < num_angles_; ++n)
          {
            const auto idx = block_stride * n + node_offsets[fj] + g;
            current +=
              inward_weights[n] * (subtract_old ? psi_new[idx] - psi_old[idx] : psi_new[idx]);
          }
          tally(cell_local_id, f, static_cast<unsigned int>(fj), g, current);
        }
    });
}

} // namespace opensn
