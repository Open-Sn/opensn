// SPDX-FileCopyrightText: 2024 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep/layout_hash.h"
#include "framework/utils/error.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep/angle_aggregation/angle_aggregation.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep/sweep_setup_error.h"
#include "modules/linear_boltzmann_solvers/lbs_problem/groupset/lbs_groupset.h"
#include "framework/mesh/mesh/mesh.h"
#include "framework/logging/log.h"
#include "framework/runtime.h"
#include "framework/math/quadratures/angular/product_quadrature.h"
#include "framework/math/quadratures/angular/curvilinear_product_quadrature.h"
#include "caliper/cali.h"
#include <algorithm>
#include <unordered_map>

namespace opensn
{

AngleAggregation::AngleAggregation(const LBSGroupset& groupset,
                                   std::map<uint64_t, std::shared_ptr<SweepBoundary>>& boundaries,
                                   std::shared_ptr<AngularQuadrature>& quadrature,
                                   std::shared_ptr<Mesh>& grid,
                                   bool csda_enabled)
  : groupset_id_(groupset.id),
    num_ang_unknowns_avail_(false),
    delayed_layout_(csda_enabled ? DelayedLayout::CSDA : DelayedLayout::STANDARD),
    grid_(grid),
    quadrature_(quadrature),
    boundaries_(boundaries)
{
  for (const auto& bndry_id_cond : boundaries)
  {
    bndry_id_cond.second->Setup(grid, *quadrature);
  }
}

void
AngleAggregation::ZeroOutgoingDelayedPsi()
{

  for (auto& angset : angle_set_groups_)
    for (auto& delayed_data : angset->GetFLUDS().DelayedPrelocIOutgoingPsi())
      std::fill(delayed_data.begin(), delayed_data.end(), 0.0);
  if (delayed_layout_ == DelayedLayout::CSDA)
    for (auto& angset : angle_set_groups_)
      for (auto& delayed_data : angset->GetFLUDS().DelayedPrelocIOutgoingPsiE())
        std::fill(delayed_data.begin(), delayed_data.end(), 0.0);

  for (auto& angset : angle_set_groups_)
    std::fill(angset->GetFLUDS().DelayedLocalPsi().begin(),
              angset->GetFLUDS().DelayedLocalPsi().end(),
              0.0);
  if (delayed_layout_ != DelayedLayout::STANDARD)
  {
    if (delayed_layout_ == DelayedLayout::DEVICE)
    {
      device_delayed_flux_->Clear(FluxVersion::NEW);
    }
    else
      for (auto& angset : angle_set_groups_)
        std::fill(angset->GetFLUDS().DelayedLocalPsiE().begin(),
                  angset->GetFLUDS().DelayedLocalPsiE().end(),
                  0.0);
  }
}

void
AngleAggregation::ZeroIncomingDelayedPsi()
{

  // Opposing reflecting bndries
  for (const auto& [bid, bndry] : boundaries_)
    bndry->ZeroOpposingDelayedAngularFluxOld(groupset_id_);

  // Intra-cell cycles
  for (auto& angle_set : angle_set_groups_)
    std::fill(angle_set->GetFLUDS().DelayedLocalPsiOld().begin(),
              angle_set->GetFLUDS().DelayedLocalPsiOld().end(),
              0.0);
  if (delayed_layout_ == DelayedLayout::CSDA)
    for (auto& angle_set : angle_set_groups_)
      std::fill(angle_set->GetFLUDS().DelayedLocalPsiEOld().begin(),
                angle_set->GetFLUDS().DelayedLocalPsiEOld().end(),
                0.0);

  // Inter location cycles
  for (auto& angle_set : angle_set_groups_)
    for (auto& loc_vector : angle_set->GetFLUDS().DelayedPrelocIOutgoingPsiOld())
      std::fill(loc_vector.begin(), loc_vector.end(), 0.0);
  if (delayed_layout_ != DelayedLayout::STANDARD)
  {
    if (delayed_layout_ == DelayedLayout::DEVICE)
    {
      detail::RunSweepStepOrAbort([&] { device_delayed_flux_->Clear(FluxVersion::OLD); },
                                  "Device CBC delayed flux OLD clear");
    }
    else
      for (auto& angle_set : angle_set_groups_)
        for (auto& loc_vector : angle_set->GetFLUDS().DelayedPrelocIOutgoingPsiEOld())
          std::fill(loc_vector.begin(), loc_vector.end(), 0.0);
  }
}

void
AngleAggregation::BuildDirnumToAnglesetMap()
{
  for (auto& angle_set : angle_set_groups_)
  {
    for (const auto& angle_idx : angle_set->GetAngleIndices())
    {
      dir_to_angleset_[angle_idx] = angle_set.get();
    }
  }
}

void
AngleAggregation::ResetAngleSetDependencies()
{
  num_ang_unknowns_avail_ = false;
  number_angular_unknowns_ = {0, 0};
  following_angle_sets_map_.clear();

  for (auto& angle_set : angle_set_groups_)
    angle_set->ResetNumDependencies();
}

void
AngleAggregation::SetupAngleSetDependencies()
{
  CALI_CXX_MARK_SCOPE("AngleSetDependencies");

  ResetAngleSetDependencies();

  // In curvilinear geometry (RZ and 1D spherical) the angular-derivative term couples the
  // directions of each direction set in sequence order, so every cell must see them in that
  // order: in RZ the azimuthal sequence of each polar level, in 1D spherical geometry the
  // directions in order of increasing mu. Chain consecutive angle sets along each sequence, for
  // any aggregation, so the ordering holds on every rank regardless of the boundary conditions
  // (for example, an RZ annulus or a hollow sphere, which have no reflecting axis or center).
  const auto* curvi_quad = dynamic_cast<const CurvilinearProductQuadrature*>(quadrature_.get());
  const auto* product_quad = dynamic_cast<const ProductQuadrature*>(quadrature_.get());
  const bool curvilinear_sequence = curvi_quad and product_quad and
                                    ((quadrature_->GetDimension() == 2 and
                                      GetCoordinateSystem() == CoordinateSystemType::CYLINDRICAL) or
                                     (quadrature_->GetDimension() == 1 and
                                      GetCoordinateSystem() == CoordinateSystemType::SPHERICAL));
  if (curvilinear_sequence)
  {
    for (const auto& dir_set : product_quad->GetDirectionMap())
    {
      AngleSet* prev = nullptr;
      for (const auto dir_id : dir_set.second)
      {
        auto it = dir_to_angleset_.find(dir_id);
        if (it == dir_to_angleset_.end())
          continue;
        AngleSet* current = it->second;
        if (prev and prev != current)
          following_angle_sets_map_[prev].insert(current);
        prev = current;
      }
    }
  }

  for (auto& angle_set : angle_set_groups_)
  {
    auto& following_angle_sets = following_angle_sets_map_[angle_set.get()];
    for (const auto& [bid, bndry] : boundaries_)
      bndry->GetFollowingAngleSets(groupset_id_, following_angle_sets, *this, *angle_set);
    angle_set->UpdateSweepDependencies(following_angle_sets);
  }
}

std::size_t
AngleAggregation::GetLocalNumDelayedAngularDOFs() const
{
  if (num_ang_unknowns_avail_)
    return number_angular_unknowns_.first;

  std::size_t local_ang_unknowns = 0;

  for (const auto& [bid, bndry] : boundaries_)
    local_ang_unknowns += bndry->CountDelayedAngularDOFsNew(groupset_id_);

  // Intra-cell cycles
  for (const auto& angle_set : angle_set_groups_)
    local_ang_unknowns += angle_set->GetFLUDS().DelayedLocalPsi().size();
  if (delayed_layout_ == DelayedLayout::CSDA)
    for (const auto& angle_set : angle_set_groups_)
      local_ang_unknowns += angle_set->GetFLUDS().DelayedLocalPsiE().size();

  // Inter location cycles
  for (const auto& angle_set : angle_set_groups_)
    for (auto& loc_vector : angle_set->GetFLUDS().DelayedPrelocIOutgoingPsi())
      local_ang_unknowns += loc_vector.size();
  if (delayed_layout_ != DelayedLayout::STANDARD)
  {
    if (delayed_layout_ == DelayedLayout::DEVICE)
    {
      local_ang_unknowns += device_delayed_flux_->Count();
    }
    else
      for (const auto& angle_set : angle_set_groups_)
        for (auto& loc_vector : angle_set->GetFLUDS().DelayedPrelocIOutgoingPsiE())
          local_ang_unknowns += loc_vector.size();
  }

  return local_ang_unknowns;
}

std::pair<size_t, size_t>
AngleAggregation::GetNumDelayedAngularDOFs()
{
  if (num_ang_unknowns_avail_)
    return number_angular_unknowns_;

  const auto local_ang_unknowns = GetLocalNumDelayedAngularDOFs();
  size_t global_ang_unknowns = 0;
  mpi_comm.all_reduce(local_ang_unknowns, global_ang_unknowns, mpi::op::sum<size_t>());

  number_angular_unknowns_ = {local_ang_unknowns, global_ang_unknowns};

  num_ang_unknowns_avail_ = true;
  return number_angular_unknowns_;
}

void
AngleAggregation::CopyNewDelayedAngularDOFsToDevice(std::span<double> destination) const
{
  const auto count = device_delayed_flux_ ? device_delayed_flux_->Count() : 0;
  OpenSnLogicalErrorIf(destination.size() != count,
                       "The device CBC lagged flux extent differs from the WGS vector tail.");
  if (not destination.empty())
    device_delayed_flux_->ReadNewToDevice(destination.data());
}

void
AngleAggregation::SetOldDelayedAngularDOFsFromDevice(std::span<const double> source)
{
  const auto count = device_delayed_flux_ ? device_delayed_flux_->Count() : 0;
  OpenSnLogicalErrorIf(source.size() != count,
                       "The device CBC lagged flux extent differs from the WGS vector tail.");
  if (not source.empty())
    device_delayed_flux_->WriteOldFromDevice(source.data());
}

template <class Visit>
void
AngleAggregation::VisitHostDelayedFlux(FluxVersion version, const Visit& visit)
{
  const bool old = version == FluxVersion::OLD;
  // This order is part of the restart layout.
  for (auto& angle_set : angle_set_groups_)
  {
    auto& fluds = angle_set->GetFLUDS();
    visit(old ? fluds.DelayedLocalPsiOld() : fluds.DelayedLocalPsi());
  }
  if (delayed_layout_ == DelayedLayout::CSDA)
    for (auto& angle_set : angle_set_groups_)
    {
      auto& fluds = angle_set->GetFLUDS();
      visit(old ? fluds.DelayedLocalPsiEOld() : fluds.DelayedLocalPsiE());
    }
  for (auto& angle_set : angle_set_groups_)
  {
    auto& fluds = angle_set->GetFLUDS();
    for (auto values :
         old ? fluds.DelayedPrelocIOutgoingPsiOld() : fluds.DelayedPrelocIOutgoingPsi())
      visit(values);
  }
  if (delayed_layout_ == DelayedLayout::CSDA)
    for (auto& angle_set : angle_set_groups_)
    {
      auto& fluds = angle_set->GetFLUDS();
      for (auto values :
           old ? fluds.DelayedPrelocIOutgoingPsiEOld() : fluds.DelayedPrelocIOutgoingPsiE())
        visit(values);
    }
}

void
AngleAggregation::AppendDelayedToArray(FluxVersion version, int64_t& index, double* x_ref)
{
  for (auto& [bid, bndry] : boundaries_)
  {
    if (version == FluxVersion::OLD)
      bndry->AppendOldDelayedAngularDOFsToArray(groupset_id_, index, x_ref);
    else
      bndry->AppendNewDelayedAngularDOFsToArray(groupset_id_, index, x_ref);
  }

  VisitHostDelayedFlux(version,
                       [&](std::span<double> values)
                       {
                         for (const auto val : values)
                           x_ref[++index] = val;
                       });

  if (delayed_layout_ == DelayedLayout::DEVICE)
  {
    detail::RunSweepStepOrAbort(
      [&]
      {
        device_delayed_flux_->Read(
          version,
          {x_ref == nullptr ? nullptr : x_ref + (index + 1), device_delayed_flux_->Count()});
      },
      version == FluxVersion::OLD ? "Device CBC delayed flux OLD read"
                                  : "Device CBC delayed flux NEW read");
    index += static_cast<std::int64_t>(device_delayed_flux_->Count());
  }
}

void
AngleAggregation::SetDelayedFromArray(FluxVersion version, int64_t& index, const double* x_ref)
{
  for (auto& [bid, bndry] : boundaries_)
  {
    if (version == FluxVersion::OLD)
      bndry->SetOldDelayedAngularDOFsFromArray(groupset_id_, index, x_ref);
    else
      bndry->SetNewDelayedAngularDOFsFromArray(groupset_id_, index, x_ref);
  }

  VisitHostDelayedFlux(version,
                       [&](std::span<double> values)
                       {
                         for (auto& val : values)
                           val = x_ref[++index];
                       });

  if (delayed_layout_ == DelayedLayout::DEVICE)
  {
    detail::RunSweepStepOrAbort(
      [&]
      {
        device_delayed_flux_->Write(
          version,
          {x_ref == nullptr ? nullptr : x_ref + (index + 1), device_delayed_flux_->Count()});
      },
      version == FluxVersion::OLD ? "Device CBC delayed flux OLD write"
                                  : "Device CBC delayed flux NEW write");
    index += static_cast<std::int64_t>(device_delayed_flux_->Count());
  }
}

void
AngleAggregation::AppendNewDelayedAngularDOFsToArray(int64_t& index, double* x_ref)
{
  AppendDelayedToArray(FluxVersion::NEW, index, x_ref);
}

void
AngleAggregation::AppendOldDelayedAngularDOFsToArray(int64_t& index, double* x_ref)
{
  AppendDelayedToArray(FluxVersion::OLD, index, x_ref);
}

void
AngleAggregation::SetOldDelayedAngularDOFsFromArray(int64_t& index, const double* x_ref)
{
  SetDelayedFromArray(FluxVersion::OLD, index, x_ref);
}

void
AngleAggregation::SetNewDelayedAngularDOFsFromArray(int64_t& index, const double* x_ref)
{
  SetDelayedFromArray(FluxVersion::NEW, index, x_ref);
}

std::vector<double>
AngleAggregation::GetDelayedVector(FluxVersion version)
{
  std::vector<double> psi_vector;

  const auto size = GetLocalNumDelayedAngularDOFs();
  const auto Reserve = [&] { psi_vector.reserve(size); };
  if (delayed_layout_ == DelayedLayout::DEVICE)
    detail::RunSweepStepOrAbort(Reserve,
                                version == FluxVersion::OLD
                                  ? "Device CBC delayed flux OLD allocation"
                                  : "Device CBC delayed flux NEW allocation");
  else
    Reserve();

  for (auto& [bid, bndry] : boundaries_)
  {
    if (version == FluxVersion::OLD)
      bndry->AppendOldDelayedAngularDOFsToVector(groupset_id_, psi_vector);
    else
      bndry->AppendNewDelayedAngularDOFsToVector(groupset_id_, psi_vector);
  }

  VisitHostDelayedFlux(version,
                       [&](std::span<double> values)
                       {
                         if (not values.empty())
                           psi_vector.insert(psi_vector.end(), values.begin(), values.end());
                       });

  if (delayed_layout_ == DelayedLayout::DEVICE)
  {
    const auto begin = psi_vector.size();
    detail::RunSweepStepOrAbort(
      [&]
      {
        psi_vector.resize(begin + device_delayed_flux_->Count());
        device_delayed_flux_->Read(version, std::span(psi_vector).subspan(begin));
      },
      version == FluxVersion::OLD ? "Device CBC delayed flux OLD read"
                                  : "Device CBC delayed flux NEW read");
  }

  return psi_vector;
}

void
AngleAggregation::SetDelayedVector(FluxVersion version, const std::vector<double>& stl_vector)
{
  const auto num_local_dofs = GetLocalNumDelayedAngularDOFs();
  OpenSnLogicalErrorIf(stl_vector.size() != num_local_dofs,
                       "The vector has " + std::to_string(stl_vector.size()) +
                         " entries, but the angle aggregation stores " +
                         std::to_string(num_local_dofs) + " delayed angular unknowns.");

  size_t index = 0;
  for (auto& [bid, bndry] : boundaries_)
  {
    if (version == FluxVersion::OLD)
      bndry->SetOldDelayedAngularDOFsFromVector(groupset_id_, stl_vector, index);
    else
      bndry->SetNewDelayedAngularDOFsFromVector(groupset_id_, stl_vector, index);
  }

  VisitHostDelayedFlux(version,
                       [&](std::span<double> values)
                       {
                         for (auto& val : values)
                           val = stl_vector[index++];
                       });

  if (delayed_layout_ == DelayedLayout::DEVICE)
  {
    detail::RunSweepStepOrAbort(
      [&] { device_delayed_flux_->Write(version, std::span(stl_vector).subspan(index)); },
      version == FluxVersion::OLD ? "Device CBC delayed flux OLD write"
                                  : "Device CBC delayed flux NEW write");
  }
}

std::vector<double>
AngleAggregation::GetNewDelayedAngularDOFsAsSTLVector()
{
  return GetDelayedVector(FluxVersion::NEW);
}

void
AngleAggregation::SetNewDelayedAngularDOFsFromSTLVector(const std::vector<double>& stl_vector)
{
  SetDelayedVector(FluxVersion::NEW, stl_vector);
}

void
AngleAggregation::SetDeviceDelayedFlux(std::unique_ptr<DeviceDelayedFlux> storage)
{
  OpenSnLogicalErrorIf(delayed_layout_ == DelayedLayout::CSDA,
                       "Device CBC: the lagged flux layout cannot use CSDA.");
  device_delayed_flux_ = std::move(storage);
  delayed_layout_ = device_delayed_flux_ ? DelayedLayout::DEVICE : DelayedLayout::STANDARD;
  num_ang_unknowns_avail_ = false;
}

std::uint64_t
AngleAggregation::GetDelayedAngularDOFLayoutFingerprint() const
{
  detail::LayoutHash hash;

  hash.Add(delayed_layout_ == DelayedLayout::CSDA ? 1 : 0);

  hash.Add(grid_->GetLocalCellCount());
  for (const auto& cell : grid_->GetLocalCells())
    hash.Add(cell->global_id);

  hash.Add(boundaries_.size());
  for (const auto& [bid, bndry] : boundaries_)
  {
    hash.Add(bid);
    hash.Add(bndry->CountDelayedAngularDOFsOld(groupset_id_));
    // The slots follow the angle sets in sweep order, which the angle-set loop below does not
    // cover when no angle set has delayed unknowns of its own.
    const auto slots = bndry->GetDelayedAngularSlots(groupset_id_);
    hash.Add(slots.size());
    for (const auto slot : slots)
      hash.Add(slot);
  }

  for (std::size_t i = 0; i < angle_set_groups_.size(); ++i)
  {
    const auto& angle_set = angle_set_groups_[i];
    auto& fluds = angle_set->GetFLUDS();
    size_t num_delayed = fluds.DelayedLocalPsiOld().size();
    for (const auto& loc_vector : fluds.DelayedPrelocIOutgoingPsiOld())
      num_delayed += loc_vector.size();
    if (num_delayed == 0 and
        not(device_delayed_flux_ and device_delayed_flux_->HasAngleSetValues(i)))
      continue;

    const auto& angles = angle_set->GetAngleIndices();
    hash.Add(angles.size());
    for (const auto angle : angles)
      hash.Add(angle);
    hash.Add(angle_set->GetNumGroups());

    const auto& spds = angle_set->GetSPDS();
    const auto& local_fas = spds.GetLocalSweepFAS();
    hash.Add(local_fas.size());
    for (const auto& [from, to] : local_fas)
    {
      hash.Add(from);
      hash.Add(to);
    }
    const auto& delayed_dependencies = spds.GetDelayedLocationDependencies();
    hash.Add(delayed_dependencies.size());
    for (const auto location : delayed_dependencies)
      hash.Add(static_cast<std::uint64_t>(location));

    const auto layout_id = fluds.GetDelayedPsiLayoutIdentifier();
    if (layout_id != 0)
      hash.Add(layout_id);

    hash.Add(fluds.DelayedLocalPsiOld().size());
    hash.Add(fluds.DelayedPrelocIOutgoingPsiOld().size());
    for (const auto& loc_vector : fluds.DelayedPrelocIOutgoingPsiOld())
      hash.Add(loc_vector.size());
    if (delayed_layout_ == DelayedLayout::CSDA)
    {
      hash.Add(fluds.DelayedLocalPsiEOld().size());
      for (const auto& loc_vector : fluds.DelayedPrelocIOutgoingPsiEOld())
        hash.Add(loc_vector.size());
    }
  }

  return hash.Get();
}

std::vector<double>
AngleAggregation::GetOldDelayedAngularDOFsAsSTLVector()
{
  return GetDelayedVector(FluxVersion::OLD);
}

void
AngleAggregation::SetOldDelayedAngularDOFsFromSTLVector(const std::vector<double>& stl_vector)
{
  SetDelayedVector(FluxVersion::OLD, stl_vector);
}

void
AngleAggregation::SetDelayedPsiOld2New()
{

  for (auto& [bid, bndry] : boundaries_)
    bndry->CopyDelayedAngularFluxOldToNew(groupset_id_);

  // Intra-cell cycles
  for (auto& angle_set : angle_set_groups_)
    angle_set->GetFLUDS().SetDelayedLocalPsiOldToNew();

  // Inter location cycles
  for (auto& angle_set : angle_set_groups_)
    angle_set->GetFLUDS().SetDelayedOutgoingPsiOldToNew();
  if (device_delayed_flux_)
    detail::RunSweepStepOrAbort([&] { device_delayed_flux_->CopyVersion(FluxVersion::NEW); },
                                "Device CBC delayed flux OLD to NEW copy");
}

void
AngleAggregation::SetDelayedPsiNew2Old()
{

  for (auto& [bid, bndry] : boundaries_)
    bndry->CopyDelayedAngularFluxNewToOld(groupset_id_);

  // Intra-cell cycles
  for (auto& angle_set : angle_set_groups_)
    angle_set->GetFLUDS().SetDelayedLocalPsiNewToOld();

  // Inter location cycles
  for (auto& angle_set : angle_set_groups_)
    angle_set->GetFLUDS().SetDelayedOutgoingPsiNewToOld();
  if (device_delayed_flux_)
    detail::RunSweepStepOrAbort([&] { device_delayed_flux_->CopyVersion(FluxVersion::OLD); },
                                "Device CBC delayed flux NEW to OLD copy");
}

void
AngleAggregation::CorrectNewDelayedAngularFlux(const FLUDS::DelayedFluxCorrection& correction)
{
  for (const auto& [bid, bndry] : boundaries_)
    bndry->CorrectNewDelayedAngularFlux(groupset_id_, correction);

  // Intra-location and inter-location cycles
  for (auto& angle_set : angle_set_groups_)
    angle_set->GetFLUDS().CorrectNewDelayedAngularFlux(correction);
  if (device_delayed_flux_)
    detail::RunSweepStepOrAbort([&] { device_delayed_flux_->Correct(correction); },
                                "Device CBC delayed flux NEW correction");
}

bool
AngleAggregation::HasLocalDelayedAngularFlux() const
{
  for (const auto& [bid, bndry] : boundaries_)
    if (bndry->CountDelayedAngularDOFsNew(groupset_id_) > 0)
      return true;
  for (const auto& angle_set : angle_set_groups_)
    if (angle_set->GetFLUDS().HasDelayedAngularFlux())
      return true;
  return device_delayed_flux_ and device_delayed_flux_->Count() != 0;
}

void
AngleAggregation::TallyDelayedIncomingCurrent(const bool subtract_old,
                                              const FLUDS::DelayedCurrentTally& tally) const
{
  for (const auto& [bid, bndry] : boundaries_)
    bndry->TallyDelayedIncomingCurrent(groupset_id_, *quadrature_, subtract_old, tally);

  // Intra-location and inter-location cycles
  for (const auto& angle_set : angle_set_groups_)
    angle_set->GetFLUDS().TallyDelayedIncomingCurrent(
      *quadrature_, angle_set->GetAngleIndices(), subtract_old, tally);
  if (device_delayed_flux_)
    detail::RunSweepStepOrAbort([&]
                                { device_delayed_flux_->Tally(*quadrature_, subtract_old, tally); },
                                "Device CBC delayed flux current tally");
}

std::vector<double>
AngleAggregation::MapNodalValuesToDelayedAngularDOFs(
  const FLUDS::DelayedFluxCorrection& nodal_value)
{
  // Add the nodal values to zeroed delayed storage, so that each lands where the sweep reads it,
  // then restore the delayed angular fluxes.
  const auto saved = GetNewDelayedAngularDOFsAsSTLVector();
  {
    std::vector<double> zeroes;
    const auto Allocate = [&] { zeroes.resize(saved.size(), 0.0); };
    if (delayed_layout_ == DelayedLayout::DEVICE)
      detail::RunSweepStepOrAbort(Allocate, "Device CBC delayed flux correction allocation");
    else
      Allocate();
    SetNewDelayedAngularDOFsFromSTLVector(zeroes);
  }
  for (const auto& [bid, bndry] : boundaries_)
  {
    bndry->CorrectNewDelayedAngularFlux(groupset_id_, nodal_value);
    bndry->AddToNewDelayedAngularSlope(groupset_id_, nodal_value);
  }
  for (auto& angle_set : angle_set_groups_)
  {
    angle_set->GetFLUDS().CorrectNewDelayedAngularFlux(nodal_value);
    angle_set->GetFLUDS().AddToNewDelayedAngularSlope(nodal_value);
  }
  if (device_delayed_flux_)
    detail::RunSweepStepOrAbort([&] { device_delayed_flux_->Correct(nodal_value); },
                                "Device CBC delayed flux NEW correction");
  auto values = GetNewDelayedAngularDOFsAsSTLVector();
  SetNewDelayedAngularDOFsFromSTLVector(saved);
  return values;
}

} // namespace opensn
