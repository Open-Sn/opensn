// SPDX-FileCopyrightText: 2024 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep/angle_aggregation/angle_aggregation.h"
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
    csda_enabled_(csda_enabled),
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
  if (csda_enabled_)
    for (auto& angset : angle_set_groups_)
      for (auto& delayed_data : angset->GetFLUDS().DelayedPrelocIOutgoingPsiE())
        std::fill(delayed_data.begin(), delayed_data.end(), 0.0);

  for (auto& angset : angle_set_groups_)
    std::fill(angset->GetFLUDS().DelayedLocalPsi().begin(),
              angset->GetFLUDS().DelayedLocalPsi().end(),
              0.0);
  if (csda_enabled_)
    for (auto& angset : angle_set_groups_)
      std::fill(angset->GetFLUDS().DelayedLocalPsiE().begin(),
                angset->GetFLUDS().DelayedLocalPsiE().end(),
                0.0);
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
  if (csda_enabled_)
    for (auto& angle_set : angle_set_groups_)
      std::fill(angle_set->GetFLUDS().DelayedLocalPsiEOld().begin(),
                angle_set->GetFLUDS().DelayedLocalPsiEOld().end(),
                0.0);

  // Inter location cycles
  for (auto& angle_set : angle_set_groups_)
    for (auto& loc_vector : angle_set->GetFLUDS().DelayedPrelocIOutgoingPsiOld())
      std::fill(loc_vector.begin(), loc_vector.end(), 0.0);
  if (csda_enabled_)
    for (auto& angle_set : angle_set_groups_)
      for (auto& loc_vector : angle_set->GetFLUDS().DelayedPrelocIOutgoingPsiEOld())
        std::fill(loc_vector.begin(), loc_vector.end(), 0.0);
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

std::pair<size_t, size_t>
AngleAggregation::GetNumDelayedAngularDOFs()
{

  // Check if this is already developed
  if (num_ang_unknowns_avail_)
    return number_angular_unknowns_;

  // If not developed
  size_t local_ang_unknowns = 0;

  for (const auto& [bid, bndry] : boundaries_)
    local_ang_unknowns += bndry->CountDelayedAngularDOFsNew(groupset_id_);

  // Intra-cell cycles
  for (auto& angle_set : angle_set_groups_)
    local_ang_unknowns += angle_set->GetFLUDS().DelayedLocalPsi().size();
  if (csda_enabled_)
    for (auto& angle_set : angle_set_groups_)
      local_ang_unknowns += angle_set->GetFLUDS().DelayedLocalPsiE().size();

  // Inter location cycles
  for (auto& angle_set : angle_set_groups_)
    for (auto& loc_vector : angle_set->GetFLUDS().DelayedPrelocIOutgoingPsi())
      local_ang_unknowns += loc_vector.size();
  if (csda_enabled_)
    for (auto& angle_set : angle_set_groups_)
      for (auto& loc_vector : angle_set->GetFLUDS().DelayedPrelocIOutgoingPsiE())
        local_ang_unknowns += loc_vector.size();

  size_t global_ang_unknowns = 0;
  mpi_comm.all_reduce(local_ang_unknowns, global_ang_unknowns, mpi::op::sum<size_t>());

  number_angular_unknowns_ = {local_ang_unknowns, global_ang_unknowns};

  num_ang_unknowns_avail_ = true;
  return number_angular_unknowns_;
}

void
AngleAggregation::AppendNewDelayedAngularDOFsToArray(int64_t& index, double* x_ref)
{

  for (auto& [bid, bndry] : boundaries_)
    bndry->AppendNewDelayedAngularDOFsToArray(groupset_id_, index, x_ref);

  // Intra-cell cycles
  for (auto& angle_set : angle_set_groups_)
    for (auto val : angle_set->GetFLUDS().DelayedLocalPsi())
    {
      index++;
      x_ref[index] = val;
    }
  if (csda_enabled_)
    for (auto& angle_set : angle_set_groups_)
      for (auto val : angle_set->GetFLUDS().DelayedLocalPsiE())
      {
        index++;
        x_ref[index] = val;
      }

  // Inter location cycles
  for (auto& angle_set : angle_set_groups_)
    for (auto& loc_vector : angle_set->GetFLUDS().DelayedPrelocIOutgoingPsi())
      for (auto val : loc_vector)
      {
        index++;
        x_ref[index] = val;
      }
  if (csda_enabled_)
    for (auto& angle_set : angle_set_groups_)
      for (auto& loc_vector : angle_set->GetFLUDS().DelayedPrelocIOutgoingPsiE())
        for (auto val : loc_vector)
        {
          index++;
          x_ref[index] = val;
        }
}

void
AngleAggregation::AppendOldDelayedAngularDOFsToArray(int64_t& index, double* x_ref)
{

  for (auto& [bid, bndry] : boundaries_)
    bndry->AppendOldDelayedAngularDOFsToArray(groupset_id_, index, x_ref);

  // Intra-cell cycles
  for (auto& angle_set : angle_set_groups_)
    for (auto val : angle_set->GetFLUDS().DelayedLocalPsiOld())
    {
      index++;
      x_ref[index] = val;
    }
  if (csda_enabled_)
    for (auto& angle_set : angle_set_groups_)
      for (auto val : angle_set->GetFLUDS().DelayedLocalPsiEOld())
      {
        index++;
        x_ref[index] = val;
      }

  // Inter location cycles
  for (auto& angle_set : angle_set_groups_)
    for (auto& loc_vector : angle_set->GetFLUDS().DelayedPrelocIOutgoingPsiOld())
      for (auto val : loc_vector)
      {
        index++;
        x_ref[index] = val;
      }
  if (csda_enabled_)
    for (auto& angle_set : angle_set_groups_)
      for (auto& loc_vector : angle_set->GetFLUDS().DelayedPrelocIOutgoingPsiEOld())
        for (auto val : loc_vector)
        {
          index++;
          x_ref[index] = val;
        }
}

void
AngleAggregation::SetOldDelayedAngularDOFsFromArray(int64_t& index, const double* x_ref)
{

  for (auto& [bid, bndry] : boundaries_)
    bndry->SetOldDelayedAngularDOFsFromArray(groupset_id_, index, x_ref);

  // Intra-cell cycles
  for (auto& angle_set : angle_set_groups_)
    for (auto& val : angle_set->GetFLUDS().DelayedLocalPsiOld())
    {
      index++;
      val = x_ref[index];
    }
  if (csda_enabled_)
    for (auto& angle_set : angle_set_groups_)
      for (auto& val : angle_set->GetFLUDS().DelayedLocalPsiEOld())
      {
        index++;
        val = x_ref[index];
      }

  // Inter location cycles
  for (auto& angle_set : angle_set_groups_)
    for (auto& loc_vector : angle_set->GetFLUDS().DelayedPrelocIOutgoingPsiOld())
      for (auto& val : loc_vector)
      {
        index++;
        val = x_ref[index];
      }
  if (csda_enabled_)
    for (auto& angle_set : angle_set_groups_)
      for (auto& loc_vector : angle_set->GetFLUDS().DelayedPrelocIOutgoingPsiEOld())
        for (auto& val : loc_vector)
        {
          index++;
          val = x_ref[index];
        }
}

void
AngleAggregation::SetNewDelayedAngularDOFsFromArray(int64_t& index, const double* x_ref)
{

  for (auto& [bid, bndry] : boundaries_)
    bndry->SetNewDelayedAngularDOFsFromArray(groupset_id_, index, x_ref);

  // Intra-cell cycles
  for (auto& angle_set : angle_set_groups_)
    for (auto& val : angle_set->GetFLUDS().DelayedLocalPsi())
    {
      index++;
      val = x_ref[index];
    }
  if (csda_enabled_)
    for (auto& angle_set : angle_set_groups_)
      for (auto& val : angle_set->GetFLUDS().DelayedLocalPsiE())
      {
        index++;
        val = x_ref[index];
      }

  // Inter location cycles
  for (auto& angle_set : angle_set_groups_)
    for (auto& loc_vector : angle_set->GetFLUDS().DelayedPrelocIOutgoingPsi())
      for (auto& val : loc_vector)
      {
        index++;
        val = x_ref[index];
      }
  if (csda_enabled_)
    for (auto& angle_set : angle_set_groups_)
      for (auto& loc_vector : angle_set->GetFLUDS().DelayedPrelocIOutgoingPsiE())
        for (auto& val : loc_vector)
        {
          index++;
          val = x_ref[index];
        }
}

std::vector<double>
AngleAggregation::GetNewDelayedAngularDOFsAsSTLVector()
{

  std::vector<double> psi_vector;

  auto psi_size = GetNumDelayedAngularDOFs();
  psi_vector.reserve(psi_size.first);

  for (auto& [bid, bndry] : boundaries_)
    bndry->AppendNewDelayedAngularDOFsToVector(groupset_id_, psi_vector);

  // Intra-cell cycles
  for (auto& angle_set : angle_set_groups_)
    for (auto val : angle_set->GetFLUDS().DelayedLocalPsi())
      psi_vector.push_back(val);
  if (csda_enabled_)
    for (auto& angle_set : angle_set_groups_)
      for (auto val : angle_set->GetFLUDS().DelayedLocalPsiE())
        psi_vector.push_back(val);

  // Inter location cycles
  for (auto& angle_set : angle_set_groups_)
    for (auto& loc_vector : angle_set->GetFLUDS().DelayedPrelocIOutgoingPsi())
      for (auto val : loc_vector)
        psi_vector.push_back(val);
  if (csda_enabled_)
    for (auto& angle_set : angle_set_groups_)
      for (auto& loc_vector : angle_set->GetFLUDS().DelayedPrelocIOutgoingPsiE())
        for (auto val : loc_vector)
          psi_vector.push_back(val);

  return psi_vector;
}

void
AngleAggregation::SetNewDelayedAngularDOFsFromSTLVector(const std::vector<double>& stl_vector)
{

  auto psi_size = GetNumDelayedAngularDOFs();
  size_t stl_size = stl_vector.size();
  if (stl_size != psi_size.first)
    throw std::logic_error(std::string(__FUNCTION__) +
                           ": STL-vector size "
                           "is incompatible with number angular unknowns stored "
                           "in the angle-aggregation object.");

  size_t index = 0;
  for (auto& [bid, bndry] : boundaries_)
    bndry->SetNewDelayedAngularDOFsFromVector(groupset_id_, stl_vector, index);

  // Intra-cell cycles
  for (auto& angle_set : angle_set_groups_)
    for (auto& val : angle_set->GetFLUDS().DelayedLocalPsi())
      val = stl_vector[index++];
  if (csda_enabled_)
    for (auto& angle_set : angle_set_groups_)
      for (auto& val : angle_set->GetFLUDS().DelayedLocalPsiE())
        val = stl_vector[index++];

  // Inter location cycles
  for (auto& angle_set : angle_set_groups_)
    for (auto& loc_vector : angle_set->GetFLUDS().DelayedPrelocIOutgoingPsi())
      for (auto& val : loc_vector)
        val = stl_vector[index++];
  if (csda_enabled_)
    for (auto& angle_set : angle_set_groups_)
      for (auto& loc_vector : angle_set->GetFLUDS().DelayedPrelocIOutgoingPsiE())
        for (auto& val : loc_vector)
          val = stl_vector[index++];
}

std::uint64_t
AngleAggregation::GetDelayedAngularDOFLayoutFingerprint() const
{
  // FNV-1a over a sequence of 64-bit integers, each hashed byte by byte from least significant.
  std::uint64_t hash = 14695981039346656037ULL;
  const auto add = [&hash](const std::uint64_t value)
  {
    for (int byte = 0; byte < 8; ++byte)
    {
      hash ^= (value >> (8 * byte)) & 0xffULL;
      hash *= 1099511628211ULL;
    }
  };

  add(csda_enabled_ ? 1 : 0);

  add(grid_->GetLocalCellCount());
  for (const auto& cell : grid_->GetLocalCells())
    add(cell->global_id);

  add(boundaries_.size());
  for (const auto& [bid, bndry] : boundaries_)
  {
    add(bid);
    add(bndry->CountDelayedAngularDOFsOld(groupset_id_));
    // The slots follow the angle sets in sweep order, which the angle-set loop below does not
    // cover when no angle set has delayed unknowns of its own.
    const auto slots = bndry->GetDelayedAngularSlots(groupset_id_);
    add(slots.size());
    for (const auto slot : slots)
      add(slot);
  }

  // Angle sets without delayed unknowns add nothing to the layout.
  for (const auto& angle_set : angle_set_groups_)
  {
    auto& fluds = angle_set->GetFLUDS();
    size_t num_delayed = fluds.DelayedLocalPsiOld().size();
    for (const auto& loc_vector : fluds.DelayedPrelocIOutgoingPsiOld())
      num_delayed += loc_vector.size();
    if (num_delayed == 0)
      continue;

    const auto& angles = angle_set->GetAngleIndices();
    add(angles.size());
    for (const auto angle : angles)
      add(angle);
    add(angle_set->GetNumGroups());

    const auto& spds = angle_set->GetSPDS();
    const auto& local_fas = spds.GetLocalSweepFAS();
    add(local_fas.size());
    for (const auto& [from, to] : local_fas)
    {
      add(from);
      add(to);
    }
    const auto& delayed_dependencies = spds.GetDelayedLocationDependencies();
    add(delayed_dependencies.size());
    for (const auto location : delayed_dependencies)
      add(static_cast<std::uint64_t>(location));

    const auto layout_id = fluds.GetDelayedPsiLayoutIdentifier();
    if (layout_id != 0)
      add(layout_id);

    add(fluds.DelayedLocalPsiOld().size());
    add(fluds.DelayedPrelocIOutgoingPsiOld().size());
    for (const auto& loc_vector : fluds.DelayedPrelocIOutgoingPsiOld())
      add(loc_vector.size());
    if (csda_enabled_)
    {
      add(fluds.DelayedLocalPsiEOld().size());
      for (const auto& loc_vector : fluds.DelayedPrelocIOutgoingPsiEOld())
        add(loc_vector.size());
    }
  }

  return hash;
}

std::vector<double>
AngleAggregation::GetOldDelayedAngularDOFsAsSTLVector()
{

  std::vector<double> psi_vector;

  auto psi_size = GetNumDelayedAngularDOFs();
  psi_vector.reserve(psi_size.first);

  for (auto& [bid, bndry] : boundaries_)
    bndry->AppendOldDelayedAngularDOFsToVector(groupset_id_, psi_vector);

  // Intra-cell cycles
  for (auto& angle_set : angle_set_groups_)
    for (auto val : angle_set->GetFLUDS().DelayedLocalPsiOld())
      psi_vector.push_back(val);
  if (csda_enabled_)
    for (auto& angle_set : angle_set_groups_)
      for (auto val : angle_set->GetFLUDS().DelayedLocalPsiEOld())
        psi_vector.push_back(val);

  // Inter location cycles
  for (auto& angle_set : angle_set_groups_)
    for (auto& loc_vector : angle_set->GetFLUDS().DelayedPrelocIOutgoingPsiOld())
      for (auto val : loc_vector)
        psi_vector.push_back(val);
  if (csda_enabled_)
    for (auto& angle_set : angle_set_groups_)
      for (auto& loc_vector : angle_set->GetFLUDS().DelayedPrelocIOutgoingPsiEOld())
        for (auto val : loc_vector)
          psi_vector.push_back(val);

  return psi_vector;
}

void
AngleAggregation::SetOldDelayedAngularDOFsFromSTLVector(const std::vector<double>& stl_vector)
{

  auto psi_size = GetNumDelayedAngularDOFs();
  size_t stl_size = stl_vector.size();
  if (stl_size != psi_size.first)
    throw std::logic_error(std::string(__FUNCTION__) +
                           ": STL-vector size "
                           "is incompatible with number angular unknowns stored "
                           "in the angle-aggregation object.");

  size_t index = 0;
  for (auto& [bid, bndry] : boundaries_)
    bndry->SetOldDelayedAngularDOFsFromVector(groupset_id_, stl_vector, index);

  // Intra-cell cycles
  for (auto& angle_set : angle_set_groups_)
    for (auto& val : angle_set->GetFLUDS().DelayedLocalPsiOld())
      val = stl_vector[index++];
  if (csda_enabled_)
    for (auto& angle_set : angle_set_groups_)
      for (auto& val : angle_set->GetFLUDS().DelayedLocalPsiEOld())
        val = stl_vector[index++];

  // Inter location cycles
  for (auto& angle_set : angle_set_groups_)
    for (auto& loc_vector : angle_set->GetFLUDS().DelayedPrelocIOutgoingPsiOld())
      for (auto& val : loc_vector)
        val = stl_vector[index++];
  if (csda_enabled_)
    for (auto& angle_set : angle_set_groups_)
      for (auto& loc_vector : angle_set->GetFLUDS().DelayedPrelocIOutgoingPsiEOld())
        for (auto& val : loc_vector)
          val = stl_vector[index++];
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
}

void
AngleAggregation::CorrectNewDelayedAngularFlux(const FLUDS::DelayedFluxCorrection& correction)
{
  for (const auto& [bid, bndry] : boundaries_)
    bndry->CorrectNewDelayedAngularFlux(groupset_id_, correction);

  // Intra-location and inter-location cycles
  for (auto& angle_set : angle_set_groups_)
    angle_set->GetFLUDS().CorrectNewDelayedAngularFlux(correction);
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
  return false;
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
}

std::vector<double>
AngleAggregation::MapNodalValuesToDelayedAngularDOFs(
  const FLUDS::DelayedFluxCorrection& nodal_value)
{
  // Add the nodal values to zeroed delayed storage, so that each lands where the sweep reads it,
  // then restore the delayed angular fluxes.
  const auto saved = GetNewDelayedAngularDOFsAsSTLVector();
  SetNewDelayedAngularDOFsFromSTLVector(std::vector<double>(saved.size(), 0.0));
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
  auto values = GetNewDelayedAngularDOFsAsSTLVector();
  SetNewDelayedAngularDOFsFromSTLVector(saved);
  return values;
}

} // namespace opensn
