// SPDX-FileCopyrightText: 2024 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep/boundary/reflecting_boundary.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep/angle_aggregation/angle_aggregation.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep/angle_set/angle_set.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep/sweep.h"
#include "modules/linear_boltzmann_solvers/lbs_problem/groupset/lbs_groupset.h"
#include "framework/mesh/mesh/mesh.h"
#include <algorithm>
#include <cmath>
#include <optional>
#include <limits>
#include <span>
#include <stdexcept>
#include <string>
#include <utility>

namespace opensn
{

template <bool ApplyOnOldFlux, typename Fn>
void
ReflectingBoundary::TransformGroupset(int groupset_id, Fn&& fn)
{
  if (not opposing_reflected_)
    return;
  auto&& f = std::forward<Fn>(fn);
  const auto& extra_data = extra_data_[groupset_id];
  const auto old_stride = extra_data.old_stride;
  double* flux = GetBoundaryFlux(groupset_id, ApplyOnOldFlux ? old_stride : 0);
  std::size_t size = old_stride * bank_[groupset_id].groupset_size;
  std::span<double> flux_view(flux, size);
  f(flux_view);
}

template <bool ApplyOnOldFlux, typename Fn>
void
ReflectingBoundary::TransformGroupset(int groupset_id, Fn&& fn) const
{
  if (not opposing_reflected_)
    return;
  auto&& f = std::forward<Fn>(fn);
  const auto& extra_data = extra_data_[groupset_id];
  const auto old_stride = extra_data.old_stride;
  const double* flux = GetBoundaryFlux(groupset_id, ApplyOnOldFlux ? old_stride : 0);
  std::size_t size = old_stride * bank_[groupset_id].groupset_size;
  std::span<const double> flux_view(flux, size);
  f(flux_view);
}

template <bool ApplyOnOldFlux, typename Fn>
void
ReflectingBoundary::ForEachDelayedAngularFlux(int groupset_id, Fn&& fn)
{
  if (not opposing_reflected_)
    return;
  auto&& f = std::forward<Fn>(fn);
  const auto& extra_data = extra_data_[groupset_id];
  const auto old_stride = extra_data.old_stride;
  double* flux = GetBoundaryFlux(groupset_id, ApplyOnOldFlux ? old_stride : 0);
  std::size_t size = old_stride * bank_[groupset_id].groupset_size;
  std::for_each_n(flux, size, f);
}

template <bool ApplyOnOldFlux, typename Fn>
void
ReflectingBoundary::ForEachDelayedAngularFlux(int groupset_id, Fn&& fn) const
{
  if (not opposing_reflected_)
    return;
  auto&& f = std::forward<Fn>(fn);
  const auto& extra_data = extra_data_[groupset_id];
  const auto old_stride = extra_data.old_stride;
  const double* flux = GetBoundaryFlux(groupset_id, ApplyOnOldFlux ? old_stride : 0);
  std::size_t size = old_stride * bank_[groupset_id].groupset_size;
  std::for_each_n(flux, size, f);
}

template <bool ApplyOnOldFlux, typename Fn>
void
ReflectingBoundary::ForEachDelayedAngularSlope(int groupset_id, Fn&& fn)
{
  if (not opposing_reflected_ or not delayed_angular_slope_enabled_)
    return;
  auto&& f = std::forward<Fn>(fn);
  const auto& extra_data = extra_data_[groupset_id];
  const auto old_stride = extra_data.old_stride;
  const auto offset = extra_data.slope_stride + (ApplyOnOldFlux ? old_stride : 0);
  double* slope = GetBoundaryFlux(groupset_id, offset);
  std::size_t size = old_stride * bank_[groupset_id].groupset_size;
  std::for_each_n(slope, size, f);
}

template <bool ApplyOnOldFlux, typename Fn>
void
ReflectingBoundary::ForEachDelayedAngularSlope(int groupset_id, Fn&& fn) const
{
  if (not opposing_reflected_ or not delayed_angular_slope_enabled_)
    return;
  auto&& f = std::forward<Fn>(fn);
  const auto& extra_data = extra_data_[groupset_id];
  const auto old_stride = extra_data.old_stride;
  const auto offset = extra_data.slope_stride + (ApplyOnOldFlux ? old_stride : 0);
  const double* slope = GetBoundaryFlux(groupset_id, offset);
  std::size_t size = old_stride * bank_[groupset_id].groupset_size;
  std::for_each_n(slope, size, f);
}

template <typename Fn>
void
ReflectingBoundary::AppendDelayedAngularFields(int groupset_id, bool old_store, Fn fn) const
{
  if (old_store)
  {
    ForEachDelayedAngularFlux<true>(groupset_id, fn);
    ForEachDelayedAngularSlope<true>(groupset_id, fn);
  }
  else
  {
    ForEachDelayedAngularFlux<false>(groupset_id, fn);
    ForEachDelayedAngularSlope<false>(groupset_id, fn);
  }
}

ReflectingBoundary::ReflectingBoundary(BoundaryBank& bank,
                                       std::uint64_t bid,
                                       const std::shared_ptr<Mesh>& grid,
                                       const std::vector<LBSGroupset>& groupsets,
                                       const Vector3& normal,
                                       CoordinateSystemType coord_type)
  : SweepBoundary(bank, LBSBoundaryType::REFLECTING), normal_(normal), coord_type_(coord_type)
{
  extra_data_.reserve(groupsets.size());
  extra_data_.resize(groupsets.size());

  std::uint64_t face_node_counter = 0;
  for (const auto& cell : grid->GetLocalCells())
  {
    const auto& cell_id = cell->local_id;
    for (unsigned int f = 0; f < cell->faces.size(); ++f)
    {
      const auto& face = cell->faces[f];
      if (not face.has_neighbor and face.neighbor_id == bid)
      {
        const auto num_face_nodes = face.vertex_ids.size();
        for (unsigned int fnode = 0; fnode < num_face_nodes; ++fnode)
        {
          FaceNode fn(cell_id, f, fnode);
          facenode_to_index_[fn] = face_node_counter++;
        }
      }
    }
  }
}

std::vector<std::uint32_t>
ReflectingBoundary::MapReflectedDirections(const AngularQuadrature& quadrature,
                                           const Vector3& normal,
                                           const CoordinateSystemType coord_type)
{
  const auto num_angles = quadrature.GetNumAngles();
  std::vector<std::uint32_t> reflected_anglenum(num_angles);

  const Vector3 ihat(1.0, 0.0, 0.0);
  const Vector3 jhat(0.0, 1.0, 0.0);

  for (std::uint32_t n = 0; n < num_angles; ++n)
  {
    const Vector3& omega_n = quadrature.GetOmega(n);
    Vector3 omega_reflected;

    switch (coord_type)
    {
      case CoordinateSystemType::SPHERICAL:
        // 1D spherical directions are (sqrt(1 - mu^2), 0, mu); reflection maps mu to -mu.
        omega_reflected = Vector3(omega_n.x, omega_n.y, -omega_n.z);
        break;
      case CoordinateSystemType::CYLINDRICAL:
      {
        // Reflection is supported on the symmetry axis and on constant-z planes. Other
        // orientations, such as the outer radial boundary, have no mirror direction in the
        // RZ quadrature.
        OpenSnInvalidArgumentIf(
          std::fabs(normal.Dot(jhat)) <= 0.999999 and normal.Dot(ihat) >= -0.999999,
          "ReflectingBoundary: Reflecting boundaries in RZ are supported only on the symmetry "
          "axis (rmin) and on constant-z planes. Use vacuum or isotropic on other boundaries.");
        omega_reflected = omega_n - 2.0 * normal * omega_n.Dot(normal);
        break;
      }
      case CoordinateSystemType::CARTESIAN:
      default:
        omega_reflected = omega_n - 2.0 * normal * omega_n.Dot(normal);
        break;
    }

    // A locally refined quadrature can have several directions within the tolerance, so take the
    // nearest. For unit directions the squared distance is |a - b|^2 = 2 (1 - a.b).
    std::optional<std::uint32_t> mirror;
    double nearest_distance_sq = 2.0 * epsilon_;
    for (std::uint32_t nstar = 0; nstar < num_angles; ++nstar)
    {
      const double distance_sq = (quadrature.GetOmega(nstar) - omega_reflected).NormSquare();
      if (distance_sq < nearest_distance_sq)
      {
        mirror = nstar;
        nearest_distance_sq = distance_sq;
        if (distance_sq == 0.0)
          break;
      }
    }
    if (not mirror)
    {
      throw std::logic_error("ReflectingBoundary: Reflected angle not found for angle " +
                             std::to_string(n) + " with direction " + omega_n.PrintStr() +
                             ".\nThis can happen for two reasons:\n1) A quadrature is used "
                             "that is not symmetric about the axis associated with the "
                             "reflected boundary.\n2) The reflecting boundary is not "
                             "aligned with a reflecting axis of the quadrature.");
    }

    reflected_anglenum[n] = *mirror;

    // The reflected flux carries the incident current back only if a direction and its mirror
    // have the same weight. Otherwise the boundary creates or destroys particles.
    const double weight = quadrature.GetWeight(n);
    const double reflected_weight = quadrature.GetWeight(reflected_anglenum[n]);
    const double weight_tolerance = 64.0 * std::numeric_limits<double>::epsilon() *
                                    std::max({1.0, std::fabs(weight), std::fabs(reflected_weight)});
    if (std::fabs(weight - reflected_weight) > weight_tolerance)
      throw std::logic_error("ReflectingBoundary: Angle " + std::to_string(n) + " with direction " +
                             omega_n.PrintStr() + " and its reflected angle " +
                             std::to_string(reflected_anglenum[n]) +
                             " have different quadrature weights. A reflecting boundary requires "
                             "a quadrature whose weights are symmetric about the boundary.");
  }

  // Each incoming direction must have exactly one outgoing partner.
  for (std::uint32_t n = 0; n < num_angles; ++n)
    if (reflected_anglenum[reflected_anglenum[n]] != n)
      throw std::logic_error("ReflectingBoundary: Mirror directions do not form reciprocal pairs.");

  return reflected_anglenum;
}

void
ReflectingBoundary::InitializeReflectingMap(const std::vector<LBSGroupset>& groupsets)
{
  for (const auto& groupset : groupsets)
    extra_data_[groupset.id].reflected_anglenum =
      MapReflectedDirections(*groupset.quadrature, normal_, coord_type_);
}

void
ReflectingBoundary::InitializeAngleDependent(const std::vector<LBSGroupset>& groupsets)
{
  for (const auto& groupset : groupsets)
  {
    const auto& quadrature = groupset.quadrature;
    auto& angle_agg = *(groupset.angle_agg);
    auto num_angles = quadrature->GetNumAngles();
    auto& extra_data = extra_data_[groupset.id];
    auto& map_dirnum = extra_data.map_dirnum;
    auto& reflected_anglenum = extra_data.reflected_anglenum;
    auto& node_stride = extra_data.node_stride;
    auto& old_stride = extra_data.old_stride;
    auto& slope_stride = extra_data.slope_stride;

    map_dirnum.reserve(num_angles);
    map_dirnum.resize(num_angles, std::numeric_limits<std::uint64_t>::max());

    std::uint64_t internal_angle_idx = 0;
    for (const auto& angleset : angle_agg)
    {
      int inout_counter = 0;
      unsigned int orthogonal_counter = 0;
      for (const auto& angle : angleset->GetAngleIndices())
      {
        double dot = normal_.Dot(quadrature->GetOmega(angle));
        orthogonal_counter += (dot == 0);
        inout_counter += (dot > 0) - (dot < 0);
      }
      if (std::abs(inout_counter) + orthogonal_counter != angleset->GetAngleIndices().size())
        throw std::logic_error("ReflectingBoundary: Expect all angles in angle set to be all in or "
                               "all out.\n");

      bool is_outgoing = (inout_counter > 0);
      if (not is_outgoing)
        continue;
      for (const auto& angle : angleset->GetAngleIndices())
      {
        map_dirnum[angle] = internal_angle_idx;
        map_dirnum[reflected_anglenum[angle]] = internal_angle_idx;
        ++internal_angle_idx;
      }
    }

    auto& counter = bank_[groupset.id].counter;
    offset_[groupset.id] = counter;
    node_stride = internal_angle_idx;
    old_stride = facenode_to_index_.size() * node_stride;
    const std::uint64_t time_stride = opposing_reflected_ ? 2 * old_stride : old_stride;
    slope_stride = time_stride;
    const std::uint64_t total_stride =
      delayed_angular_slope_enabled_ ? 2 * time_stride : time_stride;
    counter += total_stride;
    bank_.ExtendBoundaryFlux(groupset.id, total_stride * groupset.GetNumGroups());
  }
}

void
ReflectingBoundary::GetFollowingAngleSets(int groupset_id,
                                          std::set<AngleSet*>& following_angle_sets,
                                          const AngleAggregation& angle_agg,
                                          const AngleSet& angleset)
{
  if (opposing_reflected_)
    return;

  const auto& omegas = angle_agg.GetQuadrature()->GetOmegas();
  for (const auto& angle_idx : angleset.GetAngleIndices())
  {
    // Incoming and tangent directions do not feed the reflected angle set. A tangent direction
    // reflects onto itself, and treating it as outgoing would make its angle set depend on itself.
    if (omegas[angle_idx].Dot(normal_) <= FACE_ORIENTATION_TOLERANCE)
      continue;
    auto reflected_angle_num = extra_data_[groupset_id].reflected_anglenum[angle_idx];
    following_angle_sets.insert(angle_agg.GetAngleSetForAngleIndex(reflected_angle_num));
  }
}

void
ReflectingBoundary::SetOpposingReflected(
  std::uint64_t boundary_id,
  const std::map<std::uint64_t, std::shared_ptr<SweepBoundary>>& boundaries)
{
  // In 1D spherical geometry the inward directions must be swept before the outward ones. A
  // reflecting outer surface feeds outward flux back into the inward directions, so it is always
  // treated as delayed (lagged by one sweep) to keep the sweep acyclic.
  if (coord_type_ == CoordinateSystemType::SPHERICAL and normal_.z > 0.5)
  {
    opposing_reflected_ = true;
    return;
  }

  for (const auto& [otherbid, otherbndry] : boundaries)
  {
    if (boundary_id == otherbid)
      continue;

    const Vector3* other_normal = otherbndry->GetNormalForReflection();
    if (other_normal == nullptr)
      continue;

    if (normal_.Dot(*other_normal) < (0.0 - epsilon_))
    {
      if (boundary_id < otherbid)
      {
        opposing_reflected_ = true;
        break;
      }
    }
  }
}

void
ReflectingBoundary::ZeroOpposingDelayedAngularFluxOld(int groupset_id)
{
  TransformGroupset<true>(groupset_id, [](auto flux) { std::fill(flux.begin(), flux.end(), 0.0); });
  ForEachDelayedAngularSlope<true>(groupset_id, [](double& val) { val = 0.0; });
}

std::size_t
ReflectingBoundary::GetAngularFluxFieldSize(int groupset_id) const
{
  const auto index = static_cast<std::size_t>(groupset_id);
  if (groupset_id < 0 or index >= std::min(extra_data_.size(), bank_.GetSize()))
    throw std::out_of_range("Reflecting boundary angular flux has no groupset " +
                            std::to_string(groupset_id) + ".");
  return extra_data_[groupset_id].old_stride * bank_[groupset_id].groupset_size;
}

size_t
ReflectingBoundary::CountDelayedAngularDOFsNew(int groupset_id) const
{
  if (not opposing_reflected_)
    return 0;
  const auto field_size = GetAngularFluxFieldSize(groupset_id);
  return delayed_angular_slope_enabled_ ? 2 * field_size : field_size;
}

size_t
ReflectingBoundary::CountDelayedAngularDOFsOld(int groupset_id) const
{
  return CountDelayedAngularDOFsNew(groupset_id);
}

std::vector<std::uint64_t>
ReflectingBoundary::GetDelayedAngularSlots(int groupset_id) const
{
  if (not opposing_reflected_)
    return {};
  return extra_data_[groupset_id].map_dirnum;
}

void
ReflectingBoundary::AppendNewDelayedAngularDOFsToVector(int groupset_id,
                                                        std::vector<double>& output) const
{
  AppendDelayedAngularFields(groupset_id, false, [&output](double val) { output.push_back(val); });
}

void
ReflectingBoundary::AppendOldDelayedAngularDOFsToVector(int groupset_id,
                                                        std::vector<double>& output) const
{
  AppendDelayedAngularFields(groupset_id, true, [&output](double val) { output.push_back(val); });
}

void
ReflectingBoundary::AppendNewDelayedAngularDOFsToArray(int groupset_id,
                                                       int64_t& index,
                                                       double* buffer) const
{
  AppendDelayedAngularFields(
    groupset_id, false, [&index, buffer](double val) { buffer[++index] = val; });
}

void
ReflectingBoundary::AppendOldDelayedAngularDOFsToArray(int groupset_id,
                                                       int64_t& index,
                                                       double* buffer) const
{
  AppendDelayedAngularFields(
    groupset_id, true, [&index, buffer](double val) { buffer[++index] = val; });
}

void
ReflectingBoundary::SetNewDelayedAngularDOFsFromArray(int groupset_id,
                                                      int64_t& index,
                                                      const double* buffer)
{
  ForEachDelayedAngularFlux<false>(groupset_id,
                                   [&index, buffer](double& psi) { psi = buffer[++index]; });
  ForEachDelayedAngularSlope<false>(groupset_id,
                                    [&index, buffer](double& slope) { slope = buffer[++index]; });
}

void
ReflectingBoundary::SetOldDelayedAngularDOFsFromArray(int groupset_id,
                                                      int64_t& index,
                                                      const double* buffer)
{
  ForEachDelayedAngularFlux<true>(groupset_id,
                                  [&index, buffer](double& psi) { psi = buffer[++index]; });
  ForEachDelayedAngularSlope<true>(groupset_id,
                                   [&index, buffer](double& slope) { slope = buffer[++index]; });
}

void
ReflectingBoundary::SetNewDelayedAngularDOFsFromVector(int groupset_id,
                                                       const std::vector<double>& values,
                                                       size_t& index)
{
  ForEachDelayedAngularFlux<false>(groupset_id,
                                   [&values, &index](double& psi) { psi = values[index++]; });
  ForEachDelayedAngularSlope<false>(groupset_id,
                                    [&values, &index](double& slope) { slope = values[index++]; });
}

void
ReflectingBoundary::SetOldDelayedAngularDOFsFromVector(int groupset_id,
                                                       const std::vector<double>& values,
                                                       size_t& index)
{
  ForEachDelayedAngularFlux<true>(groupset_id,
                                  [&values, &index](double& psi) { psi = values[index++]; });
  ForEachDelayedAngularSlope<true>(groupset_id,
                                   [&values, &index](double& slope) { slope = values[index++]; });
}

void
ReflectingBoundary::CopyDelayedAngularFluxOldToNew(int groupset_id)
{
  if (not opposing_reflected_)
    return;
  const auto& extra_data = extra_data_[groupset_id];
  const auto field_size = extra_data.old_stride * bank_[groupset_id].groupset_size;
  double* flux = GetBoundaryFlux(groupset_id);
  const double* flux_old = flux + field_size;
  std::copy_n(flux_old, field_size, flux);
  if (delayed_angular_slope_enabled_)
  {
    double* slope = GetBoundaryFlux(groupset_id, extra_data.slope_stride);
    const double* slope_old = slope + field_size;
    std::copy_n(slope_old, field_size, slope);
  }
}

void
ReflectingBoundary::CopyDelayedAngularFluxNewToOld(int groupset_id)
{
  if (not opposing_reflected_)
    return;
  const auto& extra_data = extra_data_[groupset_id];
  const auto field_size = extra_data.old_stride * bank_[groupset_id].groupset_size;
  double* flux = GetBoundaryFlux(groupset_id);
  double* flux_old = flux + field_size;
  std::copy_n(flux, field_size, flux_old);
  if (delayed_angular_slope_enabled_)
  {
    double* slope = GetBoundaryFlux(groupset_id, extra_data.slope_stride);
    double* slope_old = slope + field_size;
    std::copy_n(slope, field_size, slope_old);
  }
}

void
ReflectingBoundary::CorrectNewDelayedAngularFlux(int groupset_id,
                                                 const DelayedFluxCorrection& correction)
{
  if (opposing_reflected_)
    AddToNewDelayedValues(groupset_id, correction, 0);
}

void
ReflectingBoundary::AddToNewDelayedAngularSlope(int groupset_id,
                                                const DelayedFluxCorrection& correction)
{
  if (opposing_reflected_ and delayed_angular_slope_enabled_)
    AddToNewDelayedValues(groupset_id, correction, extra_data_[groupset_id].slope_stride);
}

void
ReflectingBoundary::TallyDelayedIncomingCurrent(int groupset_id,
                                                const AngularQuadrature& quadrature,
                                                const bool subtract_old,
                                                const DelayedCurrentTally& tally) const
{
  if (not opposing_reflected_)
    return;

  const auto groupset_size = bank_[groupset_id].groupset_size;
  const auto incoming = GetIncomingSlots(groupset_id, quadrature);
  for (const auto& [face_node, facenode_idx] : facenode_to_index_)
    for (unsigned int g = 0; g < groupset_size; ++g)
      tally(static_cast<std::uint32_t>(face_node.GetCellIndex()),
            face_node.GetFaceIndex(),
            face_node.GetFaceNodeIndex(),
            g,
            ComputeDelayedCurrent(groupset_id, incoming, facenode_idx, g, subtract_old));
}

void
ReflectingBoundary::AddCurrentToNewDelayedAngularFlux(int groupset_id,
                                                      const AngularQuadrature& quadrature,
                                                      const bool subtract_old)
{
  if (not opposing_reflected_)
    return;

  const auto node_stride = extra_data_[groupset_id].node_stride;
  const auto groupset_size = bank_[groupset_id].groupset_size;
  double* psi_new = GetBoundaryFlux(groupset_id);
  const auto incoming = GetIncomingSlots(groupset_id, quadrature);
  for (const auto& [face_node, facenode_idx] : facenode_to_index_)
    for (unsigned int g = 0; g < groupset_size; ++g)
    {
      const double current =
        ComputeDelayedCurrent(groupset_id, incoming, facenode_idx, g, subtract_old);
      if (current == 0.0)
        continue;
      for (const auto& direction : incoming)
        psi_new[(facenode_idx * node_stride + direction.slot) * groupset_size + g] -=
          1.5 * direction.mu * current;
    }
}

std::vector<ReflectingBoundary::IncomingSlot>
ReflectingBoundary::GetIncomingSlots(int groupset_id, const AngularQuadrature& quadrature) const
{
  const auto& extra_data = extra_data_[groupset_id];
  const auto& omegas = quadrature.GetOmegas();
  const auto& weights = quadrature.GetWeights();
  std::vector<IncomingSlot> incoming;
  for (std::uint32_t n = 0; n < omegas.size(); ++n)
  {
    const double mu = omegas[n].Dot(normal_);
    if (mu >= 0.0)
      continue;
    const auto slot = extra_data.map_dirnum[n];
    OpenSnLogicalErrorIf(slot >= extra_data.node_stride,
                         "ReflectingBoundary: incoming direction " + std::to_string(n) +
                           " has no delayed angular flux slot.");
    incoming.push_back({slot, -mu, weights[n]});
  }
  return incoming;
}

double
ReflectingBoundary::ComputeDelayedCurrent(int groupset_id,
                                          const std::vector<IncomingSlot>& incoming,
                                          const std::uint64_t facenode_idx,
                                          const unsigned int group_idx,
                                          const bool subtract_old) const
{
  const auto& extra_data = extra_data_[groupset_id];
  const auto groupset_size = bank_[groupset_id].groupset_size;
  const double* psi_new = GetBoundaryFlux(groupset_id);
  const double* psi_old = GetBoundaryFlux(groupset_id, extra_data.old_stride);
  double current = 0.0;
  for (const auto& direction : incoming)
  {
    const auto idx =
      (facenode_idx * extra_data.node_stride + direction.slot) * groupset_size + group_idx;
    current +=
      direction.mu * direction.weight * (subtract_old ? psi_new[idx] - psi_old[idx] : psi_new[idx]);
  }
  return current;
}

void
ReflectingBoundary::AddToNewDelayedValues(int groupset_id,
                                          const DelayedFluxCorrection& correction,
                                          const std::uint64_t offset)
{
  const auto& extra_data = extra_data_[groupset_id];
  const auto node_stride = extra_data.node_stride;
  const auto groupset_size = bank_[groupset_id].groupset_size;
  double* flux = GetBoundaryFlux(groupset_id, offset);
  for (const auto& [face_node, facenode_idx] : facenode_to_index_)
  {
    const auto cell_local_id = static_cast<std::uint32_t>(face_node.GetCellIndex());
    const auto face = face_node.GetFaceIndex();
    const auto fnode = face_node.GetFaceNodeIndex();
    for (unsigned int g = 0; g < groupset_size; ++g)
    {
      const double delta = correction(cell_local_id, face, fnode, g);
      if (delta == 0.0)
        continue;
      for (std::uint64_t a = 0; a < node_stride; ++a)
        flux[(facenode_idx * node_stride + a) * groupset_size + g] += delta;
    }
  }
}

double*
ReflectingBoundary::PsiIncoming(std::uint32_t cell_local_id,
                                unsigned int face_num,
                                unsigned int fi,
                                unsigned int angle_num,
                                int groupset_id,
                                unsigned int group_idx)
{
  FaceNode fn(cell_local_id, face_num, fi);
  std::uint64_t facenode_idx = facenode_to_index_.at(fn);
  auto& extra_data = extra_data_[groupset_id];
  const auto& node_stride = extra_data.node_stride;
  const auto& old_stride = extra_data.old_stride;
  std::uint64_t node_angle_offset = facenode_idx * node_stride + extra_data.map_dirnum[angle_num];
  if (opposing_reflected_)
    node_angle_offset += old_stride;
  return GetBoundaryFlux(groupset_id, node_angle_offset) + group_idx;
}

double*
ReflectingBoundary::PsiIncomingE(std::uint32_t cell_local_id,
                                 unsigned int face_num,
                                 unsigned int fi,
                                 unsigned int angle_num,
                                 int groupset_id,
                                 unsigned int group_num)
{
  if (not delayed_angular_slope_enabled_)
    return ZeroFlux(groupset_id, group_num);
  FaceNode fn(cell_local_id, face_num, fi);
  std::uint64_t facenode_idx = facenode_to_index_.at(fn);
  auto& extra_data = extra_data_[groupset_id];
  const auto& node_stride = extra_data.node_stride;
  const auto& old_stride = extra_data.old_stride;
  std::uint64_t node_angle_offset =
    extra_data.slope_stride + facenode_idx * node_stride + extra_data.map_dirnum[angle_num];
  if (opposing_reflected_)
    node_angle_offset += old_stride;
  return GetBoundaryFlux(groupset_id, node_angle_offset) + group_num;
}

double*
ReflectingBoundary::PsiOutgoing(uint64_t cell_local_id,
                                unsigned int face_num,
                                unsigned int fi,
                                unsigned int angle_num,
                                int groupset_id)
{
  FaceNode fn(cell_local_id, face_num, fi);
  std::uint64_t facenode_idx = facenode_to_index_.at(fn);
  auto& extra_data = extra_data_[groupset_id];
  const auto& node_stride = extra_data.node_stride;
  std::uint64_t node_angle_offset = facenode_idx * node_stride + extra_data.map_dirnum[angle_num];
  return GetBoundaryFlux(groupset_id, node_angle_offset);
}

double*
ReflectingBoundary::PsiOutgoingE(uint64_t cell_local_id,
                                 unsigned int face_num,
                                 unsigned int fi,
                                 unsigned int angle_num,
                                 int groupset_id)
{
  if (not delayed_angular_slope_enabled_)
    return ZeroFlux(groupset_id, 0);
  FaceNode fn(cell_local_id, face_num, fi);
  std::uint64_t facenode_idx = facenode_to_index_.at(fn);
  auto& extra_data = extra_data_[groupset_id];
  const auto& node_stride = extra_data.node_stride;
  std::uint64_t node_angle_offset =
    extra_data.slope_stride + facenode_idx * node_stride + extra_data.map_dirnum[angle_num];
  return GetBoundaryFlux(groupset_id, node_angle_offset);
}

std::uint64_t
ReflectingBoundary::GetOffsetToAngleset(const FaceNode& face_node,
                                        AngleSet& anglset,
                                        bool is_outgoing)
{
  std::uint64_t facenode_idx = facenode_to_index_.at(face_node);
  int groupset_id = anglset.GetGroupsetID();
  auto& extra_data = extra_data_[groupset_id];
  const auto& node_stride = extra_data.node_stride;
  const auto& old_stride = extra_data.old_stride;
  std::uint64_t node_angle_offset =
    facenode_idx * node_stride + extra_data.map_dirnum[anglset.GetAngleIndices()[0]];
  if (not is_outgoing and opposing_reflected_)
    node_angle_offset += old_stride;
  return (offset_[groupset_id] + node_angle_offset) * bank_[groupset_id].groupset_size;
}

} // namespace opensn
