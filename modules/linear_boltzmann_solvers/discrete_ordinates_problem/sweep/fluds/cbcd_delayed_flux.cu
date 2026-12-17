// SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep/fluds/cbcd_delayed_flux.h"
#include "framework/utils/error.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep/angle_set/cbcd_angle_set.h"
#include "framework/math/quadratures/angular/angular_quadrature.h"
#include "framework/mesh/mesh/mesh.h"
#include <algorithm>
#include <limits>
#include <stdexcept>

namespace opensn
{

CBCD_DelayedFlux::CBCD_DelayedFlux(const std::vector<CBCD_FLUDS*>& fluds,
                                   const std::vector<CBCD_AngleSet*>& angle_sets)
  : fluds_(fluds), angle_sets_(angle_sets)
{
  OpenSnInvalidArgumentIf(fluds_.size() != angle_sets_.size(),
                          "Device CBC: the lagged FLUDS and angle set counts differ.");

  const auto AddCount = [&](std::size_t amount)
  {
    if (amount > std::numeric_limits<std::size_t>::max() / sizeof(double) - count_)
      throw std::length_error("Device CBC: the lagged tail exceeds the allocation limit.");
    count_ += amount;
  };
  for (const auto* flud : fluds_)
    AddCount(flud->GetLaggedLocalValueCount());
  for (const auto* flud : fluds_)
    AddCount(flud->GetCommonData().GetLaggedReceiveNodeCount() * flud->GetStrideSize());
}

bool
CBCD_DelayedFlux::HasAngleSetValues(std::size_t angle_set) const
{
  const auto& layout = fluds_[angle_set]->GetCommonData().GetLaggedLayout();
  return layout.local_nodes != 0 or not layout.sources.empty();
}

template <class Fn>
void
CBCD_DelayedFlux::VisitBanks(FluxVersion version, const Fn& fn) const
{
  std::size_t offset = 0;
  for (const auto* flud : fluds_)
    if (const auto size = flud->GetLaggedLocalValueCount(); size != 0)
    {
      fn(flud->GetLaggedLocalFlux(version == FluxVersion::OLD), offset, size);
      offset += size;
    }
  for (const auto* flud : fluds_)
  {
    const auto& sources = flud->GetCommonData().GetLaggedLayout().sources;
    for (std::size_t p = 0; p < sources.size(); ++p)
    {
      const auto size = sources[p].nodes * flud->GetStrideSize();
      fn(flud->GetLaggedRemoteReceiveValues(version, p), offset, size);
      offset += size;
    }
  }
}

template <class Fn>
void
CBCD_DelayedFlux::VisitFaces(const Fn& fn) const
{
  std::size_t offset = 0;
  const auto VisitSets = [&](const auto& visit)
  {
    for (std::size_t a = 0; a < fluds_.size(); ++a)
    {
      const auto& flud = *fluds_[a];
      const auto& data = flud.GetCommonData();
      const auto& angles = angle_sets_[a]->GetAngleIndices();
      const auto groups = angle_sets_[a]->GetNumGroups();
      offset += visit(flud, data, angles, groups);
    }
  };
  VisitSets(
    [&](const auto& flud, const auto& data, const auto& angles, auto groups)
    {
      for (const auto& face : data.GetLaggedLayout().local)
      {
        const auto& nodes = data.GetFaceNodalMapping(face.cell, face.face).face_node_mapping_;
        for (unsigned int n = 0; n < face.nodes; ++n)
          fn(flud,
             angles,
             groups,
             face.cell,
             face.face,
             n,
             offset + (face.node_offset + nodes[n]) * flud.GetStrideSize());
      }
      return flud.GetLaggedLocalValueCount();
    });
  VisitSets(
    [&](const auto& flud, const auto& data, const auto& angles, auto groups)
    {
      const auto& peer_offsets = data.GetLaggedReceivePeerOffsets();
      for (const auto& face : data.GetLaggedLayout().incoming)
        for (unsigned int n = 0; n < face.nodes; ++n)
          fn(flud,
             angles,
             groups,
             face.cell,
             face.face,
             n,
             offset +
               (peer_offsets[face.peer_index] + face.node_offset + n) * flud.GetStrideSize());
      return data.GetLaggedReceiveNodeCount() * flud.GetStrideSize();
    });
}

void
CBCD_DelayedFlux::Clear(FluxVersion version)
{
  auto stream = crb::Stream::get_null_stream();
  VisitBanks(version,
             [&](double* data, std::size_t, std::size_t size)
             { crb::DeviceMemory<double>::zero_fill(data, size, stream); });
  stream.synchronize();
}

void
CBCD_DelayedFlux::Read(FluxVersion version, std::span<double> destination) const
{
  OpenSnInvalidArgumentIf(destination.size() < Count(),
                          "Device CBC: the lagged flux host destination is too short.");
  VisitBanks(version,
             [&](const double* data, std::size_t offset, std::size_t size)
             { crb::copy(destination.subspan(offset, size), data); });
}

void
CBCD_DelayedFlux::Write(FluxVersion version, std::span<const double> source)
{
  OpenSnInvalidArgumentIf(source.size() < Count(),
                          "Device CBC: the lagged flux host source is too short.");
  VisitBanks(version,
             [&](double* data, std::size_t offset, std::size_t size)
             { crb::copy(data, source.subspan(offset, size)); });
}

void
CBCD_DelayedFlux::ReadNewToDevice(double* destination) const
{
  auto stream = crb::Stream::get_null_stream();
  VisitBanks(FluxVersion::NEW,
             [&](const double* data, std::size_t offset, std::size_t size)
             { crb::copy(destination + offset, data, size, stream); });
  stream.synchronize();
}

void
CBCD_DelayedFlux::WriteOldFromDevice(const double* source)
{
  auto stream = crb::Stream::get_null_stream();
  VisitBanks(FluxVersion::OLD,
             [&](auto* data, std::size_t offset, std::size_t size)
             { crb::copy(data, source + offset, size, stream); });
  stream.synchronize();
}

void
CBCD_DelayedFlux::CopyVersion(FluxVersion destination)
{
  const bool to_old = destination == FluxVersion::OLD;
  auto stream = crb::Stream::get_null_stream();
  for (const auto* flud : fluds_)
  {
    if (const auto size = flud->GetLaggedLocalValueCount(); size != 0)
      crb::copy(
        flud->GetLaggedLocalFlux(to_old), flud->GetLaggedLocalFlux(not to_old), size, stream);
    const auto& sources = flud->GetCommonData().GetLaggedLayout().sources;
    for (std::size_t p = 0; p < sources.size(); ++p)
      crb::copy(flud->GetLaggedRemoteReceiveValues(to_old ? FluxVersion::OLD : FluxVersion::NEW, p),
                flud->GetLaggedRemoteReceiveValues(to_old ? FluxVersion::NEW : FluxVersion::OLD, p),
                sources[p].nodes * flud->GetStrideSize(),
                stream);
  }
  stream.synchronize();
}

void
CBCD_DelayedFlux::Correct(const FLUDS::DelayedFluxCorrection& correction)
{
  std::vector<double> values(Count());
  Read(FluxVersion::NEW, values);
  VisitFaces(
    [&](const CBCD_FLUDS&,
        const auto& angles,
        auto groups,
        auto cell,
        auto face,
        auto node,
        auto offset)
    {
      for (unsigned int g = 0; g < groups; ++g)
      {
        const auto value = correction(cell, face, node, g);
        for (std::size_t a = 0; a < angles.size(); ++a)
          values[offset + a * groups + g] += value;
      }
    });
  Write(FluxVersion::NEW, values);
}

void
CBCD_DelayedFlux::Tally(const AngularQuadrature& quadrature,
                        bool subtract_old,
                        const FLUDS::DelayedCurrentTally& tally) const
{
  tally_new_.resize(Count());
  Read(FluxVersion::NEW, tally_new_);
  if (subtract_old)
  {
    tally_old_.resize(Count());
    Read(FluxVersion::OLD, tally_old_);
  }

  VisitFaces(
    [&](const CBCD_FLUDS& flud,
        const auto& angles,
        auto groups,
        auto cell,
        auto face,
        auto node,
        auto offset)
    {
      const auto& normal = flud.GetSPDS().GetGrid()->GetLocalCell(cell).faces[face].normal;
      for (unsigned int g = 0; g < groups; ++g)
      {
        double current = 0.0;
        for (std::size_t a = 0; a < angles.size(); ++a)
        {
          const auto direction = angles[a];
          const auto i = offset + a * groups + g;
          const auto value = subtract_old ? tally_new_[i] - tally_old_[i] : tally_new_[i];
          current -=
            quadrature.GetWeights()[direction] * quadrature.GetOmega(direction).Dot(normal) * value;
        }
        tally(cell, face, node, g, current);
      }
    });
}

} // namespace opensn
