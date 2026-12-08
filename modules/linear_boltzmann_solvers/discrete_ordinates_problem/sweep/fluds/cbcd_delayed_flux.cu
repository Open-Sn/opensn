// SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep/fluds/cbcd_delayed_flux.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep/angle_set/cbcd_angle_set.h"
#include "framework/math/quadratures/angular/angular_quadrature.h"
#include "framework/mesh/mesh/mesh.h"
#include <algorithm>
#include <limits>

namespace opensn
{

CBCD_DelayedFlux::CBCD_DelayedFlux(const std::vector<CBCD_FLUDS*>& fluds,
                                   const std::vector<CBCD_AngleSet*>& angle_sets)
  : fluds_(fluds), angle_sets_(angle_sets)
{
  const auto add_count = [&](std::size_t amount)
  {
    if (amount > std::numeric_limits<std::size_t>::max() / sizeof(double) - count_)
      throw std::length_error("Device CBC: the lagged tail exceeds the allocation limit.");
    count_ += amount;
  };
  for (const auto* flud : fluds_)
    add_count(flud->GetLaggedLocalValueCount());
  for (const auto* flud : fluds_)
    add_count(flud->GetCommonData().GetLaggedReceiveNodeCount() * flud->GetStrideSize());
}

bool
CBCD_DelayedFlux::HasAngleSetValues(std::size_t angle_set) const
{
  const auto& layout = fluds_[angle_set]->GetCommonData().GetLaggedLayout();
  return layout.local_nodes != 0 or not layout.sources.empty();
}

template <class Fn>
void
CBCD_DelayedFlux::VisitBanks(bool old, const Fn& fn) const
{
  std::size_t offset = 0;
  for (const auto* flud : fluds_)
    if (const auto size = flud->GetLaggedLocalValueCount(); size != 0)
    {
      fn(flud->GetLaggedLocalFlux(old), offset, size);
      offset += size;
    }
  for (const auto* flud : fluds_)
  {
    const auto& sources = flud->GetCommonData().GetLaggedLayout().sources;
    for (std::size_t p = 0; p < sources.size(); ++p)
    {
      const auto size = sources[p].nodes * flud->GetStrideSize();
      fn(flud->GetLaggedRemoteReceiveValues(old, p), offset, size);
      offset += size;
    }
  }
}

template <class Fn>
void
CBCD_DelayedFlux::VisitFaces(const Fn& fn) const
{
  std::size_t offset = 0;
  for (std::size_t a = 0; a < fluds_.size(); ++a)
  {
    const auto& flud = *fluds_[a];
    const auto& data = flud.GetCommonData();
    const auto& angles = angle_sets_[a]->GetAngleIndices();
    const auto groups = angle_sets_[a]->GetNumGroups();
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
    offset += flud.GetLaggedLocalValueCount();
  }
  for (std::size_t a = 0; a < fluds_.size(); ++a)
  {
    const auto& flud = *fluds_[a];
    const auto& data = flud.GetCommonData();
    const auto& angles = angle_sets_[a]->GetAngleIndices();
    const auto groups = angle_sets_[a]->GetNumGroups();
    const auto& peer_offsets = data.GetLaggedReceivePeerOffsets();
    for (const auto& face : data.GetLaggedLayout().incoming)
      for (unsigned int n = 0; n < face.nodes; ++n)
        fn(flud,
           angles,
           groups,
           face.cell,
           face.face,
           n,
           offset + (peer_offsets[face.peer_index] + face.node_offset + n) * flud.GetStrideSize());
    offset += data.GetLaggedReceiveNodeCount() * flud.GetStrideSize();
  }
}

void
CBCD_DelayedFlux::Clear(bool old)
{
  auto stream = crb::Stream::get_null_stream();
  VisitBanks(old,
             [&](double* data, std::size_t, std::size_t size)
             { crb::zero_device_memory(data, size * sizeof(double), stream); });
  stream.synchronize();
}

void
CBCD_DelayedFlux::Read(bool old, double* destination) const
{
  VisitBanks(old,
             [&](const double* data, std::size_t offset, std::size_t size)
             { crb::copy_d2h(destination + offset, data, size); });
}

void
CBCD_DelayedFlux::Write(bool old, const double* source)
{
  VisitBanks(old,
             [&](double* data, std::size_t offset, std::size_t size)
             { crb::copy_h2d(data, source + offset, size); });
}

void
CBCD_DelayedFlux::CopyVersion(bool to_old)
{
  auto stream = crb::Stream::get_null_stream();
  for (const auto* flud : fluds_)
  {
    if (const auto size = flud->GetLaggedLocalValueCount(); size != 0)
      crb::copy_d2d(
        flud->GetLaggedLocalFlux(to_old), flud->GetLaggedLocalFlux(not to_old), size, stream);
    const auto& sources = flud->GetCommonData().GetLaggedLayout().sources;
    for (std::size_t p = 0; p < sources.size(); ++p)
      crb::copy_d2d(flud->GetLaggedRemoteReceiveValues(to_old, p),
                    flud->GetLaggedRemoteReceiveValues(not to_old, p),
                    sources[p].nodes * flud->GetStrideSize(),
                    stream);
  }
  stream.synchronize();
}

void
CBCD_DelayedFlux::Correct(const FLUDS::DelayedFluxCorrection& correction)
{
  std::vector<double> values(Count());
  Read(false, values.data());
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
  Write(false, values.data());
}

void
CBCD_DelayedFlux::Tally(const AngularQuadrature& quadrature,
                        bool subtract_old,
                        const FLUDS::DelayedCurrentTally& tally) const
{
  std::vector<double> values(Count());
  Read(false, values.data());
  std::vector<double> old;
  if (subtract_old)
  {
    old.resize(Count());
    Read(true, old.data());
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
          const auto value = subtract_old ? values[i] - old[i] : values[i];
          current -=
            quadrature.GetWeights()[direction] * quadrature.GetOmega(direction).Dot(normal) * value;
        }
        tally(cell, face, node, g, current);
      }
    });
}

} // namespace opensn
