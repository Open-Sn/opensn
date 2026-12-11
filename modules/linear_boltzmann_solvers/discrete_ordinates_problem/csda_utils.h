// SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#pragma once

#include "framework/materials/multi_group_xs/multi_group_xs.h"
#include "modules/linear_boltzmann_solvers/lbs_problem/lbs_structs.h"
#include <algorithm>
#include <cstddef>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace opensn
{

/**
 * Returns contiguous ranges of groups whose stopping power is nonzero in at least one material,
 * as half-open [begin, end) ranges ordered from high to low energy.
 */
inline std::vector<std::pair<unsigned int, unsigned int>>
FindCSDAProblemChargedGroupRanges(const BlockID2XSMap& xs_map, const unsigned int num_groups)
{
  std::vector<bool> active(num_groups, false);
  for (const auto& [_, xs] : xs_map)
    for (const auto& [begin, end] : xs->GetStoppingPowerGroupRanges())
      for (auto g = begin; g < std::min(end, num_groups); ++g)
        active[g] = true;

  std::vector<std::pair<unsigned int, unsigned int>> ranges;
  unsigned int g = 0;
  while (g < active.size())
  {
    while (g < active.size() and not active[g])
      ++g;
    if (g >= active.size())
      break;

    const unsigned int begin = g;
    while (g < active.size() and active[g])
      ++g;
    ranges.emplace_back(begin, g);
  }
  return ranges;
}

/// Returns +1 for electrons and -1 for positrons. Other species are invalid here.
inline double
CSDAChargeSign(const std::vector<ParticleType>& particle_types, const unsigned int g)
{
  if (g >= particle_types.size() or particle_types[g] == ParticleType::UNKNOWN)
    throw std::invalid_argument("CSDA charged-particle species is unknown for group " +
                                std::to_string(g) +
                                "; supply particle_order when loading the CEPXS library.");
  if (particle_types[g] == ParticleType::ELECTRON)
    return 1.0;
  if (particle_types[g] == ParticleType::POSITRON)
    return -1.0;
  throw std::invalid_argument("CSDA stopping power is assigned to a photon group.");
}

} // namespace opensn
