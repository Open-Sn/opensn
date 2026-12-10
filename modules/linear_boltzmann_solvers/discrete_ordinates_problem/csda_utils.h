// SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#pragma once

#include "framework/materials/multi_group_xs/multi_group_xs.h"
#include "modules/linear_boltzmann_solvers/lbs_problem/lbs_structs.h"
#include "framework/utils/error.h"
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

/**
 * Resolves particle species supplied by the problem's material cross sections.
 * Unknown entries do not override known species, but conflicting known species are rejected.
 */
inline std::vector<ParticleType>
ResolveCSDAProblemParticleTypes(const BlockID2XSMap& xs_map, const unsigned int num_groups)
{
  std::vector<ParticleType> resolved(num_groups, ParticleType::UNKNOWN);
  for (const auto& [_, xs] : xs_map)
  {
    const auto& types = xs->GetParticleTypes();
    if (types.empty())
      continue;
    OpenSnInvalidArgumentIf(types.size() != num_groups,
                            "CSDA: The particle types of a material cover " +
                              std::to_string(types.size()) + " groups, but the problem has " +
                              std::to_string(num_groups) + ".");

    for (unsigned int g = 0; g < num_groups; ++g)
    {
      if (types[g] == ParticleType::UNKNOWN)
        continue;
      OpenSnInvalidArgumentIf(resolved[g] != ParticleType::UNKNOWN and resolved[g] != types[g],
                              "CSDA: Materials assign conflicting particle species to group " +
                                std::to_string(g) + ".");
      resolved[g] = types[g];
    }
  }
  return resolved;
}

/// Returns +1 for electrons and -1 for positrons. Other species are invalid here.
inline double
CSDAChargeSign(const std::vector<ParticleType>& particle_types, const unsigned int g)
{
  OpenSnInvalidArgumentIf(g >= particle_types.size() or particle_types[g] == ParticleType::UNKNOWN,
                          "CSDA: The charged-particle species of group " + std::to_string(g) +
                            " is unknown. Supply particle_order when loading the CEPXS library.");
  if (particle_types[g] == ParticleType::ELECTRON)
    return 1.0;
  if (particle_types[g] == ParticleType::POSITRON)
    return -1.0;
  OpenSnInvalidArgument("CSDA: Stopping power is assigned to photon group " + std::to_string(g) +
                        ".");
}

} // namespace opensn
