// SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#pragma once

#include "framework/materials/multi_group_xs/multi_group_xs.h"
#include "modules/linear_boltzmann_solvers/lbs_problem/lbs_structs.h"
#include <algorithm>
#include <cstddef>
#include <map>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace opensn
{

/**
 * Returns contiguous ranges of groups whose stopping power is nonzero in at least one material,
 * as half-open [begin, end) ranges ordered from high to low energy within each species.
 */
inline std::vector<std::pair<unsigned int, unsigned int>>
FindCSDAProblemChargedGroupRanges(const BlockID2XSMap& xs_map, const unsigned int num_groups)
{
  std::vector<bool> active(num_groups, false);
  std::vector<ParticleType> species(num_groups, ParticleType::UNKNOWN);
  for (const auto& [_, xs] : xs_map)
  {
    const auto& types = xs->GetParticleTypes();
    for (const auto& [begin, end] : xs->GetStoppingPowerGroupRanges())
      for (auto g = begin; g < std::min(end, num_groups); ++g)
      {
        active[g] = true;
        if (g < types.size() and types[g] != ParticleType::UNKNOWN)
          species[g] = types[g];
      }
  }

  std::vector<std::pair<unsigned int, unsigned int>> ranges;
  unsigned int g = 0;
  while (g < active.size())
  {
    while (g < active.size() and not active[g])
      ++g;
    if (g >= active.size())
      break;

    const unsigned int begin = g;
    while (g < active.size() and active[g] and species[g] == species[begin])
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
    if (types.size() != num_groups)
      throw std::invalid_argument("CSDA particle metadata is incompatible with the configured "
                                  "number of groups.");

    for (unsigned int g = 0; g < num_groups; ++g)
    {
      if (types[g] == ParticleType::UNKNOWN)
        continue;
      if (resolved[g] != ParticleType::UNKNOWN and resolved[g] != types[g])
        throw std::invalid_argument("CSDA materials assign conflicting particle species to group " +
                                    std::to_string(g) + ".");
      resolved[g] = types[g];
    }
  }
  return resolved;
}

/// Electron rest energy in MeV: the energy of each photon of positron annihilation at rest.
inline constexpr double ELECTRON_REST_ENERGY_MEV = 0.51099895;

/**
 * Annihilation of the positrons that slow down through the cutoffs of a positron block. CEPXS-BFP
 * (MONTE-CARLO) libraries put the cutoff loss of the last group of each positron range in its
 * stopping power, so they carry no annihilation photons for it: each positron leaving that group
 * by continuous slowing down emits two photons, isotropically, into the photon group that contains
 * the electron rest energy. The cutoffs belong to each material, which can stop above the end of
 * the problem-wide block or have two disjoint ranges within it.
 */
struct CSDAAnnihilation
{
  /// Last group of the problem-wide positron block. It identifies the owning groupset.
  unsigned int positron_group = 0;
  /// Photon group containing ELECTRON_REST_ENERGY_MEV.
  unsigned int photon_group = 0;

  /// Terminal groups and their widths (MeV) in this block, keyed by material block ID.
  std::map<unsigned int, std::vector<std::pair<unsigned int, double>>> material_cutoffs;

  bool operator==(const CSDAAnnihilation&) const = default;
};

/**
 * Returns the annihilation coupling of every charged block whose last group is a positron group,
 * for which a photon group contains the electron rest energy. A problem without positrons, without
 * photons, or whose photon groups exclude 0.511 MeV gets none, as CEPXS does.
 */
inline std::vector<CSDAAnnihilation>
FindCSDAAnnihilations(const BlockID2XSMap& xs_map, const unsigned int num_groups)
{
  std::vector<CSDAAnnihilation> annihilations;
  const auto particle_types = ResolveCSDAProblemParticleTypes(xs_map, num_groups);
  const auto energy = MultiGroupXS::ResolveEnergyGroupStructure(xs_map, num_groups);
  for (const auto& [g_begin, g_end] : FindCSDAProblemChargedGroupRanges(xs_map, num_groups))
  {
    const unsigned int positron_group = g_end - 1;
    if (particle_types[positron_group] != ParticleType::POSITRON)
      continue;
    for (unsigned int g = 0; g < num_groups; ++g)
    {
      const double lower = energy.centers[g] - 0.5 * energy.widths[g];
      const double upper = energy.centers[g] + 0.5 * energy.widths[g];
      if (particle_types[g] == ParticleType::PHOTON and lower <= ELECTRON_REST_ENERGY_MEV and
          ELECTRON_REST_ENERGY_MEV < upper)
      {
        // Keep one nodal source per problem block. A material can stop earlier, or have two
        // disjoint positron ranges where another material slows down continuously.
        CSDAAnnihilation coupling{positron_group, g, {}};
        for (const auto& [block_id, xs] : xs_map)
        {
          auto& cutoffs = coupling.material_cutoffs[block_id];
          for (const auto& [begin, end] : xs->GetStoppingPowerGroupRanges())
            if (begin >= g_begin and end <= g_end)
              cutoffs.emplace_back(end - 1, energy.widths[end - 1]);
        }
        annihilations.push_back(std::move(coupling));
        break;
      }
    }
  }
  return annihilations;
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
