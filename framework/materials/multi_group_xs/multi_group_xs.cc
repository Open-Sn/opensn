// SPDX-FileCopyrightText: 2024 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#include "framework/materials/multi_group_xs/multi_group_xs.h"
#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <string>
#include <utility>

namespace opensn
{

namespace
{

/// Element-wise agreement of two bound arrays to the tolerance of EnergyGroupBoundsMatch.
bool
BoundsMatch(const std::vector<double>& a, const std::vector<double>& b)
{
  if (a.size() != b.size())
    return false;
  for (size_t i = 0; i < a.size(); ++i)
    if (not EnergyGroupBoundsMatch({a[i], 0.0}, {b[i], 0.0}))
      return false;
  return true;
}

} // namespace

bool
EnergyGroupBoundsMatch(const std::pair<double, double>& a, const std::pair<double, double>& b)
{
  constexpr double rtol = 1.0e-5;
  const auto close = [](const double x, const double y)
  { return std::abs(x - y) <= rtol * std::max(std::abs(x), std::abs(y)); };
  return close(a.first, b.first) and close(a.second, b.second);
}

bool
XSProperties::IsCoherentWith(const XSProperties& other) const
{
  return num_groups == other.num_groups and scattering_order == other.scattering_order and
         num_precursors == other.num_precursors and is_fissionable == other.is_fissionable and
         diffusion_initialized == other.diffusion_initialized and
         BoundsMatch(e_bounds, other.e_bounds) and
         BoundsMatch(e_upper_bounds, other.e_upper_bounds) and
         particle_types == other.particle_types and custom_xs_names == other.custom_xs_names;
}

bool
MultiGroupXS::HasCustomXS(const std::string& name) const
{
  const auto& names = properties_.custom_xs_names;
  return std::binary_search(names.begin(), names.end(), name);
}

XSSpan<double>
MultiGroupXS::GetCustomXS(const std::string& name) const
{
  const auto& names = properties_.custom_xs_names;
  const auto it = std::lower_bound(names.begin(), names.end(), name);
  if (it == names.end() or *it != name)
    throw std::runtime_error("MultiGroupXS: Custom XS not found: " + name);
  return CustomXS(static_cast<size_t>(it - names.begin()));
}

std::vector<double>
MultiGroupXS::GetDeltaE() const
{
  if (properties_.e_bounds.size() != properties_.num_groups + 1)
    throw std::runtime_error("MultiGroupXS: energy bounds not initialized for delta_e");

  std::vector<double> delta_e;
  delta_e.reserve(properties_.num_groups);
  for (size_t g = 0; g < properties_.num_groups; ++g)
  {
    const auto [upper, lower] = GetEnergyGroupBounds(g);
    const double de = upper - lower;
    delta_e.push_back(std::abs(de));
  }
  return delta_e;
}

std::pair<double, double>
MultiGroupXS::GetEnergyGroupBounds(const unsigned int g) const
{
  if (not HasEnergyGroupBounds() or g >= properties_.num_groups)
    throw std::out_of_range("MultiGroupXS: energy group bounds are unavailable or group index is "
                            "out of range");

  const auto& e_bounds = properties_.e_bounds;
  const auto& e_upper_bounds = properties_.e_upper_bounds;
  return {e_upper_bounds.empty() ? e_bounds.at(g) : e_upper_bounds.at(g),
          e_bounds.at(static_cast<size_t>(g) + 1)};
}

std::vector<std::pair<unsigned int, unsigned int>>
MultiGroupXS::GetStoppingPowerGroupRanges() const
{
  std::vector<std::pair<unsigned int, unsigned int>> ranges;
  const auto stopping_power = GetStoppingPower();

  unsigned int g = 0;
  while (g < stopping_power.size())
  {
    while (g < stopping_power.size() and std::abs(stopping_power[g]) <= STOPPING_POWER_TOLERANCE)
      ++g;
    if (g >= stopping_power.size())
      break;

    const unsigned int g_begin = g;
    while (g < stopping_power.size() and std::abs(stopping_power[g]) > STOPPING_POWER_TOLERANCE)
      ++g;
    ranges.emplace_back(g_begin, g);
  }

  return ranges;
}

EnergyGroupStructure
MultiGroupXS::ResolveEnergyGroupStructure(
  const std::map<unsigned int, std::shared_ptr<MultiGroupXS>>& xs_map,
  const unsigned int num_groups)
{
  std::vector<std::pair<double, double>> bounds;
  for (const auto& [block_id, xs] : xs_map)
  {
    const auto context = "Material block " + std::to_string(block_id);
    if (xs->GetNumGroups() != num_groups)
      throw std::invalid_argument(context + ": cross sections are incompatible with the configured "
                                            "number of groups.");
    if (not xs->HasEnergyGroupBounds())
      continue;

    const bool first = bounds.empty();
    for (unsigned int g = 0; g < num_groups; ++g)
    {
      const auto group_bounds = xs->GetEnergyGroupBounds(g);
      const auto [upper, lower] = group_bounds;
      if (not std::isfinite(upper) or not std::isfinite(lower) or lower < 0.0 or upper <= lower)
        throw std::invalid_argument(context + ": invalid energy bounds for group " +
                                    std::to_string(g) + ".");
      if (first)
        bounds.push_back(group_bounds);
      else if (not EnergyGroupBoundsMatch(group_bounds, bounds[g]))
        throw std::invalid_argument(context +
                                    ": all supplied energy group structures must match; "
                                    "conflicting bounds for group " +
                                    std::to_string(g) + ".");
    }
  }
  if (bounds.empty())
    throw std::invalid_argument(
      "At least one material must provide a complete energy group structure.");

  EnergyGroupStructure structure;
  structure.centers.reserve(num_groups);
  structure.widths.reserve(num_groups);
  for (const auto& [upper, lower] : bounds)
  {
    structure.centers.push_back(0.5 * upper + 0.5 * lower);
    structure.widths.push_back(upper - lower);
  }
  return structure;
}

std::vector<double>
MultiGroupXS::ComputeCollisionEnergyLossCoefficients(const EnergyGroupStructure& energy) const
{
  const auto num_groups = properties_.num_groups;
  const auto sigma_t = GetSigmaTotal();
  if (sigma_t.size() != num_groups or energy.centers.size() != num_groups)
    throw std::invalid_argument(
      "Collision energy-loss coefficients require one total cross section and energy-group "
      "center per group.");

  std::vector<double> coefficients(num_groups, 0.0);
  for (unsigned int g = 0; g < num_groups; ++g)
    coefficients[g] = energy.centers[g] * sigma_t[g];

  // The forward transfer matrix gives the energy loss, whatever mode this object is in.
  const auto transfer_matrices = GetTransferMatrices(false);
  if (not transfer_matrices.empty())
  {
    const auto S0 = transfer_matrices.front();
    for (unsigned int g_to = 0; g_to < num_groups; ++g_to)
      for (const auto& [_, g_from, sigma_s] : S0.Row(g_to))
        coefficients.at(g_from) -= energy.centers[g_to] * sigma_s;
  }

  return coefficients;
}

XSSpan<double>
MultiGroupXS::GetByName(const std::string& xs_name) const
{
  if (xs_name == "sigma_t")
    return GetSigmaTotal();
  if (xs_name == "sigma_a")
    return GetSigmaAbsorption();
  if (xs_name == "energy_deposition")
    return GetEnergyDeposition();
  if (xs_name == "stopping_power")
    return GetStoppingPower();
  if (xs_name == "sigma_f")
    return GetSigmaFission();
  if (xs_name == "nu_sigma_f")
    return GetNuSigmaF();
  if (xs_name == "chi")
    return GetChi();
  if (xs_name == "inv_velocity")
    return GetInverseVelocity();
  if (HasCustomXS(xs_name))
    return GetCustomXS(xs_name);

  throw std::logic_error("Unknown 1D cross section \"" + xs_name +
                         "\" requested for field function generation.");
}

} // namespace opensn
