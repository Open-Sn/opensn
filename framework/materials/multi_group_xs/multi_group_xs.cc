// SPDX-FileCopyrightText: 2024 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#include "framework/materials/multi_group_xs/multi_group_xs.h"
#include "framework/runtime.h"
#include "framework/logging/log.h"
#include <algorithm>
#include <cmath>
#include <sstream>
#include <stdexcept>
#include <string>
#include <utility>

namespace opensn
{

std::string
ParticleTypeName(const ParticleType type)
{
  switch (type)
  {
    case ParticleType::NEUTRON:
      return "neutron";
    case ParticleType::PHOTON:
      return "photon";
    case ParticleType::ELECTRON:
      return "electron";
    case ParticleType::POSITRON:
      return "positron";
    case ParticleType::UNKNOWN:
      break;
  }
  return "unknown";
}

std::optional<ParticleType>
ParticleTypeFromName(const std::string& name)
{
  if (name == "neutron")
    return ParticleType::NEUTRON;
  if (name == "photon")
    return ParticleType::PHOTON;
  if (name == "electron")
    return ParticleType::ELECTRON;
  if (name == "positron")
    return ParticleType::POSITRON;
  return std::nullopt;
}

bool
MultiGroupXS::EnergyGroupBoundsMatch(const std::pair<double, double>& a,
                                     const std::pair<double, double>& b)
{
  constexpr double rtol = 1.0e-5;
  const auto close = [](const double x, const double y)
  { return std::abs(x - y) <= rtol * std::max(std::abs(x), std::abs(y)); };
  return close(a.first, b.first) and close(a.second, b.second);
}

MultiGroupXS
MultiGroupXS::CreateSimpleOneGroup(double sigma_t, double c, double velocity)
{
  OpenSnInvalidArgumentIf(
    not std::isfinite(sigma_t) or sigma_t < 0.0,
    "One-group total cross section (sigma_t) must be finite and non-negative.");
  OpenSnInvalidArgumentIf(not std::isfinite(c) or c < 0.0,
                          "One-group scattering ratio (c) must be finite and non-negative.");
  OpenSnInvalidArgumentIf(not std::isfinite(velocity), "One-group velocity must be finite.");

  MultiGroupXS mgxs;

  mgxs.num_groups_ = 1;
  mgxs.sigma_t_.resize(mgxs.num_groups_, sigma_t);
  mgxs.sigma_a_.resize(mgxs.num_groups_, sigma_t * (1.0 - c));
  mgxs.transfer_matrices_.emplace_back(mgxs.num_groups_, mgxs.num_groups_);
  auto& S = mgxs.transfer_matrices_.back();
  S.SetDiagonal(std::vector<double>(mgxs.num_groups_, sigma_t * c));

  if (velocity > 0.0)
    mgxs.inv_velocity_.assign(mgxs.num_groups_, 1.0 / velocity);

  mgxs.ComputeDiffusionParameters();

  return mgxs;
}

MultiGroupXS
MultiGroupXS::Combine(
  const std::vector<std::pair<std::shared_ptr<MultiGroupXS>, double>>& combinations)
{
  MultiGroupXS mgxs;

  // Pickup all xs and make sure they are valid
  std::vector<std::shared_ptr<MultiGroupXS>> xsecs;
  xsecs.reserve(combinations.size());

  unsigned int n_grps = 0;
  unsigned int n_precs = 0;
  double Nf_total = 0.0; // Total density of fissile materials

  // Loop over cross sections
  for (const auto& combo : combinations)
  {
    // Get the cross section
    auto xs = combo.first;
    OpenSnInvalidArgumentIf(not xs, "All cross sections being combined must be non-null.");
    OpenSnInvalidArgumentIf(not std::isfinite(combo.second),
                            "All cross-section density weights must be finite.");
    xsecs.push_back(xs);

    // Increment densities
    if (xs->IsFissionable())
    {
      mgxs.is_fissionable_ = true;
      Nf_total += combo.second;
    }

    // Define and check number of groups
    if (xsecs.size() == 1)
    {
      n_grps = xs->GetNumGroups();
      mgxs.num_groups_ = n_grps;
    }
    OpenSnLogicalErrorIf(xs->GetNumGroups() != n_grps,
                         "All cross sections being combined must have the same group structure.");

    // Inputs may omit energy bounds, but all supplied bounds must match per group.
    if (xs->HasEnergyGroupBounds())
    {
      if (not mgxs.HasEnergyGroupBounds())
      {
        mgxs.e_bounds_ = xs->e_bounds_;
        mgxs.e_upper_bounds_ = xs->e_upper_bounds_;
      }
      else
        for (unsigned int g = 0; g < n_grps; ++g)
          OpenSnLogicalErrorIf(
            not EnergyGroupBoundsMatch(xs->GetEnergyGroupBounds(g), mgxs.GetEnergyGroupBounds(g)),
            "All cross sections being combined must have the same group energy bounds.");
    }

    if (xs->particle_types_.size() == n_grps)
    {
      if (mgxs.particle_types_.empty())
        mgxs.particle_types_ = xs->particle_types_;
      else
        for (unsigned int g = 0; g < n_grps; ++g)
        {
          const auto input_type = xs->particle_types_[g];
          auto& combined_type = mgxs.particle_types_[g];
          OpenSnLogicalErrorIf(input_type != ParticleType::UNKNOWN and
                                 combined_type != ParticleType::UNKNOWN and
                                 input_type != combined_type,
                               "All cross sections being combined must have compatible particle "
                               "species.");
          if (combined_type == ParticleType::UNKNOWN)
            combined_type = input_type;
        }
    }

    // Increment number of precursors
    if (xs->IsFissionable())
      n_precs += xs->GetPrecursors().size();
  } // for cross section

  // Combined with typed inputs, an input without particle types must not transfer between groups
  // of different species: an absorption inferred without particle types subtracts such a transfer
  // as scattering, where the combined species make it a loss of the sending species. The rule
  // applies whether or not the absorption was given, which an input does not record. Unknown
  // entries form a species of their own.
  const auto is_unknown = [](const ParticleType type) { return type == ParticleType::UNKNOWN; };
  if (not std::all_of(mgxs.particle_types_.begin(), mgxs.particle_types_.end(), is_unknown))
    for (size_t x = 0; x < xsecs.size(); ++x)
    {
      const auto& types = xsecs[x]->particle_types_;
      if (types.size() == n_grps and not std::all_of(types.begin(), types.end(), is_unknown))
        continue;
      const auto& transfer_matrices = xsecs[x]->GetTransferMatrices(false);
      if (transfer_matrices.empty())
        continue;
      const auto& S0 = transfer_matrices.front();
      for (unsigned int g_to = 0; g_to < n_grps; ++g_to)
        for (const auto& [_, g_from, value] : S0.Row(g_to))
          OpenSnLogicalErrorIf(
            value != 0.0 and mgxs.particle_types_[g_from] != mgxs.particle_types_[g_to],
            "Cross section " + std::to_string(x) +
              " of the combination has no particle types but transfers from group " +
              std::to_string(g_from) + " to group " + std::to_string(g_to) + ", between " +
              ParticleTypeName(mgxs.particle_types_[g_from]) + " and " +
              ParticleTypeName(mgxs.particle_types_[g_to]) +
              " groups of the combined cross section; label it.");
    }

  // Check that the fissile and precursor densities are greater than
  // machine precision. If this condition is not met, the material is assumed
  // to be either not fissile, have zero precursors, or both.
  if (Nf_total < 1.0e-12)
  {
    mgxs.is_fissionable_ = false;
    n_precs = 0;
  }

  // Check to ensure that all fissionable cross sections contain either
  // prompt/delayed fission data or total fission data
  if (n_precs > 0)
    for (const auto& xs : xsecs)
      OpenSnLogicalErrorIf(xs->IsFissionable() and xs->GetPrecursors().empty(),
                           "If precursors are specified, all fissionable cross sections must "
                           "specify precursors.");

  // Initialize the data
  mgxs.scattering_order_ = 0;
  mgxs.num_precursors_ = n_precs;
  for (const auto& xs : xsecs)
    mgxs.scattering_order_ = std::max(mgxs.scattering_order_, xs->GetScatteringOrder());

  // Init mandatory cross sections
  mgxs.sigma_t_.assign(n_grps, 0.0);
  mgxs.sigma_a_.assign(n_grps, 0.0);
  std::map<std::string, std::vector<double>> combined_custom_xs;
  mgxs.energy_deposition_.assign(n_grps, 0.0);
  mgxs.stopping_power_.assign(n_grps, 0.0);
  bool has_energy_deposition = false;
  bool has_stopping_power = false;
  mgxs.custom_xs_.clear();

  // Init transfer matrices only if at least one exists. The forward data are combined, whatever
  // mode the inputs are in.
  if (std::any_of(xsecs.begin(),
                  xsecs.end(),
                  [](const std::shared_ptr<MultiGroupXS>& x)
                  { return not x->GetTransferMatrices(false).empty(); }))
    mgxs.transfer_matrices_.assign(mgxs.scattering_order_ + 1,
                                   SparseMatrix(mgxs.num_groups_, mgxs.num_groups_));

  // Init fission data
  if (mgxs.is_fissionable_)
  {
    mgxs.sigma_f_.assign(n_grps, 0.0);
    mgxs.chi_.assign(n_grps, 0.0);
    mgxs.nu_sigma_f_.assign(n_grps, 0.0);
    mgxs.production_matrix_.assign(mgxs.num_groups_, std::vector<double>(mgxs.num_groups_, 0.0));

    // Init prompt/delayed fission data
    if (n_precs > 0)
    {
      mgxs.nu_prompt_sigma_f_.assign(n_grps, 0.0);
      mgxs.nu_delayed_sigma_f_.assign(n_grps, 0.0);
      mgxs.precursors_.resize(n_precs);
    }
  }

  // Combine the data
  unsigned int precursor_count = 0;
  for (size_t x = 0; x < xsecs.size(); ++x)
  {
    const auto& xs = xsecs[x];
    const double density = combinations[x].second;

    // Fraction of fissile density
    const bool include_fission = mgxs.is_fissionable_ and xs->IsFissionable();
    const auto ff_i = include_fission ? density / Nf_total : 0.0;

    // Combine cross sections
    const auto& sig_t = xs->GetSigmaTotal();
    const auto& sig_a = xs->GetSigmaAbsorption();
    const auto& chi = xs->GetChi();
    const auto& sig_f = xs->GetSigmaFission();
    const auto& nu_sig_f = xs->GetNuSigmaF();
    const auto& nu_p_sig_f = xs->GetNuPromptSigmaF();
    const auto& nu_d_sig_f = xs->GetNuDelayedSigmaF();
    const auto& F = xs->GetProductionMatrix(false);
    const auto custom_xs_names = xs->GetCustomXSNames();

    // A production matrix need not admit a single spectrum. If any contributing
    // fissile component lacks chi, a partial sum is not a spectrum of the mixture.
    if (include_fission and density != 0.0 and chi.empty())
      mgxs.chi_.clear();

    // Here, raw cross sections are scaled by densities and spectra by
    // fractional densities. The latter is done to preserve a unit spectra.
    for (unsigned int g = 0; g < n_grps; ++g)
    {
      mgxs.sigma_t_[g] += density * sig_t[g];
      mgxs.sigma_a_[g] += density * sig_a[g];
      for (const auto& xs_name : custom_xs_names)
      {
        auto& combined_xs = combined_custom_xs[xs_name];
        if (combined_xs.empty())
          combined_xs.assign(n_grps, 0.0);
        combined_xs[g] += density * xs->GetCustomXS(xs_name)[g];
      }
      if (not xsecs[x]->GetEnergyDeposition().empty())
      {
        has_energy_deposition = true;
        mgxs.energy_deposition_[g] += density * xsecs[x]->GetEnergyDeposition()[g];
      }
      if (not xsecs[x]->GetStoppingPower().empty())
      {
        has_stopping_power = true;
        mgxs.stopping_power_[g] += density * xsecs[x]->GetStoppingPower()[g];
      }

      if (include_fission)
      {
        mgxs.sigma_f_[g] += density * sig_f[g];
        if (not mgxs.chi_.empty() and not chi.empty())
          mgxs.chi_[g] += ff_i * chi[g];
        mgxs.nu_sigma_f_[g] += density * nu_sig_f[g];
        for (unsigned int gp = 0; gp < mgxs.num_groups_; ++gp)
          mgxs.production_matrix_[g][gp] += density * F[g][gp];

        if (n_precs > 0)
        {
          mgxs.nu_prompt_sigma_f_[g] += density * nu_p_sig_f[g];
          mgxs.nu_delayed_sigma_f_[g] += density * nu_d_sig_f[g];
        }
      }
    } // for g

    // Combine precursor data
    // Here, all precursors across all materials are stored. The decay constants and delayed
    // spectrum are what they are, however, some special treatment must be given to the yields.
    // Because the yield dictates what fraction of delayed neutrons are produced from a
    // given family, the sum over all families must yield unity. To achieve this end, all
    // precursor yields must be scaled based on the fraction of the total density of materials
    // with precursors they make up.

    if (include_fission and not xs->GetPrecursors().empty())
    {
      const auto& precursors = xs->GetPrecursors();
      for (unsigned int j = 0; j < precursors.size(); ++j)
      {
        auto count = precursor_count + j;
        const auto& precursor = precursors[j];
        mgxs.precursors_[count].decay_constant = precursor.decay_constant;
        mgxs.precursors_[count].fractional_yield = precursor.fractional_yield * ff_i;
        mgxs.precursors_[count].emission_spectrum = precursor.emission_spectrum;
      } // for j

      precursor_count += precursors.size();
    }

    // Set inverse velocity data
    const auto& inverse_velocity = xs->GetInverseVelocity();
    if (x == 0)
      mgxs.inv_velocity_ = inverse_velocity;
    OpenSnLogicalErrorIf(
      inverse_velocity != mgxs.inv_velocity_,
      "All cross sections being combined must have the same group-wise velocities.");

    // Combine transfer matrices

    // This step is somewhat tricky. The cross sections aren't guaranteed
    // to have the same sparsity patterns and therefore simply adding them
    // together has to take the sparse matrix's protection mechanisms into
    // account.

    if (not xs->GetTransferMatrices(false).empty())
    {
      for (unsigned int m = 0; m < xs->GetScatteringOrder() + 1; ++m)
      {
        auto& Sm = mgxs.transfer_matrices_[m];
        const auto& Sm_other = xs->GetTransferMatrix(m, false);
        for (unsigned int g = 0; g < mgxs.num_groups_; ++g)
        {
          const auto& cols = Sm_other.rowI_indices[g];
          const auto& vals = Sm_other.rowI_values[g];
          for (size_t t = 0; t < cols.size(); ++t)
            Sm.InsertAdd(g, cols[t], density * vals[t]);
        }
      }
    }
  } // for cross sections

  // An input without particle types takes the species of the others, so its fission data must,
  // like those of a typed input, vanish outside the neutron groups of the combination.
  if (not std::all_of(mgxs.particle_types_.begin(), mgxs.particle_types_.end(), is_unknown))
  {
    try
    {
      mgxs.CheckFissionData(mgxs.particle_types_);
    }
    catch (const std::invalid_argument& err)
    {
      throw std::invalid_argument(std::string("Combined cross sections: ") + err.what() +
                                  " An input without particle types takes the species of the "
                                  "others.");
    }
  }

  mgxs.custom_xs_ = std::move(combined_custom_xs);
  if (not has_energy_deposition)
    mgxs.energy_deposition_.clear();
  if (not has_stopping_power)
    mgxs.stopping_power_.clear();
  mgxs.ComputeDiffusionParameters();

  return mgxs;
}

void
MultiGroupXS::Reset()
{
  num_groups_ = 0;
  scattering_order_ = 0;
  num_precursors_ = 0;
  is_fissionable_ = false;
  scaling_factor_ = 1.0;
  base_xs_initialized_ = false;

  sigma_t_.clear();
  sigma_a_.clear();
  energy_deposition_.clear();
  stopping_power_.clear();
  transfer_matrices_.clear();
  transposed_transfer_matrices_.clear();

  sigma_f_.clear();
  chi_.clear();
  nu_sigma_f_.clear();
  nu_prompt_sigma_f_.clear();
  nu_delayed_sigma_f_.clear();
  production_matrix_.clear();
  transposed_production_matrix_.clear();
  transposes_initialized_ = false;
  precursors_.clear();

  inv_velocity_.clear();
  e_bounds_.clear();
  e_upper_bounds_.clear();
  particle_types_.clear();

  // Diffusion quantities
  diffusion_initialized_ = false;
  sigma_tr_.clear();
  diffusion_coeff_.clear();
  sigma_r_.clear();
  sigma_s_gtog_.clear();
  custom_xs_.clear();

  base_sigma_t_.clear();
  base_sigma_a_.clear();
  base_energy_deposition_.clear();
  base_stopping_power_.clear();
  base_sigma_f_.clear();
  base_nu_sigma_f_.clear();
  base_nu_prompt_sigma_f_.clear();
  base_nu_delayed_sigma_f_.clear();
  base_production_matrix_.clear();
  base_transfer_matrices_.clear();
  base_custom_xs_.clear();
}

bool
MultiGroupXS::HasCustomXS(const std::string& name) const
{
  return custom_xs_.find(name) != custom_xs_.end();
}

const std::vector<double>&
MultiGroupXS::GetCustomXS(const std::string& name) const
{
  const auto it = custom_xs_.find(name);
  if (it == custom_xs_.end())
    throw std::runtime_error("MultiGroupXS: Custom XS not found: " + name);
  return it->second;
}

std::vector<std::string>
MultiGroupXS::GetCustomXSNames() const
{
  std::vector<std::string> names;
  names.reserve(custom_xs_.size());
  for (const auto& entry : custom_xs_)
    names.push_back(entry.first);
  return names;
}

std::vector<double>
MultiGroupXS::GetDeltaE() const
{
  if (e_bounds_.size() != num_groups_ + 1)
    throw std::runtime_error("MultiGroupXS: energy bounds not initialized for delta_e");

  std::vector<double> delta_e;
  delta_e.reserve(num_groups_);
  for (size_t g = 0; g < num_groups_; ++g)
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
  if (not HasEnergyGroupBounds() or g >= num_groups_)
    throw std::out_of_range("MultiGroupXS: energy group bounds are unavailable or group index is "
                            "out of range");

  return {e_upper_bounds_.empty() ? e_bounds_.at(g) : e_upper_bounds_.at(g),
          e_bounds_.at(static_cast<size_t>(g) + 1)};
}

std::vector<std::pair<unsigned int, unsigned int>>
MultiGroupXS::GetStoppingPowerGroupRanges() const
{
  std::vector<std::pair<unsigned int, unsigned int>> ranges;

  unsigned int g = 0;
  while (g < stopping_power_.size())
  {
    while (g < stopping_power_.size() and std::abs(stopping_power_[g]) <= STOPPING_POWER_TOLERANCE)
      ++g;
    if (g >= stopping_power_.size())
      break;

    const unsigned int g_begin = g++;
    while (g < stopping_power_.size() and
           std::abs(stopping_power_[g]) > STOPPING_POWER_TOLERANCE and
           (particle_types_.empty() or particle_types_[g] == particle_types_[g_begin]))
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
  if (sigma_t_.size() != num_groups_ or energy.centers.size() != num_groups_)
    throw std::invalid_argument(
      "Collision energy-loss coefficients require one total cross section and energy-group "
      "center per group.");

  std::vector<double> coefficients(num_groups_, 0.0);
  for (unsigned int g = 0; g < num_groups_; ++g)
    coefficients[g] = energy.centers[g] * sigma_t_[g];

  // The forward transfer matrix gives the energy loss, whatever mode this object is in.
  if (not transfer_matrices_.empty())
  {
    const auto& S0 = transfer_matrices_.front();
    for (unsigned int g_to = 0; g_to < num_groups_; ++g_to)
      for (const auto& [_, g_from, sigma_s] : S0.Row(g_to))
        coefficients.at(g_from) -= energy.centers[g_to] * sigma_s;
  }

  return coefficients;
}

const std::vector<double>*
MultiGroupXS::GetByName(const std::string& xs_name) const
{
  if (xs_name == "sigma_t")
    return &GetSigmaTotal();
  if (xs_name == "sigma_a")
    return &GetSigmaAbsorption();
  if (xs_name == "energy_deposition")
    return GetEnergyDeposition().empty() ? nullptr : &GetEnergyDeposition();
  if (xs_name == "stopping_power")
    return GetStoppingPower().empty() ? nullptr : &GetStoppingPower();
  if (xs_name == "sigma_f")
    return GetSigmaFission().empty() ? nullptr : &GetSigmaFission();
  if (xs_name == "nu_sigma_f")
    return GetNuSigmaF().empty() ? nullptr : &GetNuSigmaF();
  if (xs_name == "chi")
    return GetChi().empty() ? nullptr : &GetChi();
  if (xs_name == "inv_velocity")
    return GetInverseVelocity().empty() ? nullptr : &GetInverseVelocity();
  if (HasCustomXS(xs_name))
    return &GetCustomXS(xs_name);

  throw std::logic_error("Unknown 1D cross section \"" + xs_name +
                         "\" requested for field function generation.");
}

void
MultiGroupXS::CheckFissionParticleTypes(
  const std::vector<ParticleType>& particle_types,
  const std::vector<std::pair<std::string, const std::vector<double>*>>& data,
  const std::string& matrix_name,
  const std::vector<std::vector<double>>& matrix)
{
  if (particle_types.empty())
    return;
  // Groups of a known species other than neutron. Unknown entries, and groups beyond
  // particle_types, are not checked.
  const auto is_excluded = [&particle_types](const size_t g)
  {
    return g < particle_types.size() and particle_types[g] != ParticleType::UNKNOWN and
           particle_types[g] != ParticleType::NEUTRON;
  };

  for (const auto& [what, values] : data)
    for (size_t g = 0; g < values->size(); ++g)
      if ((*values)[g] != 0.0 and is_excluded(g))
      {
        const auto species = ParticleTypeName(particle_types[g]);
        const char* const article = species == "electron" ? "an " : "a ";
        std::ostringstream err;
        err << what << " is nonzero in group " << g << ", " << article << species
            << " group. Fission data must vanish outside the neutron groups.";
        throw std::invalid_argument(err.str());
      }

  for (size_t i = 0; i < matrix.size(); ++i)
    for (size_t j = 0; j < matrix[i].size(); ++j)
      if (matrix[i][j] != 0.0 and (is_excluded(i) or is_excluded(j)))
      {
        std::ostringstream err;
        err << matrix_name << " entry (" << i << ", " << j
            << ") is nonzero outside the neutron groups. Fission data must vanish outside the "
               "neutron groups.";
        throw std::invalid_argument(err.str());
      }
}

void
MultiGroupXS::CheckFissionData(const std::vector<ParticleType>& particle_types) const
{
  std::vector<std::pair<std::string, const std::vector<double>*>> data = {
    {"sigma_f", &sigma_f_},
    {"nu_sigma_f", &nu_sigma_f_},
    {"nu_prompt_sigma_f", &nu_prompt_sigma_f_},
    {"nu_delayed_sigma_f", &nu_delayed_sigma_f_},
    {"chi", &chi_}};
  for (size_t j = 0; j < precursors_.size(); ++j)
    data.emplace_back("chi_delayed of precursor " + std::to_string(j),
                      &precursors_[j].emission_spectrum);
  CheckFissionParticleTypes(particle_types, data, "production matrix", production_matrix_);
}

void
MultiGroupXS::ComputeAbsorption()
{
  if (not transfer_matrices_.empty())
    log.Log0Warning() << "Estimating absorption from the transfer matrices";

  sigma_a_ = InferAbsorption(particle_types_);

  // TODO: Should negative absorption be allowed?
  if (not transfer_matrices_.empty())
    for (unsigned int g = 0; g < num_groups_; ++g)
      if (sigma_a_[g] < 0.0)
        log.Log0Warning() << "Negative absorption cross section encountered in group " << g
                          << " when estimating from the transfer matrices";
}

std::vector<double>
MultiGroupXS::InferAbsorption(const std::vector<ParticleType>& particle_types) const
{
  std::vector<double> sigma_a(num_groups_, 0.0);

  // Compute for a pure absorber
  if (transfer_matrices_.empty())
  {
    for (unsigned int g = 0; g < num_groups_; ++g)
      sigma_a[g] = sigma_t_[g];
    return sigma_a;
  }

  // Estimate from a transfer matrix. With particle types, a transfer to a group of another species
  // is a production of that species, not scattering, so only the transfers to groups of the same
  // species are subtracted. Unknown entries form a species of their own.
  const bool typed =
    std::any_of(particle_types.begin(),
                particle_types.end(),
                [](const ParticleType type) { return type != ParticleType::UNKNOWN; });
  OpenSnLogicalErrorIf(typed and particle_types.size() != num_groups_,
                       "Particle types must have one entry per group.");

  const auto& S0 = transfer_matrices_.front();
  for (unsigned int g = 0; g < num_groups_; ++g)
  {
    // Estimate the scattering cross section
    double sigma_s = 0.0;
    for (size_t row = 0; row < S0.GetNumRows(); ++row)
    {
      if (typed and particle_types[row] != particle_types[g])
        continue;
      const auto& cols = S0.rowI_indices[row];
      const auto& vals = S0.rowI_values[row];
      for (size_t t = 0; t < cols.size(); ++t)
      {
        if (cols[t] == g)
        {
          sigma_s += vals[t];
          break;
        }
      }
    }
    sigma_a[g] = sigma_t_[g] - sigma_s;
  } // for g
  return sigma_a;
}

void
MultiGroupXS::WarnAbsorptionMismatch(const std::string& file_name) const
{
  // Files carry rounded numbers. With five significant digits, each value is off by at most 5e-5
  // of itself, so the absorption and the total minus the transfers, which add up to twice the
  // total, differ by at most 1e-4 of the total.
  constexpr double tolerance = 1.0e-4;

  const auto inferred = InferAbsorption(particle_types_);
  const auto difference = [&](const unsigned int g) { return std::abs(sigma_a_[g] - inferred[g]); };
  unsigned int num_mismatches = 0, worst = 0;
  for (unsigned int g = 0; g < num_groups_; ++g)
    if (difference(g) > tolerance * std::abs(sigma_t_[g]))
    {
      if (num_mismatches == 0 or difference(g) > difference(worst))
        worst = g;
      ++num_mismatches;
    }
  if (num_mismatches > 0)
    log.Log0Warning()
      << "SIGMA_A in \"" << file_name
      << "\" differs from the total minus the transfers to groups of the same "
         "species in "
      << num_mismatches << " of " << num_groups_ << " groups, the most in group " << worst << ": "
      << sigma_a_[worst] << " is given and " << inferred[worst]
      << " is inferred. The given values are used. If they are also net of transfers "
         "to other species, or leave out the extra neutrons of (n,xn) transfers, the "
         "particle balance will be wrong; omit SIGMA_A to use the inferred values.";
}

void
MultiGroupXS::ComputeDiffusionParameters()
{
  if (diffusion_initialized_)
    return;

  unsigned int num_limited_groups = 0;

  // Initialize diffusion data
  sigma_tr_.resize(num_groups_, 0.0);
  diffusion_coeff_.resize(num_groups_, 1.0);
  adjoint_sigma_tr_.resize(num_groups_, 0.0);
  adjoint_diffusion_coeff_.resize(num_groups_, 1.0);
  sigma_s_gtog_.resize(num_groups_, 0.0);
  sigma_r_.resize(num_groups_, 0.0);

  // The transport correction subtracts the P1 scattering out of a group: sum_g' S1[g'][g] in
  // forward mode, and sum_g' S1[g][g'] (the out-scatter of the transposed matrix) in adjoint mode.
  // The forward data warn, and the adjoint data, used only by adjoint problems, log at verbosity 1.
  const auto& S = transfer_matrices_;
  const bool has_p1_scattering = S.size() > 1;
  std::vector<double> sigma_1_forward(num_groups_, 0.0);
  std::vector<double> sigma_1_adjoint(num_groups_, 0.0);
  if (has_p1_scattering)
    for (unsigned int g = 0; g < num_groups_; ++g)
      for (const auto& [row, col, value] : S[1].Row(g))
      {
        sigma_1_forward[col] += value;
        sigma_1_adjoint[row] += value;
      }

  const auto compute_transport =
    [&](unsigned int g, double sigma_1, const bool adjoint, double& sigma_tr, double& diffusion)
  {
    const auto level = adjoint ? Logger::LOG_0VERBOSE_1 : Logger::LOG_0WARNING;
    const std::string mode = adjoint ? "adjoint " : "";
    if (has_p1_scattering and sigma_1 >= sigma_t_[g])
    {
      log.Log(level) << "Non-positive " << mode << "transport cross section found for group " << g
                     << " (sigma_t = " << sigma_t_[g] << ", sigma_1 = " << sigma_1
                     << "). Setting sigma_1 = 0.0 and sigma_tr = sigma_t for this group.";
      sigma_1 = 0.0;
    }
    sigma_tr = sigma_t_[g] - sigma_1;

    // Compute the diffusion coefficient. It is limited in void groups.
    if (std::fabs(sigma_tr) < TRANSPORT_XS_TOLERANCE)
    {
      diffusion = MAX_DIFFUSION_COEFFICIENT;
      if (not adjoint)
        ++num_limited_groups;
    }
    else
      diffusion = 1.0 / 3.0 / sigma_tr;
  };

  // Perform computations group-wise
  for (unsigned int g = 0; g < num_groups_; ++g)
  {
    compute_transport(g, sigma_1_forward[g], false, sigma_tr_[g], diffusion_coeff_[g]);
    compute_transport(
      g, sigma_1_adjoint[g], true, adjoint_sigma_tr_[g], adjoint_diffusion_coeff_[g]);

    // Determine within group scattering
    if (not S.empty())
    {
      const auto& cols = S[0].rowI_indices[g];
      const auto& vals = S[0].rowI_values[g];
      for (size_t t = 0; t < cols.size(); ++t)
      {
        if (cols[t] == g)
        {
          sigma_s_gtog_[g] = vals[t];
          break;
        }
      }
    }

    // Compute removal cross section
    sigma_r_[g] = std::max(0.0, sigma_t_[g] - sigma_s_gtog_[g]);
  } // for g

  if (num_limited_groups > 0)
    log.Log0Verbose1() << "Transport cross section below " << TRANSPORT_XS_TOLERANCE
                       << " (void) in " << num_limited_groups << " of " << num_groups_ << " groups";

  diffusion_initialized_ = true;
}

void
MultiGroupXS::Scale(const double factor)
{
  OpenSnInvalidArgumentIf(not std::isfinite(factor) or factor < 0.0,
                          "Cross-section scale factor must be finite and non-negative.");
  // The data changes from here on, so the revision changes first.
  ++revision_.value;
  InitializeBaseXS();
  scaling_factor_ = factor;

  // Apply to 1D data
  sigma_t_ = base_sigma_t_;
  sigma_a_ = base_sigma_a_;
  energy_deposition_ = base_energy_deposition_;
  stopping_power_ = base_stopping_power_;
  for (unsigned int g = 0; g < num_groups_; ++g)
  {
    sigma_t_[g] *= scaling_factor_;
    sigma_a_[g] *= scaling_factor_;
    if (not energy_deposition_.empty())
      energy_deposition_[g] *= scaling_factor_;
    if (not stopping_power_.empty())
      stopping_power_[g] *= scaling_factor_;

    if (is_fissionable_)
    {
      sigma_f_[g] = base_sigma_f_[g] * scaling_factor_;
      nu_sigma_f_[g] = base_nu_sigma_f_[g] * scaling_factor_;
      if (num_precursors_ > 0)
      {
        nu_prompt_sigma_f_[g] = base_nu_prompt_sigma_f_[g] * scaling_factor_;
        nu_delayed_sigma_f_[g] = base_nu_delayed_sigma_f_[g] * scaling_factor_;
      }

      for (size_t gp = 0; gp < production_matrix_[g].size(); ++gp)
        production_matrix_[g][gp] = base_production_matrix_[g][gp] * scaling_factor_;
    }
  }

  // Apply to transfer matrices
  transfer_matrices_ = base_transfer_matrices_;
  for (auto& S_ell : transfer_matrices_)
    for (unsigned int g = 0; g < num_groups_; ++g)
      for (const auto& [_, gp, sig_ell] : S_ell.Row(g))
        sig_ell *= scaling_factor_;

  custom_xs_ = base_custom_xs_;
  for (auto& [_, values] : custom_xs_)
    for (auto& value : values)
      value *= scaling_factor_;

  if (transposes_initialized_)
  {
    transposed_transfer_matrices_.clear();
    transposed_production_matrix_.clear();
    TransposeTransferAndProduction();
  }

  diffusion_initialized_ = false;
  ComputeDiffusionParameters();
}

void
MultiGroupXS::ReplaceContents(MultiGroupXS&& other)
{
  const bool adjoint = adjoint_;
  const bool transposes_initialized = transposes_initialized_;
  *this = std::move(other);
  adjoint_ = adjoint;
  if (transposes_initialized)
    TransposeTransferAndProduction();
}

void
MultiGroupXS::InitializeBaseXS()
{
  if (base_xs_initialized_)
    return;

  base_sigma_t_ = sigma_t_;
  base_sigma_a_ = sigma_a_;
  base_energy_deposition_ = energy_deposition_;
  base_stopping_power_ = stopping_power_;
  base_sigma_f_ = sigma_f_;
  base_nu_sigma_f_ = nu_sigma_f_;
  base_nu_prompt_sigma_f_ = nu_prompt_sigma_f_;
  base_nu_delayed_sigma_f_ = nu_delayed_sigma_f_;
  base_production_matrix_ = production_matrix_;
  base_transfer_matrices_ = transfer_matrices_;
  base_custom_xs_ = custom_xs_;
  base_xs_initialized_ = true;
}

void
MultiGroupXS::TransposeTransferAndProduction()
{
  transposed_transfer_matrices_.clear();
  transposed_production_matrix_.clear();

  // Transpose transfer matrices
  for (size_t ell = 0; ell < transfer_matrices_.size(); ++ell)
  {
    const auto& S_ell = transfer_matrices_[ell];
    SparseMatrix S_ell_transpose(num_groups_, num_groups_);
    for (unsigned int g = 0; g < num_groups_; ++g)
    {
      const size_t row_len = S_ell.rowI_indices[g].size();
      const size_t* col_ptr = S_ell.rowI_indices[g].data();
      const double* val_ptr = S_ell.rowI_values[g].data();

      for (size_t j = 0; j < row_len; ++j)
        S_ell_transpose.Insert(*col_ptr++, g, *val_ptr++);
    }
    transposed_transfer_matrices_.push_back(S_ell_transpose);
  } // for ell

  // Transpose production matrices
  if (is_fissionable_)
  {
    transposed_production_matrix_.resize(num_groups_);
    const auto& F = production_matrix_;
    for (unsigned int g = 0; g < num_groups_; ++g)
      for (unsigned int gp = 0; gp < num_groups_; ++gp)
        transposed_production_matrix_[g].push_back(F[gp][g]);
  }

  transposes_initialized_ = true;
}

} // namespace opensn
