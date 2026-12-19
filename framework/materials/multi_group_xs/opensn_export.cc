// SPDX-FileCopyrightText: 2024 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#include "framework/materials/multi_group_xs/multi_group_xs.h"
#include "framework/runtime.h"
#include "framework/logging/log.h"
#include "framework/utils/timer.h"
#include "framework/utils/utils.h"
#include <algorithm>
#include <cmath>
#include <iomanip>
#include <limits>
#include <sstream>

namespace opensn
{

void
MultiGroupXS::ExportToOpenSnXSFile(const std::string& file_name, const double fission_scaling) const
{
  log.Log() << "Exporting transport cross section to file: " << file_name;

  // Lambda to print a 1D cross section
  auto Print1DXS = [](std::ofstream& ofile,
                      const std::string& prefix,
                      const std::vector<double>& xs,
                      double min_value = -1.0)
  {
    bool proceed = false;
    if (min_value >= 0.0)
    {
      for (const auto& val : xs)
      {
        if (val > min_value)
        {
          proceed = true;
          break;
        }
      }

      if (not proceed)
        return;
    }

    ofile << "\n";
    ofile << prefix << "_BEGIN\n";
    {
      size_t g = 0;
      for (auto val : xs)
        ofile << g++ << " " << val << "\n";
    }
    ofile << prefix << "_END\n";
  };

  OpenSnInvalidArgumentIf(not std::isfinite(fission_scaling) or fission_scaling < 0.0,
                          "Fission scaling must be finite and non-negative.");
  const bool write_fission = fission_scaling > 0.0 and HasNonZero(GetSigmaFission());
  const auto& precursors = GetPrecursors();
  std::vector<double> prompt_spectrum;
  if (write_fission and not precursors.empty())
  {
    // With precursors, the native format requires a single prompt spectrum, not
    // a production matrix. Recover it from the strongest forward column and check
    // every column before opening the file. A mixture need not be separable.
    const auto& prompt = GetNuPromptSigmaF();
    OpenSnLogicalErrorIf(not HasNonZero(prompt) or not HasNonZero(GetNuDelayedSigmaF()),
                         "Native precursor data require prompt and delayed production.");
    const auto k = std::distance(prompt.begin(), std::max_element(prompt.begin(), prompt.end()));
    for (const auto& row : production_matrix_)
    {
      const double chi = row[k] / prompt[k];
      for (size_t gp = 0; gp < prompt.size(); ++gp)
      {
        const double expected = chi * prompt[gp];
        OpenSnLogicalErrorIf(
          std::abs(row[gp] - expected) > 1.0e-12 * std::max(row[gp], expected),
          "Cannot export nonseparable prompt production with delayed neutron precursors.");
      }
      prompt_spectrum.push_back(chi);
    }
  }

  // Particle species are written only when every group has a known species. The native format
  // has no name for an unknown species.
  const auto& particle_types = GetParticleTypes();
  const bool write_particle_types =
    not particle_types.empty() and
    std::none_of(particle_types.begin(),
                 particle_types.end(),
                 [](const ParticleType type) { return type == ParticleType::UNKNOWN; });

  // With neutron multiplication, total minus scattering can be negative. The file format only
  // accepts nonnegative explicit absorption, so such an absorption is omitted and the reader infers
  // it again, with the particle types the file holds. That gives it back only if it was inferred
  // that way; a mixture of inferred and given absorption, for example, can differ.
  const auto& sigma_a = GetSigmaAbsorption();
  const bool write_sigma_a = not sigma_a.empty() and IsNonNegative(sigma_a);
  if (not sigma_a.empty() and not write_sigma_a)
  {
    const auto inferred =
      InferAbsorption(write_particle_types ? particle_types : std::vector<ParticleType>{});
    for (unsigned int g = 0; g < GetNumGroups(); ++g)
    {
      const double scale =
        std::max({std::abs(GetSigmaTotal()[g]), std::abs(sigma_a[g]), std::abs(inferred[g])});
      if (std::abs(inferred[g] - sigma_a[g]) > 1.0e-12 * scale)
      {
        std::ostringstream err;
        err << std::setprecision(std::numeric_limits<double>::max_digits10)
            << "Cannot export an absorption cross section with a negative entry that the reader "
               "would not infer again: the native format accepts only nonnegative SIGMA_A, and "
               "the absorption inferred from the transfers in group "
            << g << " is " << inferred[g] << ", not " << sigma_a[g] << ".";
        OpenSnLogicalError(err.str());
      }
    }
  }

  // Open the output file
  std::ofstream ofile(file_name);
  ofile << std::setprecision(std::numeric_limits<double>::max_digits10);

  // Write the header info
  ofile << "# Exported cross section from OpenSn\n";
  ofile << "# Date: " << Timer::GetLocalDateTimeString() << "\n";
  ofile << "NUM_GROUPS " << GetNumGroups() << "\n";
  ofile << "NUM_MOMENTS " << GetScatteringOrder() + 1 << "\n";
  if (write_fission and not precursors.empty())
    ofile << "NUM_PRECURSORS " << precursors.size() << "\n";

  // Particle species
  if (write_particle_types)
  {
    ofile << "\nPARTICLE_TYPES_BEGIN\n";
    for (size_t g = 0; g < particle_types.size(); ++g)
      ofile << g << " " << ParticleTypeName(particle_types[g]) << "\n";
    ofile << "PARTICLE_TYPES_END\n";
  }

  // Basic cross-section data
  // A native grid has one shared bound between adjacent groups. A multi-particle
  // grid can have a separate upper bound at a species transition.
  if (HasEnergyGroupBounds() and
      std::equal(e_upper_bounds_.begin(), e_upper_bounds_.end(), e_bounds_.begin()))
  {
    ofile << "\nGROUP_STRUCTURE_BEGIN\n";
    for (const double bound : e_bounds_)
      ofile << bound << "\n";
    ofile << "GROUP_STRUCTURE_END\n";
  }

  // SIGMA_T is mandatory even in a void. Zero and signed response data also carry meaning.
  Print1DXS(ofile, "SIGMA_T", GetSigmaTotal());
  // A negative absorption is omitted, and the reader infers it again (checked above).
  if (write_sigma_a)
    Print1DXS(ofile, "SIGMA_A", sigma_a);
  if (not GetEnergyDeposition().empty())
    Print1DXS(ofile, "ENERGY_DEPOSITION", GetEnergyDeposition());

  // Fission data
  if (write_fission)
  {
    std::vector<double> scaled_sigma_f = GetSigmaFission();
    if (fission_scaling != 1.0)
    {
      for (auto& val : scaled_sigma_f)
        val *= fission_scaling;
    }

    Print1DXS(ofile, "SIGMA_F", scaled_sigma_f);
    if (not precursors.empty())
    {
      // Compute prompt/delayed fission neutron yields
      const auto& sigma_f = GetSigmaFission();
      const auto& nu_prompt_sigma_f = GetNuPromptSigmaF();
      const auto& nu_delayed_sigma_f = GetNuDelayedSigmaF();

      std::vector<double> nu_prompt, nu_delayed;
      for (unsigned int g = 0; g < GetNumGroups(); ++g)
      {
        nu_prompt.emplace_back(sigma_f[g] > 0.0 ? nu_prompt_sigma_f[g] / sigma_f[g] : 0.0);
        nu_delayed.emplace_back(sigma_f[g] > 0.0 ? nu_delayed_sigma_f[g] / sigma_f[g] : 0.0);
      }

      // Get decay constants and fractional yields
      std::vector<double> lambda, gamma;
      for (const auto& precursor : precursors)
      {
        lambda.emplace_back(precursor.decay_constant);
        gamma.emplace_back(precursor.fractional_yield);
      }

      Print1DXS(ofile, "NU_PROMPT", nu_prompt);
      Print1DXS(ofile, "NU_DELAYED", nu_delayed);
      Print1DXS(ofile, "CHI_PROMPT", prompt_spectrum);

      ofile << "\nCHI_DELAYED_BEGIN\n";
      for (unsigned int j = 0; j < precursors.size(); ++j)
        for (unsigned int g = 0; g < GetNumGroups(); ++g)
          ofile << "G_PRECURSOR_VAL"
                << " " << g << " " << j << " " << precursors[j].emission_spectrum[g] << "\n";
      ofile << "CHI_DELAYED_END\n";

      Print1DXS(ofile, "PRECURSOR_DECAY_CONSTANTS", lambda);
      Print1DXS(ofile, "PRECURSOR_FRACTIONAL_YIELDS", gamma);
    }
    else
    {
      // Compute the average total fission neutron yield
      const auto& sigma_f = GetSigmaFission();
      const auto& nu_sigma_f = GetNuSigmaF();

      std::vector<double> nu;
      nu.reserve(GetNumGroups());
      for (unsigned int g = 0; g < GetNumGroups(); ++g)
        nu.emplace_back(sigma_f[g] > 0.0 ? nu_sigma_f[g] / sigma_f[g] : 0.0);

      Print1DXS(ofile, "NU", nu, 0.0);
      Print1DXS(ofile, "CHI", GetChi(), 0.0);
    }
  }

  // Inverse velocity data
  if (not GetInverseVelocity().empty())
    Print1DXS(ofile, "INV_VELOCITY", GetInverseVelocity());

  // Transfer matrices
  if (not transfer_matrices_.empty())
  {
    ofile << "\n";
    ofile << "TRANSFER_MOMENTS_BEGIN\n";
    for (size_t ell = 0; ell < transfer_matrices_.size(); ++ell)
    {
      if (ell == 0)
        ofile << "#Zeroth moment (l=0)\n";
      else
        ofile << "#(l=" << ell << ")\n";

      const auto& matrix = transfer_matrices_[ell];

      for (size_t g = 0; g < matrix.rowI_values.size(); ++g)
      {
        const auto& col_indices = matrix.rowI_indices[g];
        const auto& col_values = matrix.rowI_values[g];
        for (size_t k = 0; k < col_indices.size(); ++k)
          ofile << "M_GFROM_GTO_VAL " << ell << " " << col_indices[k] << " " << g << " "
                << col_values[k] << "\n";
      } // for g

      ofile << "\n";
    } // for ell
    ofile << "TRANSFER_MOMENTS_END\n";
  } // if has transfer matrices

  // Write production matrix
  if (write_fission and precursors.empty() and not production_matrix_.empty())
  {
    ofile << "\n";
    ofile << "PRODUCTION_MATRIX_BEGIN\n";
    for (unsigned int g = 0; g < GetNumGroups(); ++g)
      for (unsigned int gp = 0; gp < GetNumGroups(); ++gp)
        ofile << "GPRIME_G_VAL " << g << " " << gp << " "
              << fission_scaling * production_matrix_[g][gp] << "\n";
    ofile << "PRODUCTION_MATRIX_END\n";
  }
  ofile.close();

  log.Log0Verbose1() << "Done exporting transport cross section to file: " << file_name;
}

} // namespace opensn
