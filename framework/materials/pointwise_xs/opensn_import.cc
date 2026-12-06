// SPDX-FileCopyrightText: 2024 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#include "framework/materials/pointwise_xs/pointwise_xs.h"
#include "framework/materials/pointwise_xs/xsfile.h"
#include "framework/runtime.h"
#include "framework/logging/log.h"
#include "framework/utils/utils.h"
#include <algorithm>

namespace opensn
{

PointwiseXS
PointwiseXS::LoadFromOpenSn(const std::string& filename)
{
  XSFile xsf(filename);
  xsf.Read();

  XSData mgxs;
  mgxs.properties.num_groups = xsf.num_groups_;
  mgxs.properties.scattering_order = xsf.scattering_order_;
  mgxs.properties.num_precursors = xsf.num_precursors_;
  mgxs.inv_velocity = xsf.inv_velocity_;
  mgxs.properties.e_bounds = xsf.e_bounds_;
  mgxs.sigma_t = xsf.sigma_t_;
  mgxs.sigma_a = xsf.sigma_a_;
  mgxs.chi = xsf.chi_;
  mgxs.transfer_matrices = xsf.transfer_matrices_;
  mgxs.energy_deposition = xsf.energy_deposition_;

  // Determine if the material is fissionable. Cross-section data merely being present in
  // the data file is not sufficient. Some files may include a uniformly-zero SIGMA_F block
  // for consistency across fissile and non-fissile materials, and such a material has no
  // actual fission capability.
  const bool production_matrix_has_nonzero =
    std::any_of(xsf.production_matrix_.begin(),
                xsf.production_matrix_.end(),
                [](const std::vector<double>& row) { return HasNonZero(row); });
  mgxs.properties.is_fissionable =
    HasNonZero(xsf.sigma_f_) or HasNonZero(xsf.nu_sigma_f_) or production_matrix_has_nonzero;

  // Check and set the fission data
  if (mgxs.properties.is_fissionable)
  {
    // Check vector data inputs
    if (xsf.production_matrix_.empty())
    {
      // Check for non-delayed fission neutron yield data
      OpenSnLogicalErrorIf(xsf.nu_.empty() and xsf.nu_prompt_.empty(),
                           "Either the total or prompt fission neutron yield must be specified "
                           "for fissionable materials.");
      OpenSnLogicalErrorIf(not xsf.nu_.empty() and not xsf.nu_prompt_.empty(),
                           "Ambiguous fission neutron yield. Only one of the total and prompt "
                           "fission neutron yield should be specified.");

      // Check for fission spectrum data
      OpenSnLogicalErrorIf(xsf.chi_.empty() and xsf.chi_prompt_.empty(),
                           "Either the steady-state or prompt fission spectrum must be specified "
                           "for fissionable materials.");
      OpenSnLogicalErrorIf(not xsf.chi_.empty() and not xsf.chi_prompt_.empty(),
                           "Ambiguous fission spectrum data. Only one of the steady-state and "
                           "prompt fission spectrum should be specified.");

      // Check for compatibility
      if ((not xsf.nu_.empty() and xsf.chi_.empty()) or
          (xsf.nu_.empty() and not xsf.chi_.empty()) or
          (not xsf.nu_prompt_.empty() and xsf.chi_prompt_.empty()) or
          (xsf.nu_prompt_.empty() and not xsf.chi_prompt_.empty()))
        OpenSnLogicalError(
          "Ambiguous fission data. Either the total fission neutron yield with the "
          "steady-state fission spectrum or the prompt fission neutron yield with "
          "the prompt fission spectrum should be specified.");

      // Initialize total fission neutron yield from prompt
      if (not xsf.nu_prompt_.empty())
        xsf.nu_ = xsf.nu_prompt_;

      // Check delayed neutron data
      if (xsf.num_precursors_ > 0)
      {
        // Check that decay data was specified
        OpenSnLogicalErrorIf(
          xsf.decay_constants_.empty(),
          "Precursor decay constants are required when precursors are specified.");

        // Check that yield data was specified
        OpenSnLogicalErrorIf(xsf.fractional_yields_.empty(),
                             "Precursor yields are required when precursors are specified.");

        // Check that prompt data was specified
        OpenSnLogicalErrorIf(xsf.chi_prompt_.empty() or xsf.nu_prompt_.empty(),
                             "Both the prompt fission spectrum and prompt fission neutron yield "
                             "must be specified when delayed neutron precursors are specified.");

        // Check that delayed neutron production and emission spectra were specified
        OpenSnLogicalErrorIf(xsf.nu_delayed_.empty() or
                               std::any_of(xsf.emission_spectra_.begin(),
                                           xsf.emission_spectra_.end(),
                                           [](const std::vector<double>& x) { return x.empty(); }),
                             "Both the delay emission spectra and delayed fission neutron yield "
                             "must be specified when precursors are specified.");

        // Add delayed fission neutron yield to total
        for (unsigned int g = 0; g < xsf.num_groups_; ++g)
          xsf.nu_[g] += xsf.nu_delayed_[g];

        // Add data to precursor structs
        mgxs.properties.num_precursors = xsf.num_precursors_;
        mgxs.precursors.resize(xsf.num_precursors_);
        for (size_t j = 0; j < xsf.num_precursors_; ++j)
        {
          mgxs.precursors[j].decay_constant = xsf.decay_constants_[j];
          mgxs.precursors[j].fractional_yield = xsf.fractional_yields_[j];
          mgxs.precursors[j].emission_spectrum = xsf.emission_spectra_[j];
        }
      }

      // Compute fission cross section
      if (xsf.sigma_f_.empty() and not xsf.nu_sigma_f_.empty())
      {
        xsf.sigma_f_ = xsf.nu_sigma_f_;
        for (unsigned int g = 0; g < xsf.num_groups_; ++g)
          if (xsf.nu_sigma_f_[g] > 0.0)
            xsf.sigma_f_[g] /= xsf.nu_[g];
      }
      mgxs.sigma_f = xsf.sigma_f_;

      // Compute total production cross section
      xsf.nu_sigma_f_ = xsf.sigma_f_;
      for (unsigned int g = 0; g < xsf.num_groups_; ++g)
        xsf.nu_sigma_f_[g] *= xsf.nu_[g];
      mgxs.nu_sigma_f = xsf.nu_sigma_f_;

      // Compute prompt production cross section
      if (not xsf.nu_prompt_.empty())
      {
        mgxs.nu_prompt_sigma_f = xsf.sigma_f_;
        for (unsigned int g = 0; g < xsf.num_groups_; ++g)
          mgxs.nu_prompt_sigma_f[g] *= xsf.nu_prompt_[g];
      }

      // Compute delayed production cross section
      if (not xsf.nu_delayed_.empty())
      {
        mgxs.nu_delayed_sigma_f = xsf.sigma_f_;
        for (unsigned int g = 0; g < xsf.num_groups_; ++g)
          mgxs.nu_delayed_sigma_f[g] *= xsf.nu_delayed_[g];
      }

      // Compute production matrix
      // NOTE: When prompt data exists, this intentionally uses prompt-only production
      // (chi_prompt * nu_prompt_sigma_f). Downstream LBS source/fission routines add
      // delayed production separately from nu_delayed_sigma_f. If this changes and
      // delayed contributions are folded into the production matrix, these downstream
      // routines must be updated to prevent double counting.
      const auto fis_spec = not xsf.chi_prompt_.empty() ? xsf.chi_prompt_ : xsf.chi_;
      const auto nu_sigma_f = not xsf.nu_prompt_.empty() ? mgxs.nu_prompt_sigma_f : xsf.nu_sigma_f_;

      mgxs.production_matrix.resize(xsf.num_groups_);
      for (unsigned int g = 0; g < xsf.num_groups_; ++g)
        for (unsigned int gp = 0.0; gp < xsf.num_groups_; ++gp)
          mgxs.production_matrix[g].push_back(fis_spec[g] * nu_sigma_f[gp]);
    } // if production_matrix empty

    else
    {
      // TODO: Develop an implementation for multi-particle delayed neutron data.
      //       The primary challenge in this is that different precursor species exist for
      //       neutron-induced fission than for photo-fission.

      OpenSnLogicalErrorIf(xsf.num_precursors_ > 0,
                           "Currently, production matrix specification is not allowed when "
                           "delayed neutrons are present.");

      // Check for fission cross sections
      OpenSnLogicalErrorIf(xsf.sigma_f_.empty(),
                           "When a production matrix is specified, it must "
                           "be accompanied with a fission cross section.");

      mgxs.sigma_f = xsf.sigma_f_;
      mgxs.production_matrix = xsf.production_matrix_;

      // Compute production cross section
      mgxs.nu_sigma_f.assign(xsf.num_groups_, 0.0);
      for (unsigned int g = 0; g < xsf.num_groups_; ++g)
        for (unsigned int gp = 0; gp < xsf.num_groups_; ++gp)
          mgxs.nu_sigma_f[gp] += xsf.production_matrix_[g][gp];

      // Check for reasonable fission neutron yield
      auto nu = mgxs.nu_sigma_f;
      for (unsigned int g = 0; g < xsf.num_groups_; ++g)
        if (xsf.sigma_f_[g] > 0.0)
          nu[g] /= xsf.sigma_f_[g];

      OpenSnLogicalErrorIf(
        not IsNonNegative(nu),
        "The production matrix implies an invalid negative average fission neutron yield.");
      OpenSnLogicalErrorIf(
        not std::all_of(nu.begin(), nu.end(), [](double x) { return x == 0.0 or x > 1.0; }),
        "Incompatible fission data encountered. The computed nu is not either zero or "
        "greater than one.");

      if (std::any_of(nu.begin(), nu.end(), [](double x) { return x > 8.0; }))
        log.Log0Warning() << "A computed nu greater than 8.0 was encountered";
    }

    OpenSnLogicalErrorIf(
      xsf.sigma_f_.empty(),
      "Fissionable materials are required to have a defined fission cross section.");
  } // if fissionable

  // Clear fission data if not fissionable
  else
  {
    // this is not needed
    mgxs.sigma_f.clear();
    mgxs.nu_sigma_f.clear();
    mgxs.nu_prompt_sigma_f.clear();
    mgxs.nu_delayed_sigma_f.clear();
    mgxs.production_matrix.clear();
    mgxs.properties.num_precursors = 0;
    mgxs.precursors.clear();
  } // if not fissionable

  // The constructor computes the absorption, when it is missing, and the diffusion parameters.
  return PointwiseXS(std::move(mgxs));
}

} // namespace opensn
