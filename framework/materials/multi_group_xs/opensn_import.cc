// SPDX-FileCopyrightText: 2024 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#include "framework/materials/multi_group_xs/multi_group_xs.h"
#include "framework/materials/multi_group_xs/xsfile.h"
#include "framework/runtime.h"
#include "framework/logging/log.h"
#include "framework/utils/utils.h"
#include "framework/utils/error.h"
#include <algorithm>

namespace opensn
{

MultiGroupXS
MultiGroupXS::LoadFromOpenSn(const std::string& filename)
{
  XSFile xsf(filename);
  xsf.Read();
  const auto context = "OpenSn cross-section file \"" + filename + "\": ";

  MultiGroupXS mgxs;
  mgxs.num_groups_ = xsf.num_groups_;
  mgxs.scattering_order_ = xsf.scattering_order_;
  mgxs.num_precursors_ = xsf.num_precursors_;
  mgxs.inv_velocity_ = xsf.inv_velocity_;
  mgxs.e_bounds_ = xsf.e_bounds_;
  mgxs.sigma_t_ = xsf.sigma_t_;
  mgxs.sigma_a_ = xsf.sigma_a_;
  mgxs.chi_ = xsf.chi_;
  mgxs.transfer_matrices_ = xsf.transfer_matrices_;
  mgxs.energy_deposition_ = xsf.energy_deposition_;

  // Determine if the material is fissionable. Cross-section data merely being present in
  // the data file is not sufficient. Some files may include a uniformly-zero SIGMA_F block
  // for consistency across fissile and non-fissile materials, and such a material has no
  // actual fission capability.
  const bool production_matrix_has_nonzero =
    std::any_of(xsf.production_matrix_.begin(),
                xsf.production_matrix_.end(),
                [](const std::vector<double>& row) { return HasNonZero(row); });
  mgxs.is_fissionable_ =
    HasNonZero(xsf.sigma_f_) or HasNonZero(xsf.nu_sigma_f_) or production_matrix_has_nonzero;

  // Check and set the fission data
  if (mgxs.is_fissionable_)
  {
    // Check vector data inputs
    if (xsf.production_matrix_.empty())
    {
      // Check for non-delayed fission neutron yield data
      OpenSnLogicalErrorIf(xsf.nu_.empty() and xsf.nu_prompt_.empty(),
                           context + "Fissionable materials need either NU or NU_PROMPT.");
      OpenSnLogicalErrorIf(not xsf.nu_.empty() and not xsf.nu_prompt_.empty(),
                           context + "Ambiguous fission neutron yield. Specify only one of NU and "
                                     "NU_PROMPT.");

      // Check for fission spectrum data
      OpenSnLogicalErrorIf(xsf.chi_.empty() and xsf.chi_prompt_.empty(),
                           context + "Fissionable materials need either CHI or CHI_PROMPT.");
      OpenSnLogicalErrorIf(not xsf.chi_.empty() and not xsf.chi_prompt_.empty(),
                           context +
                             "Ambiguous fission spectrum. Specify only one of CHI and CHI_PROMPT.");

      // Check for compatibility
      if ((not xsf.nu_.empty() and xsf.chi_.empty()) or
          (xsf.nu_.empty() and not xsf.chi_.empty()) or
          (not xsf.nu_prompt_.empty() and xsf.chi_prompt_.empty()) or
          (xsf.nu_prompt_.empty() and not xsf.chi_prompt_.empty()))
        OpenSnLogicalError(context +
                           "Ambiguous fission data. Specify either NU with CHI or NU_PROMPT with "
                           "CHI_PROMPT.");

      // Initialize total fission neutron yield from prompt
      if (not xsf.nu_prompt_.empty())
        xsf.nu_ = xsf.nu_prompt_;

      // Check delayed neutron data
      if (xsf.num_precursors_ > 0)
      {
        // Check that decay data was specified
        OpenSnLogicalErrorIf(
          xsf.decay_constants_.empty(),
          context + "PRECURSOR_DECAY_CONSTANTS is required when NUM_PRECURSORS is positive.");

        // Check that yield data was specified
        OpenSnLogicalErrorIf(xsf.fractional_yields_.empty(),
                             context + "PRECURSOR_FRACTIONAL_YIELDS is required when "
                                       "NUM_PRECURSORS is positive.");

        // Check that prompt data was specified
        OpenSnLogicalErrorIf(xsf.chi_prompt_.empty() or xsf.nu_prompt_.empty(),
                             context + "CHI_PROMPT and NU_PROMPT are required when "
                                       "NUM_PRECURSORS is positive.");

        // Check that delayed neutron production and emission spectra were specified
        OpenSnLogicalErrorIf(xsf.nu_delayed_.empty() or
                               std::any_of(xsf.emission_spectra_.begin(),
                                           xsf.emission_spectra_.end(),
                                           [](const std::vector<double>& x) { return x.empty(); }),
                             context + "CHI_DELAYED for every precursor and NU_DELAYED are "
                                       "required when NUM_PRECURSORS is positive.");

        // Add delayed fission neutron yield to total
        for (unsigned int g = 0; g < xsf.num_groups_; ++g)
          xsf.nu_[g] += xsf.nu_delayed_[g];

        // Add data to precursor structs
        mgxs.num_precursors_ = xsf.num_precursors_;
        mgxs.precursors_.resize(xsf.num_precursors_);
        for (size_t j = 0; j < xsf.num_precursors_; ++j)
        {
          mgxs.precursors_[j].decay_constant = xsf.decay_constants_[j];
          mgxs.precursors_[j].fractional_yield = xsf.fractional_yields_[j];
          mgxs.precursors_[j].emission_spectrum = xsf.emission_spectra_[j];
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
      mgxs.sigma_f_ = xsf.sigma_f_;

      // Compute total production cross section
      xsf.nu_sigma_f_ = xsf.sigma_f_;
      for (unsigned int g = 0; g < xsf.num_groups_; ++g)
        xsf.nu_sigma_f_[g] *= xsf.nu_[g];
      mgxs.nu_sigma_f_ = xsf.nu_sigma_f_;

      // Compute prompt production cross section
      if (not xsf.nu_prompt_.empty())
      {
        mgxs.nu_prompt_sigma_f_ = xsf.sigma_f_;
        for (unsigned int g = 0; g < xsf.num_groups_; ++g)
          mgxs.nu_prompt_sigma_f_[g] *= xsf.nu_prompt_[g];
      }

      // Compute delayed production cross section
      if (not xsf.nu_delayed_.empty())
      {
        mgxs.nu_delayed_sigma_f_ = xsf.sigma_f_;
        for (unsigned int g = 0; g < xsf.num_groups_; ++g)
          mgxs.nu_delayed_sigma_f_[g] *= xsf.nu_delayed_[g];
      }

      // Compute production matrix
      // NOTE: When prompt data exists, this intentionally uses prompt-only production
      // (chi_prompt * nu_prompt_sigma_f). Downstream LBS source/fission routines add
      // delayed production separately from nu_delayed_sigma_f. If this changes and
      // delayed contributions are folded into the production_matrix_, these downstream
      // routines must be updated to prevent double counting.
      const auto fis_spec = not xsf.chi_prompt_.empty() ? xsf.chi_prompt_ : xsf.chi_;
      const auto nu_sigma_f =
        not xsf.nu_prompt_.empty() ? mgxs.nu_prompt_sigma_f_ : xsf.nu_sigma_f_;

      mgxs.production_matrix_.resize(xsf.num_groups_);
      for (unsigned int g = 0; g < xsf.num_groups_; ++g)
        for (unsigned int gp = 0.0; gp < xsf.num_groups_; ++gp)
          mgxs.production_matrix_[g].push_back(fis_spec[g] * nu_sigma_f[gp]);
    } // if production_matrix empty

    else
    {
      // TODO: Develop an implementation for multi-particle delayed neutron data.
      //       The primary challenge in this is that different precursor species exist for
      //       neutron-induced fission than for photo-fission.

      OpenSnLogicalErrorIf(xsf.num_precursors_ > 0,
                           context + "PRODUCTION_MATRIX is not supported with delayed neutron "
                                     "precursors.");

      // Check for fission cross sections
      OpenSnLogicalErrorIf(xsf.sigma_f_.empty(), context + "PRODUCTION_MATRIX requires SIGMA_F.");

      mgxs.sigma_f_ = xsf.sigma_f_;
      mgxs.production_matrix_ = xsf.production_matrix_;

      // Compute production cross section
      mgxs.nu_sigma_f_.assign(xsf.num_groups_, 0.0);
      for (unsigned int g = 0; g < xsf.num_groups_; ++g)
        for (unsigned int gp = 0; gp < xsf.num_groups_; ++gp)
          mgxs.nu_sigma_f_[gp] += xsf.production_matrix_[g][gp];

      // Check for reasonable fission neutron yield
      auto nu = mgxs.nu_sigma_f_;
      for (unsigned int g = 0; g < xsf.num_groups_; ++g)
        if (xsf.sigma_f_[g] > 0.0)
          nu[g] /= xsf.sigma_f_[g];

      OpenSnLogicalErrorIf(not IsNonNegative(nu),
                           context +
                             "PRODUCTION_MATRIX implies a negative average fission neutron yield.");
      OpenSnLogicalErrorIf(
        not std::all_of(nu.begin(), nu.end(), [](double x) { return x == 0.0 or x > 1.0; }),
        context + "PRODUCTION_MATRIX and SIGMA_F imply a fission neutron yield that is neither "
                  "zero nor greater than one.");

      if (std::any_of(nu.begin(), nu.end(), [](double x) { return x > 8.0; }))
        log.Log0Warning() << "A computed nu greater than 8.0 was encountered";
    }

    OpenSnLogicalErrorIf(
      xsf.sigma_f_.empty(),
      context + "Fissionable materials need a fission cross section (SIGMA_F or NU_SIGMA_F).");
  } // if fissionable

  // Clear fission data if not fissionable
  else
  {
    // this is not needed
    mgxs.sigma_f_.clear();
    mgxs.nu_sigma_f_.clear();
    mgxs.nu_prompt_sigma_f_.clear();
    mgxs.nu_delayed_sigma_f_.clear();
    mgxs.production_matrix_.clear();
    mgxs.num_precursors_ = 0;
    mgxs.precursors_.clear();
  } // if not fissionable

  if (mgxs.sigma_a_.empty())
    mgxs.ComputeAbsorption();
  mgxs.ComputeDiffusionParameters();

  return mgxs;
}

} // namespace opensn
