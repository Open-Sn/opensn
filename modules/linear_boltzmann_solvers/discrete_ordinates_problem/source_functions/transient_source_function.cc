// SPDX-FileCopyrightText: 2024 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/source_functions/transient_source_function.h"
#include "modules/linear_boltzmann_solvers/lbs_problem/lbs_problem.h"

namespace opensn
{

TransientSourceFunction::TransientSourceFunction(const DiscreteOrdinatesProblem& do_problem)
  : SourceFunction(do_problem)
{
}

double
TransientSourceFunction::EmissionCoefficient(const MultiGroupXS::Precursor& precursor,
                                             unsigned int group,
                                             double effective_dt)
{
  return precursor.emission_spectrum[group] * precursor.decay_constant /
         (1.0 + effective_dt * precursor.decay_constant);
}

double
TransientSourceFunction::DelayedFission(const PrecursorList& precursors,
                                        const std::vector<double>& nu_delayed_sigma_f,
                                        const double* phi,
                                        std::size_t node_id) const
{
  const double eff_dt = lbs_problem_.GetTheta() * lbs_problem_.GetTimeStep();

  double value = 0.0;
  if (apply_ags_fission_src_)
    for (size_t gp = first_grp_; gp <= last_grp_; ++gp)
      if (gp < gs_i_ or gp > gs_f_)
        for (const auto& precursor : precursors)
        {
          const double coeff = EmissionCoefficient(precursor, g_, eff_dt);

          value += coeff * eff_dt * precursor.fractional_yield * nu_delayed_sigma_f[gp] * phi[gp];
        }

  if (apply_wgs_fission_src_)
    for (size_t gp = gs_i_; gp <= gs_f_; ++gp)
      for (const auto& precursor : precursors)
      {
        const double coeff = EmissionCoefficient(precursor, g_, eff_dt);

        value += coeff * eff_dt * precursor.fractional_yield * nu_delayed_sigma_f[gp] * phi[gp];
      }

  // Contribution from the decay of precursor inventory accumulated prior to this time step
  // (C_j(t_n)) at this node. This term is independent of the flux being solved for, so it must
  // be requested only for RHS/source diagnostics and not for inner LHS-operator applications.
  if (apply_previous_precursor_src_ and not precursors.empty())
  {
    const auto& precursor_old_local = lbs_problem_.GetPrecursorsOldLocal();
    const auto max_precursors = lbs_problem_.GetMaxPrecursorsPerMaterial();
    const auto node_base = node_id * max_precursors;
    for (std::size_t j = 0; j < precursors.size(); ++j)
    {
      const auto& precursor = precursors[j];
      const double coeff = EmissionCoefficient(precursor, g_, eff_dt);
      value += coeff * precursor_old_local[node_base + j];
    }
  }

  return value;
}

} // namespace opensn
