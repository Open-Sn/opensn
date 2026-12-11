// SPDX-FileCopyrightText: 2024 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#pragma once

#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/source_functions/source_function.h"

namespace opensn
{

/**
 * A transient source function needs to adjust the DelayedFission routine to properly fit with
 * the current timestepping method and timestep.
 */
class TransientSourceFunction : public SourceFunction
{
public:
  /**
   * Constructor for the transient source function. The only difference as compared to a steady
   * source function is the treatment of delayed fission.
   */
  explicit TransientSourceFunction(const DiscreteOrdinatesProblem& do_problem);

  double DelayedFission(const PrecursorList& precursors,
                        const std::vector<double>& nu_delayed_sigma_f,
                        const double* phi,
                        std::size_t node_id) const override;
};

} // namespace opensn
