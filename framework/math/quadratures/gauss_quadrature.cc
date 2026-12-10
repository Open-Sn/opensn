// SPDX-FileCopyrightText: 2024 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#include "framework/math/quadratures/gauss_quadrature.h"
#include "framework/utils/error.h"

namespace opensn
{

InputParameters
GaussQuadrature::GetInputParameters()
{
  InputParameters params;

  params.AddRequiredParameter<int>("order", "Quadrature order.");

  params.AddOptionalParameter("verbose", false, "Enables verbose operations");

  return params;
}

void
GaussQuadrature::SetRange(const std::pair<double, double>& range)
{
  const auto& old_range = range_;
  const auto& new_range = range;
  const double h_new = new_range.second - new_range.first;
  const double h_old = old_range.second - old_range.first;

  OpenSnInvalidArgumentIf(h_new <= 0.0 or h_old <= 0.0,
                          "GaussQuadrature: Range scaling requires ranges of positive length, but "
                          "the old range has length " +
                            ValueStr(h_old) + " and the new range " + ValueStr(h_new) + ".");
  OpenSnInvalidArgumentIf(qpoints.empty(),
                          "GaussQuadrature: Range scaling requires quadrature points.");

  const double scale_factor = h_new / h_old;
  for (unsigned int i = 0; i < qpoints.size(); ++i)
  {
    qpoints[i](0) = new_range.first + (qpoints[i][0] - old_range.first) * scale_factor;
    weights[i] *= scale_factor;
  }
  range_ = range;
}

} // namespace opensn
