// SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#include "framework/math/spatial_discretization/cell_mappings/finite_element/piecewise_linear/side_center_weights.h"
#include "framework/data_types/vector.h"
#include "framework/utils/error.h"
#include <algorithm>
#include <cmath>

namespace opensn
{

namespace
{

// Side measures are relative to their mean. A side below the first tolerance counts as inverted. An
// element for which no center can bring the smallest side above the second one is rejected.
constexpr double inverted_side_tolerance = 1.0e-12;
constexpr double star_shaped_tolerance = 1.0e-8;

std::vector<double>
RelativeMeasures(const DenseMatrix<double>& relative_side_measures, const std::vector<double>& w)
{
  std::vector<double> measures(relative_side_measures.Rows(), 0.0);
  for (size_t k = 0; k < measures.size(); ++k)
    for (size_t i = 0; i < w.size(); ++i)
      measures[k] += relative_side_measures(k, i) * w[i];
  return measures;
}

// Minimizes -sum_k log(m_k(w) + shift) - sum_i log(w_i) with sum_i w_i = 1 by damped Newton steps,
// starting from a feasible w. The function is self-concordant, so a step of length 1 / (1 + lambda)
// with the Newton decrement lambda stays feasible, and the full step converges quadratically once
// lambda is below 1/4.
void
Center(const DenseMatrix<double>& a, double shift, double tolerance, std::vector<double>& w)
{
  const size_t n = w.size();
  for (int iteration = 0; iteration < 1000; ++iteration)
  {
    const auto measures = RelativeMeasures(a, w);
    DenseMatrix<double> hessian(n, n, 0.0);
    Vector<double> newton(n, 0.0);
    Vector<double> ones(n, 1.0);
    for (size_t i = 0; i < n; ++i)
    {
      newton(i) = 1.0 / w[i];
      hessian(i, i) = 1.0 / (w[i] * w[i]);
    }
    for (size_t k = 0; k < measures.size(); ++k)
    {
      const double inverse = 1.0 / (measures[k] + shift);
      for (size_t i = 0; i < n; ++i)
      {
        newton(i) += a(k, i) * inverse;
        for (size_t j = 0; j < n; ++j)
          hessian(i, j) += a(k, i) * a(k, j) * inverse * inverse;
      }
    }
    auto factored = hessian;
    GaussElimination(factored, newton, n);
    GaussElimination(hessian, ones, n);
    double sum_newton = 0.0;
    double sum_ones = 0.0;
    for (size_t i = 0; i < n; ++i)
    {
      sum_newton += newton(i);
      sum_ones += ones(i);
    }
    // The multiplier keeps the sum of the weights equal to one. The decrement is the norm of the
    // step in the Hessian, as a sum of squares so that it does not lose digits near the solution.
    double decrement_squared = 0.0;
    for (size_t i = 0; i < n; ++i)
    {
      newton(i) -= sum_newton / sum_ones * ones(i);
      decrement_squared += std::pow(newton(i) / w[i], 2);
    }
    for (size_t k = 0; k < measures.size(); ++k)
    {
      double change = 0.0;
      for (size_t i = 0; i < n; ++i)
        change += a(k, i) * newton(i);
      decrement_squared += std::pow(change / (measures[k] + shift), 2);
    }
    const double decrement = std::sqrt(decrement_squared);
    const double step = decrement < 0.25 ? 1.0 : 1.0 / (1.0 + decrement);
    double sum = 0.0;
    for (size_t i = 0; i < n; ++i)
    {
      w[i] += step * newton(i);
      sum += w[i];
    }
    for (auto& weight : w)
      weight /= sum;
    if (decrement < tolerance)
      return;
  }
  OpenSnLogicalError("SideCenterWeights: the Newton iteration did not converge.");
}

} // namespace

std::vector<double>
SideCenterWeights(const DenseMatrix<double>& side_measures)
{
  const size_t num_sides = side_measures.Rows();
  const size_t n = side_measures.Columns();
  OpenSnInvalidArgumentIf(num_sides == 0 or n == 0, "SideCenterWeights: no sides or no nodes.");

  std::vector<double> w(n, 1.0 / static_cast<double>(n));
  const auto uniform_measures = RelativeMeasures(side_measures, w);
  double mean = 0.0;
  for (const auto measure : uniform_measures)
    mean += measure / static_cast<double>(num_sides);
  if (not(mean > 0.0))
    return {};

  const double smallest = *std::min_element(uniform_measures.begin(), uniform_measures.end());
  if (smallest > inverted_side_tolerance * mean)
    return w;

  auto a = side_measures;
  for (size_t k = 0; k < num_sides; ++k)
    for (size_t i = 0; i < n; ++i)
      a(k, i) /= mean;

  // Add a shift to every measure that makes the uniform weights feasible, and reduce it to zero.
  // At the centered weights the smallest shifted measure is at least a fixed fraction of the
  // largest possible one, so the shift reaches zero in a number of steps that is logarithmic in
  // the size of the set of valid centers.
  double shift = 1.0 - smallest / mean;
  while (shift > 0.0)
  {
    Center(a, shift, 0.1, w);
    const auto measures = RelativeMeasures(a, w);
    const double margin = *std::min_element(measures.begin(), measures.end()) + shift;
    if (margin < star_shaped_tolerance)
      return {};
    shift = std::max(0.0, shift - 0.5 * margin);
  }
  Center(a, 0.0, 1.0e-9, w);
  return w;
}

} // namespace opensn
