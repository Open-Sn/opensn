// SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/iterative_methods/anderson_mixer.h"
#include "framework/runtime.h"
#include "framework/utils/error.h"
#include <algorithm>
#include <cmath>

namespace opensn
{

AndersonMixer::AndersonMixer(const unsigned int depth) : depth_(depth)
{
  OpenSnInvalidArgumentIf(depth == 0, "AndersonMixer requires a positive depth.");
}

void
AndersonMixer::Reset()
{
  delta_f_.clear();
  delta_g_.clear();
  previous_f_.clear();
  previous_g_.clear();
  has_previous_ = false;
  last_depth_ = 0;
  min_residual_norm_ = 0.0;
}

namespace
{

/**
 * Eigenvalues and eigenvectors of a small symmetric matrix by cyclic Jacobi rotations. On return
 * a holds the eigenvalues on its diagonal and the columns of v are the eigenvectors.
 */
void
SymmetricEigen(std::vector<double>& a, std::vector<double>& v, const std::size_t n)
{
  v.assign(n * n, 0.0);
  for (std::size_t i = 0; i < n; ++i)
    v[i * n + i] = 1.0;
  for (int sweep = 0; sweep < 100; ++sweep)
  {
    double off = 0.0;
    double total = 0.0;
    for (std::size_t p = 0; p < n; ++p)
      for (std::size_t q = 0; q < n; ++q)
      {
        total += a[p * n + q] * a[p * n + q];
        if (p != q)
          off += a[p * n + q] * a[p * n + q];
      }
    if (off <= 1.0e-28 * total)
      return;
    for (std::size_t p = 0; p < n; ++p)
      for (std::size_t q = p + 1; q < n; ++q)
      {
        const double apq = a[p * n + q];
        if (apq == 0.0)
          continue;
        const double theta = (a[q * n + q] - a[p * n + p]) / (2.0 * apq);
        const double t =
          (theta >= 0.0 ? 1.0 : -1.0) / (std::fabs(theta) + std::sqrt(theta * theta + 1.0));
        const double c = 1.0 / std::sqrt(t * t + 1.0);
        const double sn = t * c;
        for (std::size_t k = 0; k < n; ++k)
        {
          const double akp = a[k * n + p];
          const double akq = a[k * n + q];
          a[k * n + p] = c * akp - sn * akq;
          a[k * n + q] = sn * akp + c * akq;
        }
        for (std::size_t k = 0; k < n; ++k)
        {
          const double apk = a[p * n + k];
          const double aqk = a[q * n + k];
          a[p * n + k] = c * apk - sn * aqk;
          a[q * n + k] = sn * apk + c * aqk;
        }
        for (std::size_t k = 0; k < n; ++k)
        {
          const double vkp = v[k * n + p];
          const double vkq = v[k * n + q];
          v[k * n + p] = c * vkp - sn * vkq;
          v[k * n + q] = sn * vkp + c * vkq;
        }
      }
  }
}

} // namespace

std::vector<double>
AndersonMixer::Mix(const std::vector<double>& x, const std::vector<double>& g)
{
  OpenSnLogicalErrorIf(x.size() != g.size(), "AndersonMixer iterate and image differ in size.");
  std::vector<double> f(g.size());
  double local_residual = 0.0;
  for (std::size_t i = 0; i < f.size(); ++i)
  {
    f[i] = g[i] - x[i];
    local_residual += f[i] * f[i];
  }
  double global_residual = 0.0;
  mpi_comm.all_reduce(local_residual, global_residual, mpi::op::sum<double>());
  last_residual_norm_ = std::sqrt(global_residual);
  last_gamma_norm_ = 0.0;

  // A residual well above the smallest one since the last restart means that the combination
  // has left the region where the recent differences describe the map. Restart from the image.
  if (min_residual_norm_ > 0.0 and last_residual_norm_ > restart_factor_ * min_residual_norm_)
    Reset();
  min_residual_norm_ = min_residual_norm_ > 0.0 ? std::min(min_residual_norm_, last_residual_norm_)
                                                : last_residual_norm_;

  // The history is tracked by a flag rather than by the stored vectors, which are empty on a rank
  // whose local state is empty. Every rank then holds the same number of differences and enters
  // the same reductions.
  if (has_previous_)
  {
    OpenSnLogicalErrorIf(previous_f_.size() != f.size(),
                         "AndersonMixer state size changed without a Reset().");
    std::vector<double> df(f.size());
    std::vector<double> dg(g.size());
    for (std::size_t i = 0; i < f.size(); ++i)
    {
      df[i] = f[i] - previous_f_[i];
      dg[i] = g[i] - previous_g_[i];
    }
    delta_f_.push_back(std::move(df));
    delta_g_.push_back(std::move(dg));
    if (delta_f_.size() > depth_)
    {
      delta_f_.pop_front();
      delta_g_.pop_front();
    }
  }
  previous_f_ = f;
  previous_g_ = g;
  has_previous_ = true;

  const auto m = delta_f_.size();
  last_depth_ = 0;
  if (m == 0)
    return g;

  // Gram matrix dF^T dF and right side dF^T f, reduced in one call.
  std::vector<double> local(m * m + m, 0.0);
  for (std::size_t a = 0; a < m; ++a)
  {
    for (std::size_t b = 0; b <= a; ++b)
    {
      double sum = 0.0;
      for (std::size_t i = 0; i < f.size(); ++i)
        sum += delta_f_[a][i] * delta_f_[b][i];
      local[a * m + b] = sum;
      local[b * m + a] = sum;
    }
    double sum = 0.0;
    for (std::size_t i = 0; i < f.size(); ++i)
      sum += delta_f_[a][i] * f[i];
    local[m * m + a] = sum;
  }
  std::vector<double> global(local.size(), 0.0);
  mpi_comm.all_reduce(
    local.data(), static_cast<int>(local.size()), global.data(), mpi::op::sum<double>());

  // Least-squares solution through the pseudo-inverse of the column-scaled Gram matrix.
  // Directions whose singular value is below truncation_ times the largest are dropped: nearly
  // parallel differences, as from one dominant error mode, would otherwise give large
  // coefficients of opposite signs. Every rank holds the same reduced system, so every rank takes
  // the same branch.
  std::vector<double> scale(m, 0.0);
  for (std::size_t a = 0; a < m; ++a)
  {
    const double diagonal = global[a * m + a];
    if (not(diagonal > 0.0) or not std::isfinite(diagonal))
    {
      Reset();
      return g;
    }
    scale[a] = 1.0 / std::sqrt(diagonal);
  }
  std::vector<double> gram(m * m, 0.0);
  std::vector<double> rhs(m, 0.0);
  for (std::size_t a = 0; a < m; ++a)
  {
    rhs[a] = global[m * m + a] * scale[a];
    for (std::size_t b = 0; b < m; ++b)
      gram[a * m + b] = global[a * m + b] * scale[a] * scale[b];
  }
  std::vector<double> vectors;
  SymmetricEigen(gram, vectors, m);
  double largest = 0.0;
  for (std::size_t a = 0; a < m; ++a)
    largest = std::max(largest, gram[a * m + a]);
  std::vector<double> gamma(m, 0.0);
  unsigned int rank = 0;
  for (std::size_t e = 0; e < m; ++e)
  {
    const double lambda = gram[e * m + e];
    if (not(lambda > truncation_ * truncation_ * largest))
      continue;
    ++rank;
    double projection = 0.0;
    for (std::size_t a = 0; a < m; ++a)
      projection += vectors[a * m + e] * rhs[a];
    for (std::size_t a = 0; a < m; ++a)
      gamma[a] += vectors[a * m + e] * projection / lambda;
  }
  if (rank == 0)
  {
    Reset();
    return g;
  }
  double gamma_norm = 0.0;
  for (std::size_t a = 0; a < m; ++a)
  {
    gamma[a] *= scale[a];
    gamma_norm += gamma[a] * gamma[a];
  }
  last_gamma_norm_ = std::sqrt(gamma_norm);

  std::vector<double> next = g;
  for (std::size_t a = 0; a < m; ++a)
    for (std::size_t i = 0; i < next.size(); ++i)
      next[i] -= gamma[a] * delta_g_[a][i];
  last_depth_ = rank;
  return next;
}

} // namespace opensn
