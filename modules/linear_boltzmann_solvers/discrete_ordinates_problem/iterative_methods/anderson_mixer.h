// SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#pragma once

#include <deque>
#include <vector>

namespace opensn
{

/**
 * Anderson mixing of a fixed-point iteration x = G(x) whose state vectors are distributed over the
 * ranks of the global communicator (Walker and Ni, type II, with mixing parameter one).
 *
 * Given an iterate x_k and its image g_k = G(x_k), the residual is f_k = g_k - x_k. With the
 * differences of the last m residuals and images as the columns of dF and dG, the next iterate is
 * g_k - dG gamma, where gamma minimizes ||f_k - dF gamma|| in the Euclidean norm over all ranks.
 * The least-squares problem is solved with the pseudo-inverse of the Gram matrix of the scaled
 * columns, dropping directions whose singular value is below 1e-5 of the largest. The mixer
 * restarts, keeping only the latest residual and image, when the residual norm exceeds twice the
 * smallest one since the last restart. It stores 2 m + 2 state vectors.
 */
class AndersonMixer
{
public:
  /// Creates a mixer that keeps at most `depth` differences. `depth` must be positive.
  explicit AndersonMixer(unsigned int depth);

  /// Discards the history, so that the next Mix() returns its image unchanged.
  void Reset();

  /**
   * Records the iterate x and its image g = G(x) and returns the next iterate. All ranks must call
   * this with vectors whose local sizes are unchanged since the last Reset(). A local size may be
   * zero. Returns g, and discards the history, if the least-squares problem is singular.
   * Collective.
   */
  std::vector<double> Mix(const std::vector<double>& x, const std::vector<double>& g);

  /// Rank of the least-squares problem of the last Mix(): the number of combined differences.
  unsigned int LastDepth() const { return last_depth_; }

  /// Euclidean norm, over all ranks, of the residual g - x of the last Mix().
  double LastResidualNorm() const { return last_residual_norm_; }

  /// Euclidean norm of the combination coefficients of the last Mix().
  double LastGammaNorm() const { return last_gamma_norm_; }

private:
  const unsigned int depth_;
  std::deque<std::vector<double>> delta_f_;
  std::deque<std::vector<double>> delta_g_;
  std::vector<double> previous_f_;
  std::vector<double> previous_g_;
  bool has_previous_ = false;
  unsigned int last_depth_ = 0;
  double last_residual_norm_ = 0.0;
  double last_gamma_norm_ = 0.0;
  double min_residual_norm_ = 0.0;
  static constexpr double truncation_ = 1.0e-5;
  static constexpr double restart_factor_ = 2.0;
};

} // namespace opensn
