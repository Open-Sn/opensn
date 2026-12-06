// SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#pragma once

#include "framework/materials/interpolator/interpolator.h"
#include <array>
#include <cstdint>

namespace opensn
{

/**
 * Multilinear interpolation of cross-section data on a Cartesian grid.
 *
 * For a given state point, the interpolator takes the data at the \f$ 2^d \f$ corners of the
 * surrounding grid cell and interpolates along each axis in turn by "folding". At each fold along
 * axis \f$ x \f$, between points \f$ x_1 \f$ and \f$ x_2 \f$, a value \f$ \sigma \f$ becomes
 * \f[ \sigma_1 \longleftarrow \left(1 - \frac{x-x_1}{x_2-x_1} \right) \sigma_1 +
 * \frac{x-x_1}{x_2-x_1} \sigma_2 \text{.} \f]
 * Each fold halves the number of corners, so \f$ d \f$ folds give the interpolated value, which
 * equals \f$ \sum_c w_c \sigma_c \f$ with the multilinear corner weights \f$ w_c \f$.
 *
 * Every value of the buffer is interpolated this way, including the derived values (transport
 * cross sections, diffusion coefficients, removal and within-group scattering), so an
 * interpolated diffusion coefficient is not \f$ 1/(3 \sigma_{tr}) \f$ of the interpolated
 * transport cross section.
 *
 * Precursors follow the rule of PointwiseXS::Combine: the J families of each corner, corners in
 * order, each with its yield multiplied by \f$ w_c / \sum_c w_c \f$. GetNumPrecursors is
 * \f$ 2^d J \f$ at every state point; corners of zero weight give families of zero yield.
 */
class LinearInterpolator : public Interpolator
{
public:
  /**
   * \param grid The interpolation grid, with at least one dimension.
   * \param xs The cross sections at the grid points, in C order of the grid indices.
   * \throws std::invalid_argument See Interpolator.
   */
  LinearInterpolator(const CartesianGrid& grid,
                     const std::vector<std::shared_ptr<PointwiseXS>>& xs);

  std::vector<double> Evaluate(std::span<const double> state_point,
                               std::size_t offset,
                               std::size_t count) const override;

  std::vector<MultiGroupXS::Precursor>
  EvaluatePrecursors(std::span<const double> state_point) const override;

  unsigned int GetNumPrecursors() const override;

private:
  /// The grid cell containing a state point and the position in it along each axis, in [0, 1].
  struct Cell
  {
    std::array<std::uint32_t, MAX_DIM> lower_index{};
    std::array<double, MAX_DIM> factor{};
  };

  Cell Locate(std::span<const double> state_point) const;

  /// The grid index of corner `corner` of `cell`. Bit d - 1 - k of `corner` selects the upper
  /// point along axis k.
  std::array<std::uint32_t, MAX_DIM> CornerIndex(const Cell& cell, std::size_t corner) const;
};

} // namespace opensn
