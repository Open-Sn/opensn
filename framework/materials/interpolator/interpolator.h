// SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#pragma once

#include "framework/materials/interpolator/cartesian_grid.h"
#include "framework/materials/interpolator/rt_ndarray.h"
#include "framework/materials/pointwise_xs/pointwise_xs.h"
#include <cstddef>
#include <memory>
#include <span>
#include <vector>

namespace opensn
{

/**
 * Base class of the cross-section interpolators: cross sections given at every point of a
 * Cartesian grid, from which InterpXS computes values at any state point inside the grid.
 *
 * The interpolator keeps its own copies of the cross sections, so later changes to the objects
 * passed to the constructor do not affect it. The copies are made to share one XSLayout: their
 * transfer matrices are extended to the union of the sparsity patterns of each moment (columns in
 * ascending order), and all have transposes once one has. An interpolator then works on equal
 * slices of the buffers of the copies.
 *
 * Nothing here is collective.
 */
class Interpolator
{
public:
  virtual ~Interpolator() = default;

  const CartesianGrid& GetGrid() const { return grid_; }

  /// The cross section at the first grid point. Its layout and properties are those of all points.
  const PointwiseXS& GetReference() const { return xs_.front(); }

  /// The common layout of the cross sections at the grid points.
  const XSLayout& GetLayout() const { return GetReference().GetLayout(); }

  /**
   * Checks a state point.
   * \throws std::invalid_argument If it does not have one coordinate per grid dimension.
   * \throws std::out_of_range If a coordinate is outside the grid.
   */
  void CheckStatePoint(std::span<const double> state_point) const;

  /**
   * The values `offset` to `offset + count` of the buffer (see XSLayout) interpolated at
   * `state_point`, which must have passed CheckStatePoint.
   * \throws std::out_of_range If the range exceeds the buffer.
   */
  virtual std::vector<double>
  Evaluate(std::span<const double> state_point, std::size_t offset, std::size_t count) const = 0;

  /// The precursor families at `state_point`, which must have passed CheckStatePoint.
  virtual std::vector<MultiGroupXS::Precursor>
  EvaluatePrecursors(std::span<const double> state_point) const = 0;

  /// The number of precursor families that EvaluatePrecursors returns at every state point.
  virtual unsigned int GetNumPrecursors() const = 0;

  /// Builds the transposed transfer and production data of every grid point if they do not exist.
  void EnsureTransposes();

protected:
  /**
   * \param grid The interpolation grid, with at least one dimension.
   * \param xs The cross sections at the grid points, in C order of the grid indices (the last
   *        dimension varies fastest).
   * \throws std::invalid_argument If the grid has no dimension, the number of cross sections is
   *         not the number of grid points, a pointer is null, or the cross sections are not
   *         coherent: different properties (apart from temperature and adjoint mode), numbers of
   *         transfer moments, available data or numbers of precursors.
   */
  Interpolator(const CartesianGrid& grid, const std::vector<std::shared_ptr<PointwiseXS>>& xs);

  /// Throws std::out_of_range if `offset + count` exceeds the buffer.
  void CheckRange(std::size_t offset, std::size_t count) const;

  CartesianGrid grid_;
  RT_NDArray<PointwiseXS> xs_;
};

} // namespace opensn
