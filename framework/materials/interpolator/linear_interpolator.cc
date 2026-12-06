// SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#include "framework/materials/interpolator/linear_interpolator.h"
#include <algorithm>
#include <vector>

namespace opensn
{

LinearInterpolator::LinearInterpolator(const CartesianGrid& grid,
                                       const std::vector<std::shared_ptr<PointwiseXS>>& xs)
  : Interpolator(grid, xs)
{
}

LinearInterpolator::Cell
LinearInterpolator::Locate(std::span<const double> state_point) const
{
  const auto shape = grid_.GetShape();
  Cell cell;
  for (std::uint32_t d = 0; d < shape.size(); ++d)
  {
    const auto points = grid_.GetGrid(d);
    const double x = state_point[d];
    if (x >= points.back())
    {
      cell.lower_index[d] = shape[d] - 2;
      cell.factor[d] = 1.0;
      continue;
    }
    const auto upper = static_cast<std::uint32_t>(
      std::upper_bound(points.begin(), points.end(), x) - points.begin());
    cell.lower_index[d] = upper - 1;
    const double x_lower = points[upper - 1];
    const double x_upper = points[upper];
    cell.factor[d] = (x - x_lower) / (x_upper - x_lower);
  }
  return cell;
}

std::array<std::uint32_t, MAX_DIM>
LinearInterpolator::CornerIndex(const Cell& cell, const std::size_t corner) const
{
  const auto ndim = grid_.GetShape().size();
  auto index = cell.lower_index;
  for (std::size_t d = 0; d < ndim; ++d)
    index[d] += (corner >> (ndim - 1 - d)) & 1U;
  return index;
}

std::vector<double>
LinearInterpolator::Evaluate(std::span<const double> state_point,
                             const std::size_t offset,
                             const std::size_t count) const
{
  CheckRange(offset, count);
  const auto ndim = grid_.GetShape().size();
  const auto cell = Locate(state_point);
  const std::size_t num_corners = std::size_t{1} << ndim;

  // Corner c occupies values [c count, (c + 1) count)
  std::vector<double> values(num_corners * count);
  for (std::size_t corner = 0; corner < num_corners; ++corner)
  {
    const auto index = CornerIndex(cell, corner);
    const auto data = xs_.Get(std::span<const std::uint32_t>(index.data(), ndim)).GetData();
    std::copy_n(data.begin() + static_cast<std::ptrdiff_t>(offset),
                count,
                values.begin() + static_cast<std::ptrdiff_t>(corner * count));
  }

  // Fold along axis d: the corners of the first half are at the lower point of the axis, those of
  // the second half at the upper point.
  std::size_t active_corners = num_corners;
  for (std::size_t d = 0; d < ndim; ++d)
  {
    const double factor = cell.factor[d];
    const auto half = active_corners / 2 * count;
    for (std::size_t i = 0; i < half; ++i)
      values[i] = (1.0 - factor) * values[i] + factor * values[half + i];
    active_corners /= 2;
  }

  values.resize(count);
  return values;
}

std::vector<MultiGroupXS::Precursor>
LinearInterpolator::EvaluatePrecursors(std::span<const double> state_point) const
{
  std::vector<MultiGroupXS::Precursor> result;
  if (GetNumPrecursors() == 0)
    return result;

  const auto ndim = grid_.GetShape().size();
  const auto cell = Locate(state_point);
  const std::size_t num_corners = std::size_t{1} << ndim;

  std::vector<double> weights(num_corners, 1.0);
  double total_weight = 0.0;
  for (std::size_t corner = 0; corner < num_corners; ++corner)
  {
    for (std::size_t d = 0; d < ndim; ++d)
    {
      const bool upper = (corner >> (ndim - 1 - d)) & 1U;
      weights[corner] *= upper ? cell.factor[d] : 1.0 - cell.factor[d];
    }
    total_weight += weights[corner];
  }

  result.reserve(GetNumPrecursors());
  for (std::size_t corner = 0; corner < num_corners; ++corner)
  {
    const auto index = CornerIndex(cell, corner);
    const auto& xs = xs_.Get(std::span<const std::uint32_t>(index.data(), ndim));
    for (const auto& precursor : xs.GetPrecursors())
    {
      result.push_back(precursor);
      result.back().fractional_yield *= weights[corner] / total_weight;
    }
  }
  return result;
}

unsigned int
LinearInterpolator::GetNumPrecursors() const
{
  const auto& reference = GetReference();
  if (not reference.IsFissionable())
    return 0;
  const auto num_corners = 1U << grid_.GetShape().size();
  return num_corners * static_cast<unsigned int>(reference.GetPrecursors().size());
}

} // namespace opensn
