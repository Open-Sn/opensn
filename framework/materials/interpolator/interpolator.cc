// SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#include "framework/materials/interpolator/interpolator.h"
#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <string>
#include <utility>

namespace opensn
{

namespace
{

/// Builds the transposes of `xs` without changing its mode.
void
BuildTransposes(PointwiseXS& xs)
{
  if (xs.GetLayout().has_transposes)
    return;
  const bool adjoint = xs.GetAdjointMode();
  xs.SetAdjointMode(true);
  xs.SetAdjointMode(adjoint);
}

std::string
PointName(const std::size_t i)
{
  return "the cross section at grid point " + std::to_string(i);
}

} // namespace

Interpolator::Interpolator(const CartesianGrid& grid,
                           const std::vector<std::shared_ptr<PointwiseXS>>& xs)
  : grid_(grid)
{
  const auto shape = grid.GetShape();
  if (shape.empty())
    throw std::invalid_argument("Interpolator: the grid must have at least one dimension.");
  if (xs.size() != grid.GetSize())
    throw std::invalid_argument("Interpolator: " + std::to_string(xs.size()) +
                                " cross sections given for a grid of " +
                                std::to_string(grid.GetSize()) + " points.");

  std::vector<PointwiseXS> copies;
  copies.reserve(xs.size());
  for (std::size_t i = 0; i < xs.size(); ++i)
  {
    if (not xs[i])
      throw std::invalid_argument("Interpolator: " + PointName(i) + " is null.");
    copies.push_back(*xs[i]);
  }

  // Coherence with the first grid point
  const auto& reference = copies.front();
  const auto num_moments = reference.GetTransferPatterns(false).size();
  for (std::size_t i = 1; i < copies.size(); ++i)
  {
    const auto& other = copies[i];
    const auto incoherent = [i](const std::string& what)
    {
      return std::invalid_argument("Interpolator: " + PointName(i) + " differs from " +
                                   PointName(0) + " in " + what + ".");
    };
    if (not other.GetProperties().IsCoherentWith(reference.GetProperties()))
      throw incoherent("its properties (groups, scattering order, precursors, fission, energy "
                       "bounds, particle types or custom cross-section names)");
    if (other.GetTransferPatterns(false).size() != num_moments)
      throw incoherent("the number of transfer matrices");
    if (other.GetLayout().present != reference.GetLayout().present or
        other.GetLayout().production_size != reference.GetLayout().production_size)
      throw incoherent("the cross sections it provides");
    if (other.GetPrecursors().size() != reference.GetPrecursors().size())
      throw incoherent("the number of precursor families");
  }

  // Extend the transfer matrices to the union of the sparsity patterns of each moment
  bool identical_patterns = true;
  for (std::size_t ell = 0; ell < num_moments and identical_patterns; ++ell)
    for (const auto& other : copies)
      if (*other.GetTransferPatterns(false)[ell] != *reference.GetTransferPatterns(false)[ell])
      {
        identical_patterns = false;
        break;
      }
  if (not identical_patterns)
  {
    std::vector<std::shared_ptr<const SparsityPattern>> target;
    target.reserve(num_moments);
    for (std::size_t ell = 0; ell < num_moments; ++ell)
    {
      auto pattern = *reference.GetTransferPatterns(false)[ell];
      for (std::size_t i = 1; i < copies.size(); ++i)
        pattern = SparsityPattern::Union(pattern, *copies[i].GetTransferPatterns(false)[ell]);
      target.push_back(std::make_shared<const SparsityPattern>(std::move(pattern)));
    }
    for (auto& copy : copies)
      copy.ExtendTransferSparsity(target);
  }

  // All have transposes once one has
  if (std::any_of(copies.begin(),
                  copies.end(),
                  [](const PointwiseXS& copy) { return copy.GetLayout().has_transposes; }))
    for (auto& copy : copies)
      BuildTransposes(copy);

  for (std::size_t i = 1; i < copies.size(); ++i)
    if (copies[i].GetLayout() != copies.front().GetLayout())
      throw std::logic_error("Interpolator: the layout of " + PointName(i) +
                             " differs from that of " + PointName(0) + ".");

  xs_ = RT_NDArray<PointwiseXS>(shape, std::move(copies));
}

void
Interpolator::CheckStatePoint(std::span<const double> state_point) const
{
  const auto shape = grid_.GetShape();
  if (state_point.size() != shape.size())
    throw std::invalid_argument("Interpolator: the state point has " +
                                std::to_string(state_point.size()) + " coordinates; the grid has " +
                                std::to_string(shape.size()) + " dimensions.");
  for (std::uint32_t d = 0; d < shape.size(); ++d)
  {
    const auto points = grid_.GetGrid(d);
    const double x = state_point[d];
    if (std::isnan(x) or x < points.front() or x > points.back())
      throw std::out_of_range("Interpolator: coordinate " + std::to_string(d) +
                              " of the state point (" + std::to_string(state_point[d]) +
                              ") is outside the grid [" + std::to_string(points.front()) + ", " +
                              std::to_string(points.back()) + "].");
  }
}

void
Interpolator::CheckRange(const std::size_t offset, const std::size_t count) const
{
  const auto size = GetLayout().size;
  if (offset > size or count > size - offset)
    throw std::out_of_range("Interpolator: values " + std::to_string(offset) + " to " +
                            std::to_string(offset + count) + " exceed the " + std::to_string(size) +
                            " values of the cross sections.");
}

void
Interpolator::EnsureTransposes()
{
  for (auto& xs : xs_)
    BuildTransposes(xs);
}

} // namespace opensn
