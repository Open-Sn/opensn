// SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#pragma once

#include "framework/materials/interpolator/max_dim.h"
#include <algorithm>
#include <array>
#include <cstddef>
#include <cstdint>
#include <span>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace opensn
{

/**
 * Multi-dimensional array whose number of dimensions is set at run time, with at most
 * \ref MAX_DIM dimensions. The items are stored in C (row-major) order: the last index varies
 * fastest. An array with no dimensions holds one item.
 */
template <typename T>
class RT_NDArray
{
public:
  /// An array with no dimensions and one default-constructed item.
  RT_NDArray() : items_(1) {}

  /**
   * An array of the given shape holding `items` in C order.
   * \throws std::invalid_argument If the shape has more than MAX_DIM dimensions or a zero extent,
   *         or the number of items is not the product of the extents.
   */
  RT_NDArray(std::span<const std::uint32_t> shape, std::vector<T> items) : items_(std::move(items))
  {
    if (shape.size() > MAX_DIM)
      throw std::invalid_argument("RT_NDArray: the shape has " + std::to_string(shape.size()) +
                                  " dimensions; at most " + std::to_string(MAX_DIM) +
                                  " are supported.");
    if (std::any_of(shape.begin(), shape.end(), [](const std::uint32_t n) { return n == 0; }))
      throw std::invalid_argument("RT_NDArray: shape extents must be positive.");

    ndim_ = static_cast<std::uint32_t>(shape.size());
    std::copy(shape.begin(), shape.end(), shape_.begin());
    std::size_t num_items = 1;
    for (std::uint32_t d = ndim_; d-- > 0;)
    {
      strides_[d] = num_items;
      num_items *= shape_[d];
    }
    if (items_.size() != num_items)
      throw std::invalid_argument("RT_NDArray: " + std::to_string(items_.size()) +
                                  " items given for a shape of " + std::to_string(num_items) +
                                  " items.");
  }

  std::uint32_t GetNumDims() const noexcept { return ndim_; }
  std::span<const std::uint32_t> GetShape() const noexcept { return {shape_.data(), ndim_}; }
  std::size_t size() const noexcept { return items_.size(); }

  /// The item at `index`, without range checks.
  T& Get(std::span<const std::uint32_t> index) noexcept { return items_[Offset(index)]; }
  const T& Get(std::span<const std::uint32_t> index) const noexcept
  {
    return items_[Offset(index)];
  }

  /**
   * The item at `index`.
   * \throws std::invalid_argument If the index does not have one entry per dimension.
   * \throws std::out_of_range If an index entry is out of range.
   */
  T& At(std::span<const std::uint32_t> index) { return items_[CheckedOffset(index)]; }
  const T& At(std::span<const std::uint32_t> index) const { return items_[CheckedOffset(index)]; }

  /// The items in C order.
  auto begin() noexcept { return items_.begin(); }
  auto end() noexcept { return items_.end(); }
  auto begin() const noexcept { return items_.begin(); }
  auto end() const noexcept { return items_.end(); }
  T& front() { return items_.front(); }
  const T& front() const { return items_.front(); }

private:
  std::size_t Offset(std::span<const std::uint32_t> index) const noexcept
  {
    std::size_t offset = 0;
    for (std::uint32_t d = 0; d < ndim_; ++d)
      offset += index[d] * strides_[d];
    return offset;
  }

  std::size_t CheckedOffset(std::span<const std::uint32_t> index) const
  {
    if (index.size() != ndim_)
      throw std::invalid_argument("RT_NDArray: " + std::to_string(index.size()) +
                                  " indices given for " + std::to_string(ndim_) + " dimensions.");
    for (std::uint32_t d = 0; d < ndim_; ++d)
      if (index[d] >= shape_[d])
        throw std::out_of_range("RT_NDArray: index " + std::to_string(index[d]) + " of dimension " +
                                std::to_string(d) + " is out of range for " +
                                std::to_string(shape_[d]) + " entries.");
    return Offset(index);
  }

  std::uint32_t ndim_ = 0;
  std::array<std::uint32_t, MAX_DIM> shape_{};
  std::array<std::size_t, MAX_DIM> strides_{};
  std::vector<T> items_;
};

} // namespace opensn
