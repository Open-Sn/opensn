// SPDX-FileCopyrightText: 2024 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#pragma once

#include <cstddef>
#include <cstdint>
#include <stdexcept>
#include <string>
#include <unordered_map>
#include <utility>
#include <vector>

namespace opensn
{

/// Gmsh node tags are positive identifiers and need not be consecutive.
/// Preserve the usual tag - 1 vertex numbering for dense meshes, including
/// nodes read out of order. Allocate a lookup table only for sparse meshes.
class GmshNodeMap
{
public:
  GmshNodeMap(std::string reader, size_t size) : reader_(std::move(reader)), occupied_(size, false)
  {
  }

  size_t Insert(uint64_t tag)
  {
    if (tag == 0 or count_ == occupied_.size())
      throw std::logic_error(reader_ + ": Invalid node tag or count in $Nodes.");

    if (indices_.empty() and tag <= occupied_.size())
    {
      if (occupied_[tag - 1])
        throw std::logic_error(reader_ + ": Duplicate node tag " + std::to_string(tag) + ".");
      occupied_[tag - 1] = true;
      ++count_;
      return tag - 1;
    }

    // The first tag outside [1, num_nodes] switches to sparse numbering.
    // Keep the slots already assigned, filling the gaps in input order.
    if (indices_.empty())
    {
      indices_.reserve(occupied_.size());
      for (size_t i = 0; i < occupied_.size(); ++i)
        if (occupied_[i])
          indices_.emplace(i + 1, i);
    }
    while (occupied_[next_])
      ++next_;
    if (not indices_.emplace(tag, next_).second)
      throw std::logic_error(reader_ + ": Duplicate node tag " + std::to_string(tag) + ".");
    ++count_;
    return next_++;
  }

  void CheckCount() const
  {
    if (count_ != occupied_.size())
      throw std::logic_error(reader_ + ": Node count does not match the $Nodes header.");
  }

  size_t VertexID(uint64_t tag) const
  {
    if (indices_.empty())
    {
      if (tag > 0 and tag <= occupied_.size())
        return tag - 1;
    }
    else if (auto it = indices_.find(tag); it != indices_.end())
      return it->second;
    throw std::logic_error(reader_ + ": An element references unknown node tag " +
                           std::to_string(tag) + ".");
  }

private:
  std::string reader_;
  std::vector<bool> occupied_;
  std::unordered_map<uint64_t, size_t> indices_;
  size_t count_ = 0;
  size_t next_ = 0;
};

} // namespace opensn
