// SPDX-FileCopyrightText: 2024 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#include "framework/data_types/parallel_vector/ghosted_parallel_stl_vector.h"
#include "framework/utils/error.h"
#include "framework/logging/log.h"
#include <algorithm>

namespace opensn
{

std::unique_ptr<ParallelVector>
GhostedParallelSTLVector::MakeCopy() const
{
  return std::make_unique<GhostedParallelSTLVector>(*this);
}

std::unique_ptr<ParallelVector>
GhostedParallelSTLVector::MakeClone() const
{
  auto new_vec = std::make_unique<GhostedParallelSTLVector>(*this);

  new_vec->Set(0.0);

  return new_vec;
}

double
GhostedParallelSTLVector::GetGlobalValue(const uint64_t global_id) const
{
  if (global_id >= extents_[location_id_] and global_id < extents_[location_id_ + 1])
    return values_[global_id - extents_[location_id_]];

  auto local_id = ghost_comm_.MapGhostToLocal(global_id);
  OpenSnInvalidArgumentIf(not local_id.has_value(),
                          "Ghosted parallel vector: Global index " + std::to_string(global_id) +
                            " is neither locally owned nor a ghost.");
  return values_[local_id.value()];
}

} // namespace opensn
