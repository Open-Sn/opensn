// SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#pragma once

#include "framework/math/spatial_discretization/finite_element/unit_cell_matrices.h"
#include "framework/math/spatial_discretization/spatial_discretization.h"
#include "framework/mesh/mesh/mesh.h"
#include <memory>
#include <vector>

/// The diffusion integrals of every local cell, indexed by local cell id, as a diffusion solver
/// takes them.
inline std::shared_ptr<const std::vector<opensn::UnitCellDiffusionMatrices>>
ComputeLocalUnitCellDiffusionIntegrals(const opensn::SpatialDiscretization& sdm)
{
  const auto& grid = *sdm.GetGrid();
  auto matrices =
    std::make_shared<std::vector<opensn::UnitCellDiffusionMatrices>>(grid.GetLocalCellCount());
  for (const auto& cell : grid.GetLocalCells())
    (*matrices)[cell->local_id] = opensn::ComputeUnitCellDiffusionIntegrals(sdm, *cell);
  return matrices;
}
