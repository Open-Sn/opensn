// SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#pragma once

#include "framework/math/spatial_discretization/cell_mappings/cell_mapping.h"
#include <algorithm>

namespace opensn
{

// The mesh containment tolerance accounts for round-off in the coordinates.
// A neighboring cell can pass that test even though its shape functions are
// all zero at the point. Such a cell can neither own a trace nor enter a mean.
inline bool
EvaluatePointShapeValues(const CellMapping& mapping, const Vector3& point, Vector<double>& values)
{
  mapping.ShapeValues(point, values);
  return std::any_of(values.begin(), values.end(), [](double value) { return value != 0.0; });
}

} // namespace opensn
