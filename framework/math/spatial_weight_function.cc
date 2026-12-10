// SPDX-FileCopyrightText: 2025 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#include "framework/math/spatial_weight_function.h"
#include "framework/utils/error.h"
#include <stdexcept>

#include <cmath>

namespace opensn
{

std::shared_ptr<SpatialWeightFunction>
SpatialWeightFunction::FromCoordinateType(CoordinateSystemType coord_sys)
{
  if (coord_sys == CoordinateSystemType::CARTESIAN)
    return std::make_shared<CartesianSpatialWeightFunction>();
  else if (coord_sys == CoordinateSystemType::SPHERICAL)
    return std::make_shared<SphericalSpatialWeightFunction>();
  else if (coord_sys == CoordinateSystemType::CYLINDRICAL)
    return std::make_shared<CylindricalSpatialWeightFunction>();
  else
    OpenSnRuntimeError("Spatial weight function: The coordinate system is undefined.");
}

double
IntegralMeasureScale(CoordinateSystemType coord_sys)
{
  switch (coord_sys)
  {
    case CoordinateSystemType::CARTESIAN:
      return 1.0;
    case CoordinateSystemType::CYLINDRICAL:
      return 2.0 * M_PI;
    case CoordinateSystemType::SPHERICAL:
      return 4.0 * M_PI;
    default:
      OpenSnRuntimeError("Spatial weight function: The coordinate system is undefined.");
  }
}

} // namespace opensn
