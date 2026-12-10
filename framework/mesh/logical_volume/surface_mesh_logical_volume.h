// SPDX-FileCopyrightText: 2024 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#pragma once

#include "framework/mesh/logical_volume/logical_volume.h"
#include <vector>

namespace opensn
{

/// SurfaceMesh volume
class SurfaceMeshLogicalVolume : public LogicalVolume
{
public:
  explicit SurfaceMeshLogicalVolume(const InputParameters& params);

  /**
   * Returns true when the point is inside the surface. The surface should be closed and
   * consistently oriented. A point is inside when it is within the bounding box of the surface
   * and either on the inner side of every face plane or enclosed by a surface winding number
   * whose magnitude exceeds one half.
   */
  bool Inside(const Vector3& point) const override;

private:
  struct Triangle
  {
    std::array<Vector3, 3> vertices;
    Vector3 normal;
  };
  std::vector<Triangle> triangles_;
  std::array<double, 2> xbounds_;
  std::array<double, 2> ybounds_;
  std::array<double, 2> zbounds_;

public:
  static InputParameters GetInputParameters();
  static std::shared_ptr<SurfaceMeshLogicalVolume> Create(const ParameterBlock& params);
};

} // namespace opensn
