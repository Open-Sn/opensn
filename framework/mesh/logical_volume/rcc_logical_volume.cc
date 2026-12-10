// SPDX-FileCopyrightText: 2024 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#include "framework/mesh/logical_volume/rcc_logical_volume.h"
#include "framework/parameters/input_parameters.h"
#include "framework/utils/error.h"
#include <algorithm>
#include <cmath>

namespace opensn
{

InputParameters
RCCLogicalVolume::GetInputParameters()
{
  InputParameters params = LogicalVolume::GetInputParameters();

  params.AddOptionalParameter("r", 1.0, "Radius of the cylinder.");
  params.AddOptionalParameter("x0", 0.0, "X-coordinate of the volume base");
  params.AddOptionalParameter("y0", 0.0, "Y-coordinate of the volume base");
  params.AddOptionalParameter("z0", 0.0, "Z-coordinate of the volume base");
  params.AddOptionalParameter("vx", 0.0, "X-component of the volume extrusion vector");
  params.AddOptionalParameter("vy", 0.0, "Y-component of the volume extrusion vector");
  params.AddOptionalParameter("vz", 1.0, "Z-component of the volume extrusion vector");

  params.ConstrainParameterRange("r", AllowableRangeLowLimit::New(0.0, false));

  return params;
}

std::shared_ptr<RCCLogicalVolume>
RCCLogicalVolume::Create(const ParameterBlock& params)
{
  return CreateObject<RCCLogicalVolume>("RCCLogicalVolume", params);
}

RCCLogicalVolume::RCCLogicalVolume(const InputParameters& params)
  : LogicalVolume(params),
    r_(params.GetParamValue<double>("r")),
    x0_(params.GetParamValue<double>("x0")),
    y0_(params.GetParamValue<double>("y0")),
    z0_(params.GetParamValue<double>("z0")),
    vx_(params.GetParamValue<double>("vx")),
    vy_(params.GetParamValue<double>("vy")),
    vz_(params.GetParamValue<double>("vz")),
    length_(std::hypot(vx_, vy_, vz_))
{
  OpenSnInvalidArgumentIf(not std::isfinite(r_),
                          "RCCLogicalVolume: r (" + ValueStr(r_) + ") must be finite.");
  OpenSnInvalidArgumentIf(not std::isfinite(x0_) or not std::isfinite(y0_) or
                            not std::isfinite(z0_),
                          "RCCLogicalVolume: x0, y0, and z0 (" + ValueStr(x0_) + ", " +
                            ValueStr(y0_) + ", " + ValueStr(z0_) + ") must be finite.");
  OpenSnInvalidArgumentIf(not std::isfinite(length_) or length_ <= 0.0,
                          "RCCLogicalVolume: The extrusion vector (vx, vy, vz) = (" +
                            ValueStr(vx_) + ", " + ValueStr(vy_) + ", " + ValueStr(vz_) +
                            ") must have a finite, positive length.");
  unit_axis_ = Vector3(vx_ / length_, vy_ / length_, vz_ / length_);
}

bool
RCCLogicalVolume::Inside(const Vector3& point) const
{
  const Vector3 offset = point - Vector3(x0_, y0_, z0_);
  const double axial_distance = offset.Dot(unit_axis_);
  if (axial_distance < 0.0 or axial_distance > length_)
    return false;

  const Vector3 radial = offset.Cross(unit_axis_);
  return radial.Norm() <= r_;
}

bool
RCCLogicalVolume::GetBoundingBox(Vector3& lo, Vector3& hi) const
{
  // Every inside point is within r of a point of the axis segment from (x0, y0, z0) to
  // (x0 + vx, y0 + vy, z0 + vz). The padding covers the rounding in Inside().
  const double half_width = r_ + 1.0e-12 * (r_ + std::abs(x0_) + std::abs(y0_) + std::abs(z0_) +
                                            std::abs(vx_) + std::abs(vy_) + std::abs(vz_));
  lo = Vector3(std::min(x0_, x0_ + vx_) - half_width,
               std::min(y0_, y0_ + vy_) - half_width,
               std::min(z0_, z0_ + vz_) - half_width);
  hi = Vector3(std::max(x0_, x0_ + vx_) + half_width,
               std::max(y0_, y0_ + vy_) + half_width,
               std::max(z0_, z0_ + vz_) + half_width);
  return true;
}

} // namespace opensn
