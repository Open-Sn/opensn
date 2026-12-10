// SPDX-FileCopyrightText: 2024 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#include "framework/mesh/logical_volume/rpp_logical_volume.h"
#include "framework/parameters/input_parameters.h"
#include "framework/utils/error.h"
#include <cmath>
#include <limits>

namespace opensn
{

InputParameters
RPPLogicalVolume::GetInputParameters()
{
  InputParameters params = LogicalVolume::GetInputParameters();

  params.AddOptionalParameter("xmin", 0.0, "X-min of the volume");
  params.AddOptionalParameter("xmax", 1.0, "X-max of the volume");
  params.AddOptionalParameter("ymin", 0.0, "Y-min of the volume");
  params.AddOptionalParameter("ymax", 1.0, "Y-max of the volume");
  params.AddOptionalParameter("zmin", 0.0, "Z-min of the volume");
  params.AddOptionalParameter("zmax", 1.0, "Z-max of the volume");

  params.AddOptionalParameter("infx", false, "Flag, when true, will ignore xmin and xmax.");
  params.AddOptionalParameter("infy", false, "Flag, when true, will ignore ymin and ymax.");
  params.AddOptionalParameter("infz", false, "Flag, when true, will ignore zmin and zmax.");

  return params;
}

std::shared_ptr<RPPLogicalVolume>
RPPLogicalVolume::Create(const ParameterBlock& params)
{
  return CreateObject<RPPLogicalVolume>("RPPLogicalVolume", params);
}

RPPLogicalVolume::RPPLogicalVolume(const InputParameters& params)
  : LogicalVolume(params),
    xmin_(params.GetParamValue<double>("xmin")),
    xmax_(params.GetParamValue<double>("xmax")),
    ymin_(params.GetParamValue<double>("ymin")),
    ymax_(params.GetParamValue<double>("ymax")),
    zmin_(params.GetParamValue<double>("zmin")),
    zmax_(params.GetParamValue<double>("zmax")),
    infx_(params.GetParamValue<bool>("infx")),
    infy_(params.GetParamValue<bool>("infy")),
    infz_(params.GetParamValue<bool>("infz"))
{
  OpenSnInvalidArgumentIf(not infx_ and (std::isnan(xmin_) or std::isnan(xmax_)),
                          "RPPLogicalVolume: xmin and xmax must not be NaN.");
  OpenSnInvalidArgumentIf(not infy_ and (std::isnan(ymin_) or std::isnan(ymax_)),
                          "RPPLogicalVolume: ymin and ymax must not be NaN.");
  OpenSnInvalidArgumentIf(not infz_ and (std::isnan(zmin_) or std::isnan(zmax_)),
                          "RPPLogicalVolume: zmin and zmax must not be NaN.");
  // An inverted range (e.g. xmin > xmax) silently defines an empty volume rather than the
  // swapped range a typo would suggest -- reject it.
  OpenSnInvalidArgumentIf(not infx_ and xmin_ > xmax_,
                          "RPPLogicalVolume: xmin (" + ValueStr(xmin_) +
                            ") must not be greater than xmax (" + ValueStr(xmax_) + ").");
  OpenSnInvalidArgumentIf(not infy_ and ymin_ > ymax_,
                          "RPPLogicalVolume: ymin (" + ValueStr(ymin_) +
                            ") must not be greater than ymax (" + ValueStr(ymax_) + ").");
  OpenSnInvalidArgumentIf(not infz_ and zmin_ > zmax_,
                          "RPPLogicalVolume: zmin (" + ValueStr(zmin_) +
                            ") must not be greater than zmax (" + ValueStr(zmax_) + ").");
}

bool
RPPLogicalVolume::Inside(const Vector3& point) const
{
  constexpr std::array<bool, 6> true_condition = {true, true, true, true, true, true};
  std::array<bool, 6> condition = {false, false, false, false, false, false};

  if (point.x <= xmax_ or infx_)
    condition[XMAX] = true;
  if (point.x >= xmin_ or infx_)
    condition[XMIN] = true;
  if (point.y <= ymax_ or infy_)
    condition[YMAX] = true;
  if (point.y >= ymin_ or infy_)
    condition[YMIN] = true;
  if (point.z <= zmax_ or infz_)
    condition[ZMAX] = true;
  if (point.z >= zmin_ or infz_)
    condition[ZMIN] = true;

  return condition == true_condition;
}

bool
RPPLogicalVolume::GetBoundingBox(Vector3& lo, Vector3& hi) const
{
  constexpr double inf = std::numeric_limits<double>::infinity();
  lo = Vector3(infx_ ? -inf : xmin_, infy_ ? -inf : ymin_, infz_ ? -inf : zmin_);
  hi = Vector3(infx_ ? inf : xmax_, infy_ ? inf : ymax_, infz_ ? inf : zmax_);
  return true;
}

} // namespace opensn
