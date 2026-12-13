// SPDX-FileCopyrightText: 2024 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#include "framework/mesh/logical_volume/boolean_logical_volume.h"
#include "framework/parameters/input_parameters.h"
#include "framework/utils/error.h"

namespace opensn
{

namespace
{

InputParameters
BooleanLogicalVolumeArgumentPair()
{
  InputParameters params;

  params.AddRequiredParameter<bool>(
    "op",
    "Boolean value indicating the volume sense. True means inside, False means "
    "outside");
  params.AddRequiredParameter<std::shared_ptr<LogicalVolume>>("lv", "Logical volume.");

  params.SetErrorOriginScope("BooleanLogicalVolume part");
  return params;
}

} // namespace

InputParameters
BooleanLogicalVolume::GetInputParameters()
{
  InputParameters params = LogicalVolume::GetInputParameters();

  params.AddRequiredParameterArray(
    "parts",
    "Array of entries with required fields \"op\" (boolean: true for inside, false for "
    "outside) and \"lv\" (logical volume).");

  return params;
}

std::shared_ptr<BooleanLogicalVolume>
BooleanLogicalVolume::Create(const ParameterBlock& params)
{
  return CreateObject<BooleanLogicalVolume>("BooleanLogicalVolume", params);
}

BooleanLogicalVolume::BooleanLogicalVolume(const InputParameters& params) : LogicalVolume(params)
{
  const auto& input_parts = params.GetParam("parts");
  input_parts.RequireBlockTypeIs(ParameterBlockType::ARRAY);
  OpenSnInvalidArgumentIf(input_parts.GetNumParameters() == 0,
                          "BooleanLogicalVolume: parts must have at least one entry.");

  for (size_t p = 0; p < input_parts.GetNumParameters(); ++p)
  {
    const auto& part = input_parts.GetParam(p);
    part.RequireBlockTypeIs(ParameterBlockType::BLOCK);

    auto part_params = BooleanLogicalVolumeArgumentPair();

    part_params.AssignParameters(part);

    auto lv = part_params.GetSharedPtrParam<LogicalVolume>("lv", false);
    parts.emplace_back(part_params.GetParamValue<bool>("op"), lv);
  }
}

bool
BooleanLogicalVolume::Inside(const Vector3& point) const
{
  for (const auto& part : parts)
  {
    if (part.first != part.second->Inside(point))
      return false;
  }

  return true;
}

} // namespace opensn
