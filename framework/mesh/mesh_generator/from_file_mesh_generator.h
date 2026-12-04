// SPDX-FileCopyrightText: 2024 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#pragma once

#include "framework/mesh/mesh_generator/mesh_generator.h"

namespace opensn
{

class FromFileMeshGenerator : public MeshGenerator
{
public:
  explicit FromFileMeshGenerator(const InputParameters& params);

  std::shared_ptr<UnpartitionedMesh>
  GenerateUnpartitionedMesh(std::shared_ptr<UnpartitionedMesh> input_umesh) override;

protected:
  const std::string filename_;
  const double scale_;
  const std::string block_id_fieldname_;
  const std::string boundary_id_fieldname_;
  const CoordinateSystemType coord_sys_;

public:
  static InputParameters GetInputParameters();
  static std::shared_ptr<FromFileMeshGenerator> Create(const ParameterBlock& params);
};

} // namespace opensn
