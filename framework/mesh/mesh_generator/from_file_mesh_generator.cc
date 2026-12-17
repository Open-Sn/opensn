// SPDX-FileCopyrightText: 2024 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#include "framework/mesh/mesh_generator/from_file_mesh_generator.h"
#include "framework/mesh/unpartitioned_mesh/unpartitioned_mesh.h"
#include "framework/parameters/input_parameters.h"
#include "framework/runtime.h"
#include "framework/logging/log.h"
#include "framework/mesh/io/mesh_io.h"
#include "framework/utils/utils.h"
#include "framework/utils/error.h"
#include <cmath>
#include <filesystem>

namespace opensn
{

FromFileMeshGenerator::FromFileMeshGenerator(const InputParameters& params)
  : MeshGenerator(params),
    filename_(params.GetParamValue<std::string>("filename")),
    scale_(params.GetParamValue<double>("scale")),
    block_id_fieldname_(params.GetParamValue<std::string>("block_id_fieldname")),
    boundary_id_fieldname_(params.GetParamValue<std::string>("boundary_id_fieldname")),
    coord_sys_(params.GetParamValue<std::string>("coord_sys") == "cartesian"     ? CARTESIAN
               : params.GetParamValue<std::string>("coord_sys") == "cylindrical" ? CYLINDRICAL
                                                                                 : SPHERICAL)
{
  OpenSnInvalidArgumentIf(not std::isfinite(scale_) or scale_ <= 0.0,
                          "FromFileMeshGenerator: scale must be positive and finite.");
}

std::shared_ptr<UnpartitionedMesh>
FromFileMeshGenerator::GenerateUnpartitionedMesh(std::shared_ptr<UnpartitionedMesh> input_umesh)
{
  if (input_umesh != nullptr)
    throw std::invalid_argument("FromFileMeshGenerator can not be preceded by another "
                                "mesh generator because it cannot process an input mesh");

  UnpartitionedMesh::Options options;
  options.file_name = filename_;
  options.block_id_fieldname = block_id_fieldname_;
  options.boundary_id_fieldname = boundary_id_fieldname_;

  const std::filesystem::path filepath(filename_);
  const bool is_directory = std::filesystem::is_directory(filepath);
  if (not is_directory)
    AssertReadableFile(filename_);

  log.Log() << "FromFileMeshGenerator: Generating UnpartitionedMesh";
  // OpenFOAM case directories may have file-like names, for example "channel.case".
  const std::string extension = is_directory ? "" : filepath.extension().string();

  std::shared_ptr<UnpartitionedMesh> umesh;
  if (extension == ".obj")
    umesh = MeshIO::FromOBJ(options);
  else if (extension == ".msh")
    umesh = MeshIO::FromGmsh(options);
  else if (extension == ".e")
    umesh = MeshIO::FromExodusII(options);
  else if (extension == ".vtu")
    umesh = MeshIO::FromVTU(options);
  else if (extension == ".pvtu")
    umesh = MeshIO::FromPVTU(options);
  else if (extension == ".case")
    umesh = MeshIO::FromEnsightGold(options);
  else if (is_directory
           // Contains boundary patch information.
           && std::filesystem::exists(filepath / "constant/polyMesh/boundary")
           // Contains information for the general mesh
           && std::filesystem::exists(filepath / "constant/polyMesh/faces") &&
           std::filesystem::exists(filepath / "constant/polyMesh/neighbour") &&
           std::filesystem::exists(filepath / "constant/polyMesh/owner") &&
           std::filesystem::exists(filepath / "constant/polyMesh/points"))
    umesh = MeshIO::FromOpenFOAM(options);
  else if (is_directory)
    throw std::invalid_argument(
      "Expected an OpenFOAM case directory containing constant/polyMesh with the boundary, "
      "faces, neighbour, owner and points files. Received '" +
      filename_ + "'.");
  else
    throw std::invalid_argument("Unsupported file type \"" + extension +
                                "\". Supported types limited to "
                                ".obj, .msh, .e, .vtu, .pvtu, .case.");

  umesh->Scale(scale_);
  umesh->SetCoordinateSystem(coord_sys_);
  return umesh;
}

InputParameters
FromFileMeshGenerator::GetInputParameters()
{
  InputParameters params = MeshGenerator::GetInputParameters();

  params.AddRequiredParameter<std::string>("filename", "Path to the file.");
  params.AddOptionalParameter(
    "scale",
    1.0,
    "Factor by which every coordinate of the mesh is multiplied after it is read. The scaled "
    "coordinates must be in the length unit of the cross sections. For example, use 0.1 for a mesh "
    "in millimeters with cross sections in 1/cm. Must be positive and finite.");
  params.AddOptionalParameter("block_id_fieldname",
                              "BlockID",
                              "The name of the field storing cell block/material ids. Only really "
                              "used for .vtu, .pvtu and .e files.");
  params.AddOptionalParameter(
    "boundary_id_fieldname", "", "The name of the field storing boundary-ids");

  params.AddOptionalParameter("coord_sys", "cartesian", "The coordinate system of the mesh.");
  params.ConstrainParameterRange(
    "coord_sys", AllowableRangeList::New({"cartesian", "cylindrical", "spherical"}));

  return params;
}

std::shared_ptr<FromFileMeshGenerator>
FromFileMeshGenerator::Create(const ParameterBlock& params)
{
  return CreateObject<FromFileMeshGenerator>("FromFileMeshGenerator", params);
}

} // namespace opensn
