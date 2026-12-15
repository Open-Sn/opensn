// SPDX-FileCopyrightText: 2025 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#include "python/lib/py_wrappers.h"
#include "framework/field_functions/field_function.h"
#include "framework/field_functions/field_function_grid_based.h"
#include "framework/field_functions/interpolation/ffinterpolation.h"
#include "framework/graphs/graph_partitioner.h"
#include "framework/math/functions/function.h"
#include "framework/math/quadratures/angular/angular_quadrature.h"
#include "framework/materials/multi_group_xs/multi_group_xs.h"
#include "framework/mesh/logical_volume/logical_volume.h"
#include "framework/mesh/mesh/mesh.h"
#include "framework/mesh/mesh_generator/mesh_generator.h"
#include "framework/mesh/surface_mesh/surface_mesh.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/acceleration/discrete_ordinates_keigen_acceleration.h"
#include "modules/linear_boltzmann_solvers/lbs_problem/point_source/point_source.h"
#include "modules/linear_boltzmann_solvers/lbs_problem/volumetric_source/volumetric_source.h"
#include "modules/linear_boltzmann_solvers/response_evaluator/response_evaluator.h"
#include "modules/solver.h"
#include <memory>
#include <stdexcept>
#include <string>

#define TO_PARAMBLOCK(class_name)                                                                  \
  do /* NOLINT(cppcoreguidelines-avoid-do-while) */                                                \
  {                                                                                                \
    if (py::isinstance<class_name>(obj))                                                           \
      return ParameterBlock(                                                                       \
        key, obj.cast<std::shared_ptr<class_name>>()); /* NOLINT(bugprone-macro-parentheses) */    \
  } while (false)

namespace opensn
{

namespace
{

/**
 * Converts a Python object into a ParameterBlock named key. path locates the object in the input
 * for error messages: a dictionary entry adds ".key" and a list element adds "[index]".
 */
ParameterBlock
ToParameterBlock(const std::string& key, const py::object& obj, const std::string& path)
{
  // basic types
  if (py::isinstance<py::bool_>(obj))
  {
    return ParameterBlock(key, obj.cast<bool>());
  }
  if (py::isinstance<py::int_>(obj))
  {
    return ParameterBlock(key, obj.cast<int>());
  }
  if (py::isinstance<py::float_>(obj))
  {
    return ParameterBlock(key, obj.cast<double>());
  }
  if (py::isinstance<py::str>(obj))
  {
    return ParameterBlock(key, obj.cast<std::string>());
  }

  // dictionary (recursive add)
  if (py::isinstance<py::dict>(obj))
  {
    ParameterBlock main(key);
    auto dict_obj = obj.cast<py::dict>();
    for (auto [key, value] : dict_obj)
    {
      const auto name = key.cast<std::string>();
      std::string entry_path = path;
      if (not entry_path.empty())
        entry_path += '.';
      entry_path += name;
      main.AddParameter(ToParameterBlock(name, value.cast<py::object>(), entry_path));
    }
    return main;
  }

  // list or tuple (recursive add)
  if (py::isinstance<py::list>(obj) || py::isinstance<py::tuple>(obj))
  {
    ParameterBlock list(key);
    list.ChangeToArray();
    for (py::handle element : obj)
    {
      std::string index_string = std::to_string(list.GetNumParameters());
      std::string element_path = path;
      element_path += '[';
      element_path += index_string;
      element_path += ']';
      list.AddParameter(ToParameterBlock(index_string, element.cast<py::object>(), element_path));
    }
    return list;
  }

  // check for each class in the OpenSn library
  TO_PARAMBLOCK(AngularQuadrature);
  TO_PARAMBLOCK(FieldFunction);
  TO_PARAMBLOCK(FieldFunctionInterpolation);
  TO_PARAMBLOCK(GraphPartitioner);
  TO_PARAMBLOCK(DiscreteOrdinatesKEigenAcceleration);
  TO_PARAMBLOCK(LogicalVolume);
  TO_PARAMBLOCK(Mesh);
  TO_PARAMBLOCK(MeshGenerator);
  TO_PARAMBLOCK(MultiGroupXS);
  TO_PARAMBLOCK(PointSource);
  TO_PARAMBLOCK(ResponseEvaluator);
  TO_PARAMBLOCK(Problem);
  TO_PARAMBLOCK(Solver);
  TO_PARAMBLOCK(SurfaceMesh);
  TO_PARAMBLOCK(VolumetricSource);
  TO_PARAMBLOCK(VectorSpatialFunction);
  TO_PARAMBLOCK(AngularFluxFunction);
  TO_PARAMBLOCK(AngularFluxTimeFunction);

  throw std::invalid_argument("Parameter \"" + path + "\" has the unsupported Python type " +
                              py::str(py::type::of(obj).attr("__name__")).cast<std::string>() +
                              ".");
}

} // namespace

ParameterBlock
pyobj_to_param_block(const std::string& key,
                     const py::object& obj,
                     const std::optional<std::string>& path)
{
  return ToParameterBlock(key, obj, path.value_or(key));
}

// Translate a Python dictionary into a ParameterBlock
ParameterBlock
kwargs_to_param_block(const py::kwargs& params)
{
  // initialize main parameter dict
  ParameterBlock main;

  // append corresponding parameters to the main
  for (auto [key, value] : params)
  {
    // skip empty keys
    if (key.cast<std::string>().empty())
    {
      continue;
    }

    // recursively add parameters
    main.AddParameter(pyobj_to_param_block(key.cast<std::string>(), value.cast<py::object>()));
  }

  return main;
}

} // namespace opensn
