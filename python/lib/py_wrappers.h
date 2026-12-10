// SPDX-FileCopyrightText: 2025 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#pragma once

#include "framework/parameters/parameter_block.h"
#include "framework/data_types/vector.h"
#include "framework/utils/error.h"
#include <pybind11/pybind11.h>
#include <cstddef>
#include <functional>
#include <unordered_set>
#include <unordered_map>
#include <vector>

namespace py = pybind11;

namespace opensn
{

// Converter

/// Wrap `size` elements at `data` in a read-only Python memoryview (the const overload).
template <typename T>
py::memoryview
make_readonly_memoryview(const T* data, std::size_t size)
{
  // A memoryview rejects a null buffer, which an empty vector may have; point an empty view at a
  // dummy element instead.
  static const T empty_element{};
  const T* buffer = size == 0 ? &empty_element : data;
  return py::memoryview::from_buffer(buffer, {size}, {sizeof(T)});
}

/// Convert a C++ vector to a Python memoryview.
template <typename T>
py::memoryview
convert_vector(const std::vector<T>& vec)
{
  return make_readonly_memoryview(vec.data(), vec.size());
}

/// Convert an OpenSn vector to a Python memoryview.
template <typename T>
py::memoryview
convert_vector(const Vector<T>& vec)
{
  return make_readonly_memoryview(vec.data(), vec.size());
}

// Cast kwargs to ParameterBlock

/// Translate a Python object into a ParameterBlock.
ParameterBlock pyobj_to_param_block(const std::string& key, const py::object& obj);

/// Translate a Python dictionary into a ParameterBlock.
ParameterBlock kwargs_to_param_block(const py::kwargs& params);

// Retrieve arguments from the Python interface

/// Pop an object from kwargs with default value
inline py::object
pop_cast(py::kwargs& kwargs, const std::string& key, const py::object& default_value)
{
  if (kwargs.contains(key.c_str()))
  {
    return kwargs.attr("pop")(key);
  }
  return default_value;
}

/// Pop an object from kwargs and raise error if the key is not found
inline py::object
pop_cast(py::kwargs& kwargs, const std::string& key)
{
  OpenSnRuntimeErrorIf(!kwargs.contains(key.c_str()),
                       "Keyword argument \"" + key + "\" must be provided.");
  return kwargs.attr("pop")(key);
}

/// Extract tuple of arguments
template <typename... Args>
std::tuple<Args...>
extract_args_tuple(py::kwargs& kwargs,
                   const std::vector<std::string>& required_keys,
                   const std::vector<std::pair<std::string, py::object>>& optional_keys =
                     std::vector<std::pair<std::string, py::object>>())
{
  // check size
  OpenSnRuntimeErrorIf(required_keys.size() + optional_keys.size() != sizeof...(Args),
                       "Python binding: The binding lists " +
                         std::to_string(required_keys.size() + optional_keys.size()) +
                         " keyword arguments, but the function takes " +
                         std::to_string(sizeof...(Args)) + ". This is a bug in OpenSn.");
  // initialize retriever
  std::size_t index = 0;
  auto retriever = [&](auto& arg)
  {
    using ArgType = std::decay_t<decltype(arg)>;
    if (index < required_keys.size())
    {
      const std::string& key = required_keys[index];
      arg = pop_cast(kwargs, key).cast<ArgType>();
    }
    else
    {
      const auto& [key, default_val] = optional_keys[index - required_keys.size()];
      arg = pop_cast(kwargs, key, default_val).cast<ArgType>();
    }
    ++index;
  };
  // retrieve keys
  std::tuple<Args...> args;
  std::apply([&](auto&... args) { (retriever(args), ...); }, args);
  // check for orphan keys
  if (!kwargs.empty())
  {
    std::ostringstream err_log;
    err_log << "Unknown keyword argument(s):";
    for (const auto& item : kwargs)
    {
      std::string key = py::str(item.first);
      err_log << " \"" << key << "\"";
    }
    err_log << ".";
    OpenSnRuntimeError(err_log.str());
  }
  return args;
}

/**
 *  \brief Construct an object from kwargs
 *  \details This function template allows construction of a C++ object from Python keyword
 *  arguments (`py::kwargs`), with enforcement of required and optional arguments.
 *  \tparam T The target class type to construct.
 *  \tparam Args The constructor argument types of T.
 *  \param kwargs Python keyword arguments provided from a Pybind11 binding.
 *  \param required_keys List of required argument names (must appear in ``kwargs``).
 *  \param optional_keys List of optional arguments with default values (used if not found in
 *  ``kwargs``).
 *  \note This function is meant to replace the functionality of ``InputParameters``.
 *  \example
 *  // C++ class
 *  class Foo {
 *    public:
 *      Foo(int a, double b, const std::string& name, bool verbose = false);
 *  };
 *
 *  // Pybind11 constructor wrapper
 *  foo.def(
 *    py::init(
 *      [](py::kwargs& params) {
 *        const std::vector<std::string> required_keys = {"a", "b", "name"};
 *        const std::vector<std::pair<std::string, py::object>> optional_keys = {
 *          {"verbose", py::bool_(false)}
 *        };
 *        return construct_from_kwargs<Foo, int, double, std::string, bool>(params, required_keys,
 *                                                                          optional_keys);
 *      }
 *    ),
 *    R"(
 *    Construct ...
 *
 *    Parameters
 *    ----------
 *    a: int
 *        ...
 *    b: float
 *        ...
 *    name: str
 *        ...
 *    verbose: bool, default=False
 *        ...
 *    )"
 *  );
 */
template <class T, typename... Args>
std::shared_ptr<T>
construct_from_kwargs(py::kwargs& kwargs,
                      const std::vector<std::string>& required_keys,
                      const std::vector<std::pair<std::string, py::object>>& optional_keys =
                        std::vector<std::pair<std::string, py::object>>())
{
  std::tuple<Args...> args = extract_args_tuple<Args...>(kwargs, required_keys, optional_keys);
  return std::apply(
    [](auto&&... unpacked_args)
    { return std::make_shared<T>(std::forward<decltype(unpacked_args)>(unpacked_args)...); },
    args);
}

// Module wrappers

/**
 * Bind the pyopensn package: its metadata and every submodule. The Python module and the console,
 * which provides pyopensn as a built-in module, both call this, so inputs import the same names in
 * both.
 *
 * \param finalize What pyopensn.context.Finalize does. The module passes the function that
 *        finalizes its environment. The console passes none, so Finalize does nothing, because the
 *        console finalizes OpenSn after the input ends.
 */
void py_pyopensn(py::module& pyopensn, const std::function<void()>& finalize);

/// Wrap the context components of OpenSn. finalize is what pyopensn.context.Finalize does.
void py_context(py::module& pyopensn, const std::function<void()>& finalize);

/// Wrap the logging functions of OpenSn.
void WrapLog(py::module& module);

/// Wrap the angular quadrature components of OpenSn.
void py_aquad(py::module& pyopensn);
void WrapQuadraturePointPhiTheta(py::module& aquad);
void WrapHarmonicIndices(py::module& aquad);
void WrapQuadrature(py::module& aquad);
void WrapProductQuadrature(py::module& aquad);
void WrapTriangularQuadrature(py::module& aquad);
void WrapCurvilinearProductQuadrature(py::module& aquad);
void WrapSLDFEsqQuadrature(py::module& aquad);
void WrapLebedevQuadrature(py::module& aquad);

/// Wrap the field function components of OpenSn.
void py_ffunc(py::module& pyopensn);
void WrapFieldFunction(py::module& ffunc);
void WrapFieldFunctionGridBased(py::module& ffunc);
void WrapFieldFunctionInterpolation(py::module& ffunc);

#ifdef OPENSN_WITH_PRECICE
/// Wrap the optional preCICE coupling adapter.
void py_coupling(py::module& pyopensn);
void WrapPreciceAdapter(py::module& coupling);
#endif

/// Wrap the logical volume components of OpenSn.
void py_logvol(py::module& pyopensn);
void WrapLogicalVolume(py::module& logvol);

// Wrap the math components of OpenSn
void py_math(py::module& pyopensn);
void WrapYlm(py::module& math);
void WrapVector3(py::module& math);
void WrapFunctors(py::module& math);

/// Wrap the mesh components of OpenSn.
void py_mesh(py::module& pyopensn);
void WrapMesh(py::module& mesh);
void WrapMeshGenerator(py::module& mesh);
void WrapGraphPartitioner(py::module& mesh);

/// Wrap the response components of OpenSn.
void py_response(py::module& pyopensn);
void WrapResEval(py::module& response);

/// Wrap the settings components of OpenSn
void py_settings(py::module& pyopensn);

/// Wrap the solver components of OpenSn (unfinshed).
void py_solver(py::module& pyopensn);
void WrapProblem(py::module& slv);
void WrapSolver(py::module& slv);
void WrapLBS(py::module& slv);
void WrapUncollidedSolver(py::module& slv);
void WrapSteadyState(py::module& slv);
void WrapTransient(py::module& slv);
void WrapNLKEigen(py::module& slv);
void WrapPIteration(py::module& slv);
void WrapDiscreteOrdinatesKEigenAcceleration(py::module& slv);

/// Wrap the source components of OpenSn.
void py_source(py::module& pyopensn);
void WrapPointSource(py::module& src);
void WrapVolumetricSource(py::module& src);

/// Wrap the cross section components of OpenSn.
void py_xs(py::module& pyopensn);
void WrapMultiGroupXS(py::module& xs);

/// Wrap the post-processing components of OpenSn
void py_post(py::module& pyopensn);
void WrapPostprocessors(py::module& post);

} // namespace opensn
