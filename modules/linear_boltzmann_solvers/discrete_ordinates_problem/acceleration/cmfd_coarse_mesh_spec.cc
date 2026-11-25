// SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/acceleration/cmfd_coarse_mesh_spec.h"
#include "framework/logging/log.h"
#include "framework/mesh/logical_volume/logical_volume.h"
#include "framework/mesh/mesh/mesh.h"
#include "framework/parameters/input_parameters.h"
#include "framework/runtime.h"
#include <algorithm>
#include <cmath>
#include <map>
#include <set>
#include <stdexcept>

namespace opensn
{
namespace
{

/**
 * The numbers of an optional array parameter as doubles. Python stores an integer element such as
 * 0 in [0, 1.5] as an integer, so each element is converted on its own.
 */
std::vector<double>
OptionalDoubles(const ParameterBlock& block, const std::string& key, const std::string& context)
{
  std::vector<double> values;
  if (not block.Has(key))
    return values;
  const auto& array = block.GetParam(key);
  if (array.GetType() != ParameterBlockType::ARRAY)
    throw std::invalid_argument(context + " coarse_mesh: \"" + key + "\" must be a list.");
  for (const auto& element : array.GetParameters())
  {
    if (element.GetType() == ParameterBlockType::INTEGER)
      values.push_back(static_cast<double>(element.GetValue().GetIntegerValue()));
    else if (element.GetType() == ParameterBlockType::FLOAT)
      values.push_back(element.GetValue().GetFloatValue());
    else
      throw std::invalid_argument(context + " coarse_mesh: \"" + key + "\" must hold numbers.");
  }
  return values;
}

/// Number of coarse groups the automatic coarse_groups choice targets.
constexpr unsigned int auto_coarse_groups = 16;

/**
 * Largest reactor_lattice shape value. It bounds the edge array of an axis to 128 MiB on every
 * rank, far beyond any lattice of transport cells.
 */
constexpr int max_lattice_cells_per_axis = 1 << 24;

std::vector<double>
BuildUniformEdges(const double origin, const double pitch, const int count)
{
  const auto num_edges = static_cast<std::size_t>(count) + 1;
  std::vector<double> edges(num_edges);
  for (std::size_t i = 0; i < num_edges; ++i)
    edges[i] = origin + static_cast<double>(i) * pitch;
  return edges;
}

} // namespace

void
AddCMFDCoarseMeshParameter(InputParameters& params, const std::string& closing_sentence)
{
  params.AddOptionalParameter(
    "coarse_mesh",
    std::string("local_aggregation"),
    "Coarse mesh. A string selects a type with its defaults, which only \"identity\" and "
    "the aggregation types have, and a dict selects a type with its parameters. The type "
    "\"local_aggregation\" (dict key \"size\", the target number of fine cells per coarse cell, "
    "default 32) builds aggregates within each MPI rank. The type \"global_aggregation\" (key "
    "\"size\") builds connected aggregates that may span ranks. The overlay types assign each "
    "transport cell by its centroid and give one coarse cell per face-connected part of the "
    "transport cells of each region, so an empty region gives none. Their regions are the lattice "
    "cells and axial layers of \"reactor_lattice\" (keys \"origin\" [x, y], \"pitch\" [px, py], "
    "\"shape\" [nx, ny] and optional \"axial_edges\"), the boxes of \"cartesian\" (keys "
    "\"x_edges\", \"y_edges\", \"z_edges\", each optional but not all empty) and the volumes "
    "of \"logical_volumes\" (key \"volumes\"). The type "
    "\"identity\" gives one coarse cell per transport cell and is meant for testing. Coarse "
    "cells may contain several materials. " +
      closing_sentence);
  params.SetParameterTypeMismatchAllowed("coarse_mesh");
}

void
AddCMFDCoarseGroupsParameter(InputParameters& params)
{
  params.AddOptionalParameter(
    "coarse_groups",
    std::string("auto"),
    "Number of coarse energy groups, or \"auto\". The transport groups are split into "
    "consecutive coarse groups of ceil(G / coarse_groups) fine groups each, which may give fewer "
    "coarse groups than requested. The choice \"auto\" keeps every group when G <= 16 and "
    "targets 16 coarse groups otherwise.");
  params.SetParameterTypeMismatchAllowed("coarse_groups");
}

unsigned int
ParseCMFDCoarseGroups(const ParameterBlock& coarse_groups,
                      const unsigned int num_groups,
                      const std::string& context)
{
  const auto Fail = [&context](const std::string& message)
  { throw std::invalid_argument(context + " coarse_groups: " + message); };
  unsigned int target = 0;
  if (coarse_groups.GetType() == ParameterBlockType::STRING)
  {
    if (coarse_groups.GetValue().GetStringValue() != "auto")
      Fail(R"(expected a positive integer or "auto".)");
    target = num_groups <= auto_coarse_groups ? num_groups : auto_coarse_groups;
  }
  else if (coarse_groups.GetType() == ParameterBlockType::INTEGER)
  {
    const auto value = coarse_groups.GetValue().GetIntegerValue();
    if (value < 1)
      Fail("must be at least 1.");
    target = static_cast<unsigned int>(std::min<int64_t>(value, num_groups));
  }
  else
    Fail(R"(expected a positive integer or "auto".)");
  return (num_groups + target - 1) / target;
}

CMFDCoarseMeshSpec
ParseCMFDCoarseMeshSpec(const ParameterBlock& coarse_mesh, const std::string& context)
{
  CMFDCoarseMeshSpec spec;
  const auto Fail = [&context](const std::string& message)
  { throw std::invalid_argument(context + " coarse_mesh: " + message); };

  if (coarse_mesh.GetType() == ParameterBlockType::STRING)
    spec.type = coarse_mesh.GetValue().GetStringValue();
  else if (coarse_mesh.GetType() == ParameterBlockType::BLOCK)
  {
    if (not coarse_mesh.Has("type"))
      Fail("a dict needs a \"type\" key.");
    spec.type = coarse_mesh.GetParamValue<std::string>("type");
  }
  else
    Fail("expected a string or a dict.");

  const std::map<std::string, std::set<std::string>> allowed_keys = {
    {"identity", {"type"}},
    {"local_aggregation", {"type", "size"}},
    {"global_aggregation", {"type", "size"}},
    {"reactor_lattice", {"type", "origin", "pitch", "shape", "axial_edges"}},
    {"cartesian", {"type", "x_edges", "y_edges", "z_edges"}},
    {"logical_volumes", {"type", "volumes"}}};
  const auto allowed = allowed_keys.find(spec.type);
  if (allowed == allowed_keys.end())
    Fail("unknown type \"" + spec.type +
         "\". Valid types are identity, local_aggregation, global_aggregation, "
         "reactor_lattice, cartesian, and logical_volumes.");

  if (coarse_mesh.GetType() == ParameterBlockType::BLOCK)
  {
    for (const auto& entry : coarse_mesh.GetParameters())
      if (allowed->second.count(entry.GetName()) == 0)
        Fail("type \"" + spec.type + "\" does not take the key \"" + entry.GetName() + "\".");
    if (coarse_mesh.Has("size"))
      spec.size = coarse_mesh.GetParamValue<int>("size");
    spec.x_edges = OptionalDoubles(coarse_mesh, "x_edges", context);
    spec.y_edges = OptionalDoubles(coarse_mesh, "y_edges", context);
    spec.z_edges = OptionalDoubles(coarse_mesh, "z_edges", context);
    spec.lattice_origin = OptionalDoubles(coarse_mesh, "origin", context);
    spec.lattice_pitch = OptionalDoubles(coarse_mesh, "pitch", context);
    spec.lattice_axial_edges = OptionalDoubles(coarse_mesh, "axial_edges", context);
    if (coarse_mesh.Has("shape"))
      spec.lattice_shape = coarse_mesh.GetParamVectorValue<int>("shape");
    if (coarse_mesh.Has("volumes"))
      spec.logical_volumes =
        coarse_mesh.GetParamVectorValue<std::shared_ptr<LogicalVolume>>("volumes");
    if (spec.type == "reactor_lattice" and
        (spec.lattice_origin.empty() or spec.lattice_pitch.empty() or spec.lattice_shape.empty()))
      Fail(R"(type "reactor_lattice" needs "origin", "pitch", and "shape".)");
    if (spec.type == "logical_volumes" and spec.logical_volumes.empty())
      Fail(R"(type "logical_volumes" needs a nonempty "volumes" list.)");
    if (spec.type == "cartesian" and spec.x_edges.empty() and spec.y_edges.empty() and
        spec.z_edges.empty())
      Fail(R"(type "cartesian" needs at least one of "x_edges", "y_edges", "z_edges".)");
  }
  else if (spec.type == "reactor_lattice" or spec.type == "cartesian" or
           spec.type == "logical_volumes")
    Fail("type \"" + spec.type + "\" needs a dict with its geometry.");

  if (spec.size < 1)
    Fail("the aggregation \"size\" must be at least 1.");
  return spec;
}

void
CheckCMFDCoarseMeshSpec(const CMFDCoarseMeshSpec& spec,
                        const std::string& name,
                        std::vector<std::string>& errors)
{
  const auto Message =
    [&name](const std::string& before, const std::string& edge_name, const std::string& after)
  {
    std::string message(name);
    message += before;
    message += edge_name;
    message += after;
    return message;
  };
  const auto CheckEdges = [&](const std::vector<double>& edges, const std::string& edge_name)
  {
    if (edges.empty())
      return;
    if (edges.size() < 2)
    {
      errors.push_back(Message(" requires at least two ", edge_name, " values."));
      return;
    }
    for (std::size_t i = 0; i < edges.size(); ++i)
    {
      if (not std::isfinite(edges[i]))
      {
        errors.push_back(Message(" requires finite ", edge_name, " values."));
        return;
      }
      if (i > 0 and edges[i] <= edges[i - 1])
      {
        errors.push_back(Message(" requires strictly increasing ", edge_name, "."));
        return;
      }
    }
  };
  if (spec.type == "cartesian")
  {
    CheckEdges(spec.x_edges, "x_edges");
    CheckEdges(spec.y_edges, "y_edges");
    CheckEdges(spec.z_edges, "z_edges");
  }
  else if (spec.type == "reactor_lattice")
  {
    if (spec.lattice_origin.size() != 2)
      errors.emplace_back(name + " requires two reactor_lattice origin values (x and y).");
    if (spec.lattice_pitch.size() != 2 or
        std::any_of(spec.lattice_pitch.begin(),
                    spec.lattice_pitch.end(),
                    [](const double value) { return not std::isfinite(value) or value <= 0.0; }))
      errors.emplace_back(name + " requires two finite positive reactor_lattice pitches.");
    if (spec.lattice_shape.size() != 2 or std::any_of(spec.lattice_shape.begin(),
                                                      spec.lattice_shape.end(),
                                                      [](const int value) { return value <= 0; }))
      errors.emplace_back(name + " requires two positive reactor_lattice shape values.");
    // Each shape value sets the length of an edge array that every rank builds, so it is bounded.
    // Lattice cells may be empty, so the bound is not tied to the number of transport cells.
    if (std::any_of(spec.lattice_shape.begin(),
                    spec.lattice_shape.end(),
                    [](const int value) { return value > max_lattice_cells_per_axis; }))
      errors.emplace_back(name + " reactor_lattice shape values must not exceed " +
                          std::to_string(max_lattice_cells_per_axis) + ".");
    if (std::any_of(spec.lattice_origin.begin(),
                    spec.lattice_origin.end(),
                    [](const double value) { return not std::isfinite(value); }))
      errors.emplace_back(name + " requires finite reactor_lattice origin values.");
    if (spec.lattice_origin.size() == 2 and spec.lattice_pitch.size() == 2 and
        spec.lattice_shape.size() == 2)
      for (std::size_t d = 0; d < 2; ++d)
        if (not std::isfinite(spec.lattice_origin[d] +
                              spec.lattice_pitch[d] * static_cast<double>(spec.lattice_shape[d])))
          errors.emplace_back(name + " reactor_lattice extent must be finite.");
    CheckEdges(spec.lattice_axial_edges, "reactor_lattice axial_edges");
  }
}

CMFDCoarseMesh
BuildCMFDCoarseMesh(const CMFDCoarseMeshSpec& spec, const Mesh& grid, const std::string& log_prefix)
{
  CMFDCoarseMesh coarse_mesh;
  if (spec.type == "identity")
    coarse_mesh = CMFDCoarseMesh::BuildIdentity(grid);
  else if (spec.type == "local_aggregation")
    coarse_mesh = CMFDCoarseMesh::BuildLocalAggregation(grid, spec.size, true);
  else if (spec.type == "global_aggregation")
    coarse_mesh = CMFDCoarseMesh::BuildGlobalAggregation(grid, spec.size, true);
  else if (spec.type == "logical_volumes")
    coarse_mesh = CMFDCoarseMesh::BuildLogicalVolumeOverlay(grid, spec.logical_volumes);
  else if (spec.type == "cartesian")
    coarse_mesh =
      CMFDCoarseMesh::BuildCartesianOverlay(grid, spec.x_edges, spec.y_edges, spec.z_edges);
  else if (spec.type == "reactor_lattice")
    coarse_mesh = CMFDCoarseMesh::BuildCartesianOverlay(
      grid,
      BuildUniformEdges(
        spec.lattice_origin.at(0), spec.lattice_pitch.at(0), spec.lattice_shape.at(0)),
      BuildUniformEdges(
        spec.lattice_origin.at(1), spec.lattice_pitch.at(1), spec.lattice_shape.at(1)),
      spec.lattice_axial_edges);
  else
    throw std::logic_error("Unknown coarse mesh type " + spec.type + ".");

  if (const auto& diagnostics = coarse_mesh.OverlayDiagnostics())
  {
    const double area_fraction = diagnostics->interface_area > 0.0
                                   ? diagnostics->nonconforming_area / diagnostics->interface_area
                                   : 0.0;
    log.Log() << log_prefix << " overlay: " << coarse_mesh.NumGlobalCells() << " coarse cells. "
              << diagnostics->num_nonconforming_faces << " of " << diagnostics->num_interface_faces
              << " coarse-interface fine faces do not lie on an overlay plane (area fraction "
              << area_fraction << ").";
    if (diagnostics->num_thin_intervals > 0)
      log.Log0Warning() << log_prefix << " overlay has " << diagnostics->num_thin_intervals
                        << " occupied intervals narrower than "
                        << CMFDCoarseMesh::overlay_sliver_fraction
                        << " of the median occupied width of their axis (smallest ratio "
                        << diagnostics->min_interval_width_ratio
                        << "). Thin coarse cells give poorly scaled coarse-operator rows.";
  }
  return coarse_mesh;
}

} // namespace opensn
