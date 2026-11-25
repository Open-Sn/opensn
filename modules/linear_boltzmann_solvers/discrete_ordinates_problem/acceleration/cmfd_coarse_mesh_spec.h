// SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#pragma once

#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/acceleration/cmfd_coarse_mesh.h"
#include <memory>
#include <string>
#include <vector>

namespace opensn
{
class InputParameters;
class LogicalVolume;
class Mesh;
class ParameterBlock;

/// A coarse mesh selected by the `coarse_mesh` parameter of a coarse-mesh accelerator.
struct CMFDCoarseMeshSpec
{
  /// One of identity, local_aggregation, global_aggregation, reactor_lattice, cartesian, or
  /// logical_volumes.
  std::string type;
  /// Target fine cells per coarse cell of an aggregation.
  int size = 32;
  std::vector<double> x_edges;
  std::vector<double> y_edges;
  std::vector<double> z_edges;
  std::vector<std::shared_ptr<LogicalVolume>> logical_volumes;
  std::vector<double> lattice_origin;
  std::vector<double> lattice_pitch;
  std::vector<int> lattice_shape;
  std::vector<double> lattice_axial_edges;
};

/**
 * Adds the `coarse_mesh` parameter, a string or a dict, with default "local_aggregation".
 * `closing_sentence` ends the parameter description, for what the accelerator does with the
 * coarse cells.
 */
void AddCMFDCoarseMeshParameter(InputParameters& params, const std::string& closing_sentence);

/**
 * Parses the `coarse_mesh` parameter block. Throws std::invalid_argument, prefixed by `context`, on
 * input that does not match the schema of the selected type. Range checks that need no parsing are
 * in CheckCMFDCoarseMeshSpec.
 */
CMFDCoarseMeshSpec ParseCMFDCoarseMeshSpec(const ParameterBlock& coarse_mesh,
                                           const std::string& context);

/// Appends one message, prefixed by `name`, for each invalid edge, lattice or size value.
void CheckCMFDCoarseMeshSpec(const CMFDCoarseMeshSpec& spec,
                             const std::string& name,
                             std::vector<std::string>& errors);

/**
 * Adds the `coarse_groups` parameter, a positive integer or "auto" (the default). The transport
 * groups are split into consecutive coarse groups of ceil(G / coarse_groups) groups each.
 */
void AddCMFDCoarseGroupsParameter(InputParameters& params);

/**
 * Returns the number of transport groups per coarse group for the `coarse_groups` parameter
 * block: all groups when "auto" and G <= 16, otherwise ceil(G / target) for a target of 16 or of
 * the given integer. Throws std::invalid_argument, prefixed by `context`, on any other value.
 */
unsigned int ParseCMFDCoarseGroups(const ParameterBlock& coarse_groups,
                                   unsigned int num_groups,
                                   const std::string& context);

/**
 * Builds the coarse mesh of a specification and logs the overlay diagnostics of the Cartesian and
 * reactor-lattice types, prefixed by `log_prefix`. Collective.
 */
CMFDCoarseMesh BuildCMFDCoarseMesh(const CMFDCoarseMeshSpec& spec,
                                   const Mesh& grid,
                                   const std::string& log_prefix);

} // namespace opensn
