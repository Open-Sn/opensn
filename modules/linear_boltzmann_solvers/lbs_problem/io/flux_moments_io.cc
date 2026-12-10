// SPDX-FileCopyrightText: 2024 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#include "modules/linear_boltzmann_solvers/lbs_problem/io/lbs_problem_io.h"
#include "modules/linear_boltzmann_solvers/lbs_problem/lbs_problem.h"
#include "framework/logging/log.h"
#include "framework/runtime.h"
#include "framework/mesh/mesh/mesh.h"
#include "framework/utils/collective_error.h"
#include "framework/utils/error.h"
#include "framework/utils/hdf_utils.h"
#include <algorithm>
#include <cmath>
#include <limits>
#include <unordered_set>

namespace opensn
{

void
LBSSolverIO::WriteFluxMoments(
  LBSProblem& lbs_problem,
  const std::string& file_base,
  std::optional<const std::reference_wrapper<std::vector<double>>> opt_src,
  FluxSolutionRole role,
  AdjointFluxOrientation orientation)
{
  const std::span<const double> src = opt_src.has_value()
                                        ? std::span<const double>(opt_src.value().get())
                                        : std::as_const(lbs_problem).GetPhiNewLocal().Data();

  if (role == FluxSolutionRole::UNSPECIFIED and not opt_src.has_value())
    role = lbs_problem.IsAdjoint() ? FluxSolutionRole::ADJOINT : FluxSolutionRole::FORWARD;
  if (orientation == AdjointFluxOrientation::UNSPECIFIED and not opt_src.has_value())
    orientation = not lbs_problem.IsAdjoint()
                    ? AdjointFluxOrientation::UNSPECIFIED
                    : (lbs_problem.IsAdjointSolutionReoriented() ? AdjointFluxOrientation::PHYSICAL
                                                                 : AdjointFluxOrientation::SOLVER);
  OpenSnInvalidArgumentIf(
    (role == FluxSolutionRole::ADJOINT) != (orientation != AdjointFluxOrientation::UNSPECIFIED),
    lbs_problem.GetName() +
      ": An adjoint flux file must specify its orientation, while a non-adjoint file must not.");

  log.Log() << "Writing flux moments to " << file_base;

  const auto& grid = lbs_problem.GetGrid();
  const auto& discretization = lbs_problem.GetSpatialDiscretization();
  const auto& transport_views = lbs_problem.GetCellTransportViews();

  auto num_moments = lbs_problem.GetNumMoments();
  auto num_groups = lbs_problem.GetNumGroups();
  auto num_local_cells = grid->GetLocalCellCount();
  auto num_local_nodes = discretization.GetNumLocalNodes();
  auto num_local_dofs = num_local_nodes * num_moments * num_groups;
  OpenSnLogicalErrorIf(src.size() != num_local_dofs,
                       lbs_problem.GetName() + ": The flux-moment vector on rank " +
                         std::to_string(opensn::mpi_comm.rank()) + " has " +
                         std::to_string(src.size()) + " values. Expected " +
                         std::to_string(num_local_dofs) + " local flux moments.");

  // Open file only after the arguments are validated, since H5F_ACC_TRUNC discards existing data
  std::string file_name = file_base + std::to_string(opensn::mpi_comm.rank()) + ".h5";
  const H5FileHandle file(H5Fcreate(file_name.c_str(), H5F_ACC_TRUNC, H5P_DEFAULT, H5P_DEFAULT));
  OpenSnLogicalErrorIf(file.Id() < 0,
                       lbs_problem.GetName() + ": Failed to create \"" + file_name + "\".");

  // Write number of moments and groups to the root of the h5 file
  bool success = true;
  success &= H5CreateAttribute(file.Id(), "num_moments", num_moments);
  success &= H5CreateAttribute(file.Id(), "num_groups", num_groups);
  success &= H5CreateAttribute(file.Id(), "solution_role", static_cast<unsigned int>(role));
  success &=
    H5CreateAttribute(file.Id(), "adjoint_orientation", static_cast<unsigned int>(orientation));

  std::vector<uint64_t> cell_ids, num_cell_nodes;
  cell_ids.reserve(num_local_cells);
  num_cell_nodes.reserve(num_local_cells);

  std::vector<double> nodes_x, nodes_y, nodes_z;
  nodes_x.reserve(num_local_nodes);
  nodes_y.reserve(num_local_nodes);
  nodes_z.reserve(num_local_nodes);
  // Loop through mesh nodes and store data
  for (const auto& cell : grid->GetLocalCells())
  {
    cell_ids.push_back(cell->global_id);
    num_cell_nodes.push_back(discretization.GetCellNumNodes(*cell));

    const auto& nodes = discretization.GetCellNodeLocations(*cell);
    for (const auto& node : nodes)
    {
      nodes_x.push_back(node.x);
      nodes_y.push_back(node.y);
      nodes_z.push_back(node.z);
    }
  }

  // Write mesh data to h5 inside the mesh group
  success &= H5CreateGroup(file.Id(), "mesh");
  success &= H5CreateAttribute(file.Id(), "mesh/num_local_cells", num_local_cells);
  success &= H5CreateAttribute(file.Id(), "mesh/num_local_nodes", num_local_nodes);
  success &= H5WriteDataset1D(file.Id(), "mesh/cell_ids", cell_ids);
  success &= H5WriteDataset1D(file.Id(), "mesh/num_cell_nodes", num_cell_nodes);
  success &= H5WriteDataset1D(file.Id(), "mesh/nodes_x", nodes_x);
  success &= H5WriteDataset1D(file.Id(), "mesh/nodes_y", nodes_y);
  success &= H5WriteDataset1D(file.Id(), "mesh/nodes_z", nodes_z);

  // Loop through dof and store flux values
  std::vector<double> values;
  values.reserve(num_local_dofs);
  for (const auto& cell : grid->GetLocalCells())
  {
    const auto& transport_view = transport_views[cell->local_id];
    for (uint64_t i = 0; i < discretization.GetCellNumNodes(*cell); ++i)
      for (unsigned int m = 0; m < num_moments; ++m)
        for (unsigned int g = 0; g < num_groups; ++g)
          values.push_back(src[transport_view.MapDOF(i, m, g)]);
  }

  // Write flux values to h5 and close file
  success &= H5WriteDataset1D(file.Id(), "values", values);
  success = success and H5Fflush(file.Id(), H5F_SCOPE_LOCAL) >= 0;
  OpenSnLogicalErrorIf(not success,
                       lbs_problem.GetName() + ": Failed to write \"" + file_name + "\" on rank " +
                         std::to_string(opensn::mpi_comm.rank()) + ".");
}

LBSSolverIO::FileMeshNodes
LBSSolverIO::ReadFileMeshNodes(const hid_t file,
                               const std::string& file_name,
                               const Mesh& grid,
                               const SpatialDiscretization& discretization)
{
  const std::string file_context = "File \"" + file_name + "\"";
  uint64_t num_cells = 0;
  uint64_t num_nodes = 0;
  OpenSnLogicalErrorIf(not H5ReadAttribute(file, "mesh/num_local_cells", num_cells) or
                         not H5ReadAttribute(file, "mesh/num_local_nodes", num_nodes),
                       file_context + ": Failed to read the attributes \"mesh/num_local_cells\" "
                                      "and \"mesh/num_local_nodes\".");

  FileMeshNodes mesh;
  std::vector<uint64_t> num_cell_nodes;
  std::vector<double> nodes_x, nodes_y, nodes_z;
  OpenSnLogicalErrorIf(
    not H5ReadDataset1D<uint64_t>(file, "mesh/cell_ids", mesh.cell_ids) or
      not H5ReadDataset1D<uint64_t>(file, "mesh/num_cell_nodes", num_cell_nodes) or
      not H5ReadDataset1D<double>(file, "mesh/nodes_x", nodes_x) or
      not H5ReadDataset1D<double>(file, "mesh/nodes_y", nodes_y) or
      not H5ReadDataset1D<double>(file, "mesh/nodes_z", nodes_z),
    file_context + ": Failed to read the datasets \"mesh/cell_ids\", \"mesh/num_cell_nodes\", "
                   "and the node coordinates.");
  OpenSnLogicalErrorIf(mesh.cell_ids.size() != num_cells or num_cell_nodes.size() != num_cells,
                       file_context +
                         ": The datasets \"mesh/cell_ids\" and "
                         "\"mesh/num_cell_nodes\" do not have the " +
                         std::to_string(num_cells) + " cells of \"mesh/num_local_cells\".");
  OpenSnLogicalErrorIf(nodes_x.size() != num_nodes or nodes_y.size() != num_nodes or
                         nodes_z.size() != num_nodes,
                       file_context + ": The node coordinates do not have the " +
                         std::to_string(num_nodes) + " nodes of \"mesh/num_local_nodes\".");

  std::unordered_set<uint64_t> seen_cells;
  mesh.node_maps.resize(num_cells);
  uint64_t offset = 0;
  for (uint64_t c = 0; c < num_cells; ++c)
  {
    const auto cell_global_id = mesh.cell_ids[c];
    OpenSnLogicalErrorIf(not grid.IsCellLocal(cell_global_id),
                         file_context + ": Cell " + std::to_string(cell_global_id) +
                           " is not a local cell of this rank. Files must be read with the rank "
                           "count and partition that wrote them.");
    OpenSnLogicalErrorIf(not seen_cells.insert(cell_global_id).second,
                         file_context + ": Cell " + std::to_string(cell_global_id) +
                           " appears more than once.");

    const auto& nodes = discretization.GetCellNodeLocations(grid.GetGlobalCell(cell_global_id));
    OpenSnLogicalErrorIf(num_cell_nodes[c] != nodes.size(),
                         file_context + ": Cell " + std::to_string(cell_global_id) + " has " +
                           std::to_string(num_cell_nodes[c]) + " nodes, but " +
                           std::to_string(nodes.size()) + " in the problem.");
    OpenSnLogicalErrorIf(offset + nodes.size() > num_nodes,
                         file_context + ": The cells have more nodes than the " +
                           std::to_string(num_nodes) + " of \"mesh/num_local_nodes\".");

    // Match each file node to a distinct local node at the same location.
    auto& node_map = mesh.node_maps[c];
    std::vector<bool> matched(nodes.size(), false);
    for (size_t n = 0; n < nodes.size(); ++n)
    {
      const Vector3 file_node(nodes_x[offset + n], nodes_y[offset + n], nodes_z[offset + n]);
      size_t m = 0;
      while (m < nodes.size())
      {
        const auto coordinate_scale = std::max({1.0,
                                                std::abs(file_node.x),
                                                std::abs(file_node.y),
                                                std::abs(file_node.z),
                                                std::abs(nodes[m].x),
                                                std::abs(nodes[m].y),
                                                std::abs(nodes[m].z)});
        const auto tolerance = 64.0 * std::numeric_limits<double>::epsilon() * coordinate_scale;
        if (not matched[m] and (nodes[m] - file_node).NormSquare() <= tolerance * tolerance)
          break;
        ++m;
      }
      OpenSnLogicalErrorIf(m == nodes.size(),
                           file_context + ": Node " + std::to_string(n) + " of cell " +
                             std::to_string(cell_global_id) +
                             " does not match a node location of the problem.");
      matched[m] = true;
      node_map.push_back(m);
    }
    offset += nodes.size();
  }
  OpenSnLogicalErrorIf(offset != num_nodes,
                       file_context + ": The cells have fewer nodes than the " +
                         std::to_string(num_nodes) + " of \"mesh/num_local_nodes\".");

  return mesh;
}

AdjointFluxOrientation
LBSSolverIO::ReadFluxMoments(LBSProblem& lbs_problem,
                             const std::string& file_base,
                             bool single_file,
                             std::optional<std::reference_wrapper<std::vector<double>>> opt_dest,
                             FluxSolutionRole expected_role,
                             AdjointFluxOrientation expected_orientation)
{
  // A file holds the cells of one rank, and the ranks own disjoint cells, so a single file can only
  // be read by a serial run.
  OpenSnInvalidArgumentIf(single_file and opensn::mpi_comm.size() > 1,
                          lbs_problem.GetName() +
                            ": Reading flux moments from a single file requires a serial run. A "
                            "multi-rank run must read one file per rank.");

  const auto file_name =
    file_base + (single_file ? "" : std::to_string(opensn::mpi_comm.rank())) + ".h5";
  const std::string file_context = "Flux-moment file \"" + file_name + "\"";

  log.Log() << "Reading flux moments from " << file_base;

  // Each rank validates its own file; a failure on any rank is raised on every rank. The result is
  // published only after the whole file has been validated.
  std::vector<double> result;
  auto recorded_orientation = AdjointFluxOrientation::UNSPECIFIED;
  RunWithCollectiveErrors(
    [&]
    {
      const H5FileHandle file(H5Fopen(file_name.c_str(), H5F_ACC_RDONLY, H5P_DEFAULT));
      OpenSnLogicalErrorIf(file.Id() < 0, file_context + ": Failed to open the file.");

      unsigned int file_num_moments = 0;
      unsigned int file_num_groups = 0;
      uint64_t file_num_local_cells = 0;
      uint64_t file_num_local_nodes = 0;
      OpenSnLogicalErrorIf(
        not H5ReadAttribute(file.Id(), "num_moments", file_num_moments) or
          not H5ReadAttribute(file.Id(), "num_groups", file_num_groups) or
          not H5ReadAttribute(file.Id(), "mesh/num_local_cells", file_num_local_cells) or
          not H5ReadAttribute(file.Id(), "mesh/num_local_nodes", file_num_local_nodes),
        file_context + ": Failed to read the attributes \"num_moments\", \"num_groups\", "
                       "\"mesh/num_local_cells\", and \"mesh/num_local_nodes\".");

      auto file_role = static_cast<unsigned int>(FluxSolutionRole::UNSPECIFIED);
      auto file_orientation = static_cast<unsigned int>(AdjointFluxOrientation::UNSPECIFIED);
      const bool has_role = H5Aexists(file.Id(), "solution_role") > 0;
      const bool has_orientation = H5Aexists(file.Id(), "adjoint_orientation") > 0;
      if (has_role)
        OpenSnLogicalErrorIf(not H5ReadAttribute(file.Id(), "solution_role", file_role),
                             file_context + ": Failed to read the attribute \"solution_role\".");
      if (has_orientation)
        OpenSnLogicalErrorIf(
          not H5ReadAttribute(file.Id(), "adjoint_orientation", file_orientation),
          file_context + ": Failed to read the attribute \"adjoint_orientation\".");
      OpenSnLogicalErrorIf(has_role != has_orientation,
                           file_context + ": The attributes \"solution_role\" and "
                                          "\"adjoint_orientation\" must be present together.");
      OpenSnLogicalErrorIf(file_role > static_cast<unsigned int>(FluxSolutionRole::ADJOINT),
                           file_context + ": Invalid attribute \"solution_role\" (" +
                             std::to_string(file_role) + ").");
      OpenSnLogicalErrorIf(file_orientation >
                             static_cast<unsigned int>(AdjointFluxOrientation::PHYSICAL),
                           file_context + ": Invalid attribute \"adjoint_orientation\" (" +
                             std::to_string(file_orientation) + ").");
      OpenSnLogicalErrorIf(
        has_role and
          ((file_role == static_cast<unsigned int>(FluxSolutionRole::ADJOINT)) !=
           (file_orientation != static_cast<unsigned int>(AdjointFluxOrientation::UNSPECIFIED))),
        file_context + ": The attribute \"adjoint_orientation\" must be set for an adjoint "
                       "solution and only for one.");
      recorded_orientation = static_cast<AdjointFluxOrientation>(file_orientation);
      OpenSnLogicalErrorIf(
        expected_role != FluxSolutionRole::UNSPECIFIED and
          (not has_role or file_role != static_cast<unsigned int>(expected_role)),
        file_context + ": The solution role does not match the requested role.");
      OpenSnLogicalErrorIf(expected_orientation != AdjointFluxOrientation::UNSPECIFIED and
                             file_role == static_cast<unsigned int>(FluxSolutionRole::ADJOINT) and
                             file_orientation != static_cast<unsigned int>(expected_orientation),
                           file_context +
                             ": The adjoint orientation does not match the requested orientation.");
      if (not opt_dest.has_value() and has_role)
      {
        const auto problem_role =
          lbs_problem.IsAdjoint() ? FluxSolutionRole::ADJOINT : FluxSolutionRole::FORWARD;
        OpenSnLogicalErrorIf(file_role != static_cast<unsigned int>(problem_role),
                             file_context + ": The solution role does not match the problem's " +
                               (lbs_problem.IsAdjoint() ? "adjoint" : "forward") + " mode.");
        OpenSnLogicalErrorIf(
          lbs_problem.IsAdjoint() and
            file_orientation != static_cast<unsigned int>(AdjointFluxOrientation::SOLVER),
          file_context + ": A physical adjoint flux cannot be loaded as problem state. Use the "
                         "restart interface, which restores all solution vectors to solver "
                         "orientation together.");
      }

      const auto& grid = lbs_problem.GetGrid();
      const auto& discretization = lbs_problem.GetSpatialDiscretization();
      const auto& transport_views = lbs_problem.GetCellTransportViews();
      const auto num_moments = lbs_problem.GetNumMoments();
      const auto num_groups = lbs_problem.GetNumGroups();

      OpenSnLogicalErrorIf(file_num_local_cells != grid->GetLocalCellCount(),
                           file_context + ": The file has " + std::to_string(file_num_local_cells) +
                             " cells, but this rank has " +
                             std::to_string(grid->GetLocalCellCount()) +
                             ". Flux-moment files must be read with the rank count and partition "
                             "that wrote them.");
      OpenSnLogicalErrorIf(file_num_local_nodes != discretization.GetNumLocalNodes(),
                           file_context + ": The file has " + std::to_string(file_num_local_nodes) +
                             " nodes, but this rank has " +
                             std::to_string(discretization.GetNumLocalNodes()) + ".");
      OpenSnLogicalErrorIf(file_num_moments != num_moments,
                           file_context + ": The file has " + std::to_string(file_num_moments) +
                             " moments, but the problem has " + std::to_string(num_moments) + ".");
      OpenSnLogicalErrorIf(file_num_groups != num_groups,
                           file_context + ": The file has " + std::to_string(file_num_groups) +
                             " groups, but the problem has " + std::to_string(num_groups) + ".");

      const auto mesh = ReadFileMeshNodes(file.Id(), file_name, *grid, discretization);

      std::vector<double> values;
      OpenSnLogicalErrorIf(not H5ReadDataset1D<double>(file.Id(), "values", values),
                           file_context + ": Failed to read the dataset \"values\".");
      OpenSnLogicalErrorIf(values.size() != file_num_local_nodes * num_moments * num_groups,
                           file_context + ": The dataset \"values\" has " +
                             std::to_string(values.size()) + " values. Expected " +
                             std::to_string(file_num_local_nodes * num_moments * num_groups) +
                             " for its nodes, moments, and groups.");
      OpenSnLogicalErrorIf(std::any_of(values.begin(),
                                       values.end(),
                                       [](double value) { return not std::isfinite(value); }),
                           file_context + ": The dataset \"values\" contains a non-finite value.");

      result.assign(lbs_problem.GetFluxMomentLayout().GetNumLocalDOFs(), 0.0);
      uint64_t v = 0;
      for (size_t c = 0; c < mesh.cell_ids.size(); ++c)
      {
        const auto& cell = grid->GetGlobalCell(mesh.cell_ids[c]);
        const auto& transport_view = transport_views[cell.local_id];
        for (const auto node : mesh.node_maps[c])
          for (unsigned int m = 0; m < num_moments; ++m)
            for (unsigned int g = 0; g < num_groups; ++g)
              result[transport_view.MapDOF(node, m, g)] = values[v++];
      }
    });

  if (not opt_dest.has_value())
  {
    lbs_problem.RestoreAdjointSolutionOrientation();
    lbs_problem.GetPhiOldLocal().Assign(result);
  }
  else
    opt_dest.value().get() = std::move(result);
  return recorded_orientation;
}

} // namespace opensn
