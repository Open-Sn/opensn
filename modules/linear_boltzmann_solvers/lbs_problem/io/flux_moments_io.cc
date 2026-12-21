// SPDX-FileCopyrightText: 2024 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#include "modules/linear_boltzmann_solvers/lbs_problem/io/lbs_problem_io.h"
#include "modules/linear_boltzmann_solvers/lbs_problem/io/moment_order.h"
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
#include <span>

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
    "An adjoint flux file must specify its orientation, while a non-adjoint file must not.");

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
                       "Rank " + std::to_string(opensn::mpi_comm.rank()) +
                         ": the flux moments vector has " + std::to_string(src.size()) +
                         " values, but the problem has " + std::to_string(num_local_dofs) +
                         " local flux moments.");

  const auto harmonics = detail::MomentHarmonics(lbs_problem);

  // Open file only after the arguments are validated, since H5F_ACC_TRUNC discards existing data
  std::string file_name = file_base + std::to_string(opensn::mpi_comm.rank()) + ".h5";
  const H5FileHandle file(H5Fcreate(file_name.c_str(), H5F_ACC_TRUNC, H5P_DEFAULT, H5P_DEFAULT));
  OpenSnLogicalErrorIf(file.Id() < 0, "Failed to open " + file_name + ".");

  // Write number of moments and groups to the root of the h5 file
  bool success = true;
  success &= H5CreateAttribute(file.Id(), "num_moments", num_moments);
  success &= H5CreateAttribute(file.Id(), "num_groups", num_groups);
  success &= H5WriteDataset1D(file.Id(), "moment_harmonics", harmonics);
  success &= H5CreateAttribute(file.Id(), "solution_role", static_cast<unsigned int>(role));
  success &=
    H5CreateAttribute(file.Id(), "adjoint_orientation", static_cast<unsigned int>(orientation));

  // Write mesh data to h5 inside the mesh group
  success &= WriteFileMesh(file.Id(), *grid, discretization);
  success &= H5CreateAttribute(file.Id(), "mesh/num_local_cells", num_local_cells);
  success &= H5CreateAttribute(file.Id(), "mesh/num_local_nodes", num_local_nodes);

  // Write the flux values in [cell][node][moment][group] order, one block at a time
  auto values = H5Dataset1DStream<double>::Create(file.Id(), "values", num_local_dofs);
  for (const auto& cell : grid->GetLocalCells())
  {
    const auto& transport_view = transport_views[cell->local_id];
    for (uint64_t i = 0; i < discretization.GetCellNumNodes(*cell); ++i)
      for (unsigned int m = 0; m < num_moments; ++m)
        for (unsigned int g = 0; g < num_groups; ++g)
          values.Append(src[transport_view.MapDOF(i, m, g)]);
  }
  success &= values.Finish();
  success = success and H5Fflush(file.Id(), H5F_SCOPE_LOCAL) >= 0;
  OpenSnLogicalErrorIf(not success,
                       "Failed to write " + file_name + " on rank " +
                         std::to_string(opensn::mpi_comm.rank()) + ".");
}

bool
LBSSolverIO::WriteFileMesh(const hid_t file,
                           const Mesh& grid,
                           const SpatialDiscretization& discretization)
{
  uint64_t num_nodes = 0;
  for (const auto& cell : grid.GetLocalCells())
    num_nodes += discretization.GetCellNumNodes(*cell);

  bool success = H5CreateGroup(file, "mesh");
  const uint64_t num_cells = grid.GetLocalCellCount();
  auto cell_ids = H5Dataset1DStream<uint64_t>::Create(file, "mesh/cell_ids", num_cells);
  auto num_cell_nodes = H5Dataset1DStream<uint64_t>::Create(file, "mesh/num_cell_nodes", num_cells);
  auto nodes_x = H5Dataset1DStream<double>::Create(file, "mesh/nodes_x", num_nodes);
  auto nodes_y = H5Dataset1DStream<double>::Create(file, "mesh/nodes_y", num_nodes);
  auto nodes_z = H5Dataset1DStream<double>::Create(file, "mesh/nodes_z", num_nodes);
  for (const auto& cell : grid.GetLocalCells())
  {
    const uint64_t cell_num_nodes = discretization.GetCellNumNodes(*cell);
    const auto& nodes = discretization.GetCellNodeLocations(*cell);
    OpenSnLogicalErrorIf(nodes.size() != cell_num_nodes,
                         "Local cell " + std::to_string(cell->global_id) +
                           " has inconsistent node metadata.");
    cell_ids.Append(cell->global_id);
    num_cell_nodes.Append(cell_num_nodes);
    for (const auto& node : nodes)
    {
      nodes_x.Append(node.x);
      nodes_y.Append(node.y);
      nodes_z.Append(node.z);
    }
  }
  // Every stream is finished, also after one fails, so that each writes its tail.
  for (auto* stream : {&cell_ids, &num_cell_nodes})
    success &= stream->Finish();
  for (auto* stream : {&nodes_x, &nodes_y, &nodes_z})
    success &= stream->Finish();
  return success;
}

void
LBSSolverIO::ForEachFileMeshCell(const hid_t file,
                                 const std::string& file_name,
                                 const Mesh& grid,
                                 const SpatialDiscretization& discretization,
                                 const FileMeshCellVisitor& visit)
{
  uint64_t num_cells = 0;
  uint64_t num_nodes = 0;
  OpenSnLogicalErrorIf(not H5ReadAttribute(file, "mesh/num_local_cells", num_cells) or
                         not H5ReadAttribute(file, "mesh/num_local_nodes", num_nodes),
                       "Failed to read the mesh metadata from " + file_name + ".");

  auto cell_ids = H5Dataset1DStream<uint64_t>::Open(file, "mesh/cell_ids");
  auto num_cell_nodes = H5Dataset1DStream<uint64_t>::Open(file, "mesh/num_cell_nodes");
  auto nodes_x = H5Dataset1DStream<double>::Open(file, "mesh/nodes_x");
  auto nodes_y = H5Dataset1DStream<double>::Open(file, "mesh/nodes_y");
  auto nodes_z = H5Dataset1DStream<double>::Open(file, "mesh/nodes_z");
  const auto read_failed = [&]
  {
    return not cell_ids.Ok() or not num_cell_nodes.Ok() or not nodes_x.Ok() or not nodes_y.Ok() or
           not nodes_z.Ok();
  };
  const auto read_error = "Failed to read the mesh data from " + file_name + ".";
  OpenSnLogicalErrorIf(read_failed(), read_error);
  OpenSnLogicalErrorIf(cell_ids.Size() != num_cells or num_cell_nodes.Size() != num_cells,
                       "The cell data in " + file_name + " do not match its metadata.");
  OpenSnLogicalErrorIf(nodes_x.Size() != num_nodes or nodes_y.Size() != num_nodes or
                         nodes_z.Size() != num_nodes,
                       "The node coordinates in " + file_name + " do not match its metadata.");

  std::vector<bool> seen_cells(grid.GetLocalCellCount(), false);
  std::vector<Vector3> file_nodes;
  std::vector<bool> matched;
  std::vector<size_t> node_map;
  uint64_t offset = 0;
  for (uint64_t c = 0; c < num_cells; ++c)
  {
    const auto cell_global_id = cell_ids.Next();
    const auto file_cell_num_nodes = num_cell_nodes.Next();
    OpenSnLogicalErrorIf(read_failed(), read_error);
    OpenSnLogicalErrorIf(not grid.IsCellLocal(cell_global_id),
                         "Cell " + std::to_string(cell_global_id) + " in " + file_name +
                           " is not a local cell of this rank. Files must be read with the rank "
                           "count and partition that wrote them.");
    const auto& cell = grid.GetGlobalCell(cell_global_id);
    OpenSnLogicalErrorIf(seen_cells[cell.local_id],
                         "Cell " + std::to_string(cell_global_id) + " appears more than once in " +
                           file_name + ".");
    seen_cells[cell.local_id] = true;

    const auto& nodes = discretization.GetCellNodeLocations(cell);
    OpenSnLogicalErrorIf(file_cell_num_nodes != nodes.size(),
                         "Incompatible number of cell nodes encountered on cell " +
                           std::to_string(cell_global_id) + ".");
    OpenSnLogicalErrorIf(offset + nodes.size() > num_nodes,
                         "The cells in " + file_name + " have more nodes than its metadata.");

    file_nodes.clear();
    for (size_t n = 0; n < nodes.size(); ++n)
    {
      const auto x = nodes_x.Next();
      const auto y = nodes_y.Next();
      const auto z = nodes_z.Next();
      file_nodes.emplace_back(x, y, z);
    }
    OpenSnLogicalErrorIf(read_failed(), read_error);

    // Match each file node to a distinct local node at the same location.
    matched.assign(nodes.size(), false);
    node_map.clear();
    for (const auto& file_node : file_nodes)
    {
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
                           "Incompatible node locations for cell " +
                             std::to_string(cell_global_id) + ".");
      matched[m] = true;
      node_map.push_back(m);
    }
    offset += nodes.size();
    visit(cell, node_map);
  }
  OpenSnLogicalErrorIf(offset != num_nodes,
                       "The cells in " + file_name + " have fewer nodes than its metadata.");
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
                          "Reading flux moments from a single file requires a serial run. A "
                          "multi-rank run must read one file per rank.");

  const auto file_name =
    file_base + (single_file ? "" : std::to_string(opensn::mpi_comm.rank())) + ".h5";

  log.Log() << "Reading flux moments from " << file_base;

  // Reads this rank's file into `destination`, one block at a time. With `store` false, the file is
  // checked as when storing and nothing is stored. A missing moment-order label is reported in the
  // first pass only.
  auto recorded_orientation = AdjointFluxOrientation::UNSPECIFIED;
  const auto read_file = [&](const std::span<double> destination, const bool store)
  {
    const H5FileHandle file(H5Fopen(file_name.c_str(), H5F_ACC_RDONLY, H5P_DEFAULT));
    OpenSnLogicalErrorIf(file.Id() < 0, "Failed to open " + file_name + ".");

    unsigned int file_num_moments = 0;
    unsigned int file_num_groups = 0;
    uint64_t file_num_local_cells = 0;
    uint64_t file_num_local_nodes = 0;
    OpenSnLogicalErrorIf(
      not H5ReadAttribute(file.Id(), "num_moments", file_num_moments) or
        not H5ReadAttribute(file.Id(), "num_groups", file_num_groups) or
        not H5ReadAttribute(file.Id(), "mesh/num_local_cells", file_num_local_cells) or
        not H5ReadAttribute(file.Id(), "mesh/num_local_nodes", file_num_local_nodes),
      "Failed to read the flux-moment metadata from " + file_name + ".");

    auto file_role = static_cast<unsigned int>(FluxSolutionRole::UNSPECIFIED);
    auto file_orientation = static_cast<unsigned int>(AdjointFluxOrientation::UNSPECIFIED);
    const bool has_role = H5Aexists(file.Id(), "solution_role") > 0;
    const bool has_orientation = H5Aexists(file.Id(), "adjoint_orientation") > 0;
    if (has_role)
      OpenSnLogicalErrorIf(not H5ReadAttribute(file.Id(), "solution_role", file_role),
                           "Failed to read the solution role from " + file_name + ".");
    if (has_orientation)
      OpenSnLogicalErrorIf(not H5ReadAttribute(file.Id(), "adjoint_orientation", file_orientation),
                           "Failed to read the adjoint orientation from " + file_name + ".");
    OpenSnLogicalErrorIf(has_role != has_orientation,
                         "Incomplete solution provenance in " + file_name + ".");
    OpenSnLogicalErrorIf(file_role > static_cast<unsigned int>(FluxSolutionRole::ADJOINT),
                         "Invalid solution role in " + file_name + ".");
    OpenSnLogicalErrorIf(file_orientation >
                           static_cast<unsigned int>(AdjointFluxOrientation::PHYSICAL),
                         "Invalid adjoint orientation in " + file_name + ".");
    OpenSnLogicalErrorIf(
      has_role and
        ((file_role == static_cast<unsigned int>(FluxSolutionRole::ADJOINT)) !=
         (file_orientation != static_cast<unsigned int>(AdjointFluxOrientation::UNSPECIFIED))),
      "Inconsistent solution role and adjoint orientation in " + file_name + ".");
    recorded_orientation = static_cast<AdjointFluxOrientation>(file_orientation);
    OpenSnLogicalErrorIf(expected_role != FluxSolutionRole::UNSPECIFIED and
                           (not has_role or file_role != static_cast<unsigned int>(expected_role)),
                         "The solution role in " + file_name +
                           " does not match the requested role.");
    OpenSnLogicalErrorIf(expected_orientation != AdjointFluxOrientation::UNSPECIFIED and
                           file_role == static_cast<unsigned int>(FluxSolutionRole::ADJOINT) and
                           file_orientation != static_cast<unsigned int>(expected_orientation),
                         "The adjoint orientation in " + file_name +
                           " does not match the requested orientation.");
    if (not opt_dest.has_value() and has_role)
    {
      const auto problem_role =
        lbs_problem.IsAdjoint() ? FluxSolutionRole::ADJOINT : FluxSolutionRole::FORWARD;
      OpenSnLogicalErrorIf(file_role != static_cast<unsigned int>(problem_role),
                           "The solution role in " + file_name +
                             " does not match the problem mode.");
      OpenSnLogicalErrorIf(
        lbs_problem.IsAdjoint() and
          file_orientation != static_cast<unsigned int>(AdjointFluxOrientation::SOLVER),
        "A physical adjoint flux in " + file_name +
          " cannot be loaded as problem state; use the restart interface so all solution "
          "vectors are restored to solver orientation together.");
    }

    const auto& grid = lbs_problem.GetGrid();
    const auto& discretization = lbs_problem.GetSpatialDiscretization();
    const auto& transport_views = lbs_problem.GetCellTransportViews();
    const auto num_moments = lbs_problem.GetNumMoments();
    const auto num_groups = lbs_problem.GetNumGroups();

    OpenSnLogicalErrorIf(file_num_local_cells != grid->GetLocalCellCount(),
                         "Incompatible number of cells found in " + file_name +
                           ". Flux-moment files must be read with the rank count and partition "
                           "that wrote them.");
    OpenSnLogicalErrorIf(file_num_local_nodes != discretization.GetNumLocalNodes(),
                         "Incompatible number of nodes found in file " + file_name + ".");
    OpenSnLogicalErrorIf(file_num_moments != num_moments,
                         "Incompatible number of moments found in file " + file_name + ".");
    OpenSnLogicalErrorIf(file_num_groups != num_groups,
                         "Incompatible number of groups found in file " + file_name + ".");

    const bool first_pass = not store or opt_dest.has_value();
    const auto order = detail::ReadMomentOrder(file.Id(), lbs_problem, file_name, first_pass);

    // The values are read one block at a time, in the order of the file cells.
    auto values = H5Dataset1DStream<double>::Open(file.Id(), "values");
    const auto read_error = "Failed to read the flux-moment values from " + file_name + ".";
    OpenSnLogicalErrorIf(not values.Ok(), read_error);
    OpenSnLogicalErrorIf(values.Size() != file_num_local_nodes * num_moments * num_groups,
                         "The flux-moment values in " + file_name +
                           " do not match the nodes, moments, and groups in its metadata.");

    const auto non_finite_error =
      "The flux-moment values in " + file_name + " contain a non-finite value.";
    ForEachFileMeshCell(file.Id(),
                        file_name,
                        *grid,
                        discretization,
                        [&](const Cell& cell, std::span<const size_t> node_map)
                        {
                          const auto& transport_view = transport_views[cell.local_id];
                          for (const auto node : node_map)
                            for (unsigned int m = 0; m < num_moments; ++m)
                              for (unsigned int g = 0; g < num_groups; ++g)
                              {
                                const double value = values.Next();
                                OpenSnLogicalErrorIf(not std::isfinite(value), non_finite_error);
                                if (store)
                                  destination[transport_view.MapDOF(node, order[m], g)] = value;
                              }
                        });
    OpenSnLogicalErrorIf(not values.Finish(), read_error);
  };

  // Each rank checks its own file; a failure on any rank is raised on every rank.
  if (opt_dest.has_value())
  {
    // The values go into a new vector, which replaces the caller's only when every rank accepted
    // its file. It is the result itself, so it is not a second copy.
    std::vector<double> result;
    RunWithCollectiveErrors(
      [&]
      {
        result.assign(lbs_problem.GetFluxMomentLayout().GetNumLocalDOFs(), 0.0);
        read_file(result, true);
      });
    opt_dest.value().get() = std::move(result);
    return recorded_orientation;
  }

  // The file is read twice, so that a rejected file leaves the flux unchanged without a copy of
  // it: the first pass checks the file and stores nothing, and once every rank has accepted its
  // file, the second stores the values in phi_old. Only a file that changes or cannot be read
  // between the two passes fails the second pass. That error is raised on its rank alone, and an
  // uncaught exception aborts every rank; phi_old is then partly loaded.
  RunWithCollectiveErrors([&] { read_file({}, false); });
  lbs_problem.RestoreAdjointSolutionOrientation();
  auto& phi_old = lbs_problem.GetPhiOldLocal();
  phi_old.Fill(0.0);
  read_file(phi_old.Data(), true);
  return recorded_orientation;
}

} // namespace opensn
