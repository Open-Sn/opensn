// SPDX-FileCopyrightText: 2024 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/io/discrete_ordinates_problem_io.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/discrete_ordinates_problem.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep/boundary/sweep_boundary.h"
#include "framework/logging/log.h"
#include "framework/runtime.h"
#include "framework/mesh/mesh/mesh.h"
#include "framework/utils/collective_error.h"
#include "framework/utils/hdf_utils.h"
#include "modules/linear_boltzmann_solvers/lbs_problem/io/lbs_problem_io.h"
#include <algorithm>
#include <cstdint>
#include <cmath>
#include <optional>
#include <utility>

namespace opensn
{

void
DiscreteOrdinatesProblemIO::WriteAngularFluxes(
  DiscreteOrdinatesProblem& do_problem,
  const std::string& file_base,
  std::optional<const std::reference_wrapper<std::vector<std::vector<double>>>> opt_src,
  FluxSolutionRole role,
  AdjointFluxOrientation orientation)
{
  OpenSnInvalidArgumentIf(not opt_src.has_value() and do_problem.HasUncollidedFlux(),
                          "WriteAngularFluxes is not available with an uncollided flux: the "
                          "angular flux holds only the collided part.");

  // The source is either the caller's vectors, in nodal order, or the problem's angular flux, which
  // is read element by element into the output buffer of one groupset at a time.
  const std::vector<std::vector<double>>* src =
    opt_src.has_value() ? &opt_src.value().get() : nullptr;
  const auto& problem_psi = do_problem.GetPsiNewLocal();

  if (role == FluxSolutionRole::UNSPECIFIED and not opt_src.has_value())
    role = do_problem.IsAdjoint() ? FluxSolutionRole::ADJOINT : FluxSolutionRole::FORWARD;
  if (orientation == AdjointFluxOrientation::UNSPECIFIED and not opt_src.has_value())
    orientation = not do_problem.IsAdjoint()
                    ? AdjointFluxOrientation::UNSPECIFIED
                    : (do_problem.IsAdjointSolutionReoriented() ? AdjointFluxOrientation::PHYSICAL
                                                                : AdjointFluxOrientation::SOLVER);
  OpenSnInvalidArgumentIf(
    (role == FluxSolutionRole::ADJOINT) != (orientation != AdjointFluxOrientation::UNSPECIFIED),
    "An adjoint flux file must specify its orientation, while a non-adjoint file must not.");
  // The problem's storage holds a groupset only where it is allocated, or where the partition
  // holds none of its values.
  const auto missing_groupset = [&](const LBSGroupset& groupset)
  {
    if (src)
      return (*src)[groupset.id].size() !=
             do_problem.GetSpatialDiscretization().GetNumLocalDOFs(groupset.psi_uk_man_);
    return problem_psi.Size(groupset.id) != 0 and not problem_psi.IsAllocated(groupset.id);
  };
  OpenSnInvalidArgumentIf((src and src->size() != do_problem.GetGroupsets().size()) or
                            std::any_of(do_problem.GetGroupsets().begin(),
                                        do_problem.GetGroupsets().end(),
                                        missing_groupset),
                          "WriteAngularFluxes requires the angular flux of every groupset. Set "
                          "`options.save_angular_flux=true` and solve again.");

  // Open the HDF5 file only after the arguments are validated, since H5F_ACC_TRUNC discards
  // existing data
  std::string file_name = file_base + std::to_string(opensn::mpi_comm.rank()) + ".h5";
  const H5FileHandle file(H5Fcreate(file_name.c_str(), H5F_ACC_TRUNC, H5P_DEFAULT, H5P_DEFAULT));
  OpenSnLogicalErrorIf(file.Id() < 0, "WriteAngularFluxes: Failed to open " + file_name + ".");

  log.Log() << "Writing angular flux to " << file_base;

  // Write macro info
  const auto& grid = do_problem.GetGrid();
  const auto& discretization = do_problem.GetSpatialDiscretization();
  const auto& groupsets = do_problem.GetGroupsets();

  auto num_local_cells = grid->GetLocalCellCount();
  auto num_local_nodes = discretization.GetNumLocalNodes();
  auto num_groupsets = groupsets.size();

  bool success = true;
  success &= H5CreateAttribute(file.Id(), "num_groupsets", num_groupsets);
  success &= H5CreateAttribute(file.Id(), "solution_role", static_cast<unsigned int>(role));
  success &=
    H5CreateAttribute(file.Id(), "adjoint_orientation", static_cast<unsigned int>(orientation));

  // Store Mesh Information
  std::vector<uint64_t> cell_ids, num_cell_nodes;
  cell_ids.reserve(num_local_cells);
  num_cell_nodes.reserve(num_local_cells);

  std::vector<double> nodes_x, nodes_y, nodes_z;
  nodes_x.reserve(num_local_nodes);
  nodes_y.reserve(num_local_nodes);
  nodes_z.reserve(num_local_nodes);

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

  // Go through each groupset
  for (const auto& groupset : groupsets)
  {
    // Write groupset info
    const auto& uk_man = groupset.psi_uk_man_;
    const auto& quadrature = groupset.quadrature;

    auto groupset_id = groupset.id;
    auto num_gs_dirs = quadrature->GetNumAngles();
    auto num_gs_groups = groupset.GetNumGroups();

    const auto group_name = "groupset_" + std::to_string(groupset_id);
    success &= H5CreateGroup(file.Id(), group_name);
    success &= H5CreateAttribute(file.Id(), group_name + "/num_directions", num_gs_dirs);
    success &= H5CreateAttribute(file.Id(), group_name + "/num_groups", num_gs_groups);

    // The directions and weights identify the quadrature the angular fluxes belong to.
    std::vector<double> omegas;
    omegas.reserve(3 * num_gs_dirs);
    for (const auto& omega : quadrature->GetOmegas())
      omegas.insert(omegas.end(), {omega.x, omega.y, omega.z});
    success &= H5WriteDataset1D(file.Id(), group_name + "/omegas", omegas);
    success &= H5WriteDataset1D(file.Id(), group_name + "/weights", quadrature->GetWeights());

    // Write the groupset angular flux data
    std::vector<double> values;
    for (const auto& cell : grid->GetLocalCells())
    {
      for (uint64_t i = 0; i < discretization.GetCellNumNodes(*cell); ++i)
        for (uint64_t n = 0; n < num_gs_dirs; ++n)
          for (unsigned int g = 0; g < num_gs_groups; ++g)
          {
            if (src)
            {
              const auto dof_map = discretization.MapDOFLocal(*cell, i, uk_man, n, g);
              values.push_back((*src)[groupset_id][dof_map]);
            }
            else
              values.push_back(problem_psi.Get(cell->local_id,
                                               static_cast<std::uint32_t>(n),
                                               groupset_id,
                                               g,
                                               static_cast<std::uint32_t>(i)));
          }
    }
    success &= H5WriteDataset1D(file.Id(), group_name + "/values", values);
  }
  success = success and H5Fflush(file.Id(), H5F_SCOPE_LOCAL) >= 0;
  OpenSnLogicalErrorIf(not success,
                       "WriteAngularFluxes: Failed to write " + file_name + " on rank " +
                         std::to_string(opensn::mpi_comm.rank()) + ".");
}

void
DiscreteOrdinatesProblemIO::ReadAngularFluxes(
  DiscreteOrdinatesProblem& do_problem,
  const std::string& file_base,
  std::optional<std::reference_wrapper<std::vector<std::vector<double>>>> opt_dest,
  FluxSolutionRole expected_role,
  AdjointFluxOrientation expected_orientation)
{
  std::string file_name = file_base + std::to_string(opensn::mpi_comm.rank()) + ".h5";

  log.Log() << "Reading angular flux file from " << file_base;

  // Each rank validates its own file; a failure on any rank is raised on every rank. The result is
  // published only after the whole file has been validated.
  std::vector<std::vector<double>> result;
  RunWithCollectiveErrors(
    [&]
    {
      const H5FileHandle file(H5Fopen(file_name.c_str(), H5F_ACC_RDONLY, H5P_DEFAULT));
      OpenSnLogicalErrorIf(file.Id() < 0, "Failed to open " + file_name + ".");

      uint64_t file_num_groupsets = 0;
      uint64_t file_num_local_cells = 0;
      uint64_t file_num_local_nodes = 0;
      OpenSnLogicalErrorIf(
        not H5ReadAttribute(file.Id(), "num_groupsets", file_num_groupsets) or
          not H5ReadAttribute(file.Id(), "mesh/num_local_cells", file_num_local_cells) or
          not H5ReadAttribute(file.Id(), "mesh/num_local_nodes", file_num_local_nodes),
        "Failed to read the angular-flux metadata from " + file_name + ".");

      auto file_role = static_cast<unsigned int>(FluxSolutionRole::UNSPECIFIED);
      auto file_orientation = static_cast<unsigned int>(AdjointFluxOrientation::UNSPECIFIED);
      const bool has_role = H5Aexists(file.Id(), "solution_role") > 0;
      const bool has_orientation = H5Aexists(file.Id(), "adjoint_orientation") > 0;
      if (has_role)
        OpenSnLogicalErrorIf(not H5ReadAttribute(file.Id(), "solution_role", file_role),
                             "Failed to read the solution role from " + file_name + ".");
      if (has_orientation)
        OpenSnLogicalErrorIf(
          not H5ReadAttribute(file.Id(), "adjoint_orientation", file_orientation),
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
      OpenSnLogicalErrorIf(
        expected_role != FluxSolutionRole::UNSPECIFIED and
          (not has_role or file_role != static_cast<unsigned int>(expected_role)),
        "The solution role in " + file_name + " does not match the requested role.");
      OpenSnLogicalErrorIf(expected_orientation != AdjointFluxOrientation::UNSPECIFIED and
                             file_role == static_cast<unsigned int>(FluxSolutionRole::ADJOINT) and
                             file_orientation != static_cast<unsigned int>(expected_orientation),
                           "The adjoint orientation in " + file_name +
                             " does not match the requested orientation.");
      if (not opt_dest.has_value() and has_role)
      {
        const auto problem_role =
          do_problem.IsAdjoint() ? FluxSolutionRole::ADJOINT : FluxSolutionRole::FORWARD;
        OpenSnLogicalErrorIf(file_role != static_cast<unsigned int>(problem_role),
                             "The solution role in " + file_name +
                               " does not match the problem mode.");
        OpenSnLogicalErrorIf(
          do_problem.IsAdjoint() and
            file_orientation != static_cast<unsigned int>(AdjointFluxOrientation::SOLVER),
          "A physical adjoint flux in " + file_name +
            " cannot be loaded as problem state; use the restart interface so all solution "
            "vectors are restored to solver orientation together.");
      }

      const auto& grid = do_problem.GetGrid();
      const auto& discretization = do_problem.GetSpatialDiscretization();
      const auto& groupsets = do_problem.GetGroupsets();

      OpenSnLogicalErrorIf(file_num_local_cells != grid->GetLocalCellCount(),
                           "Incompatible number of cells found in " + file_name +
                             ". Angular-flux files must be read with the rank count and partition "
                             "that wrote them.");
      OpenSnLogicalErrorIf(file_num_local_nodes != discretization.GetNumLocalNodes(),
                           "Incompatible number of local nodes found in file " + file_name + ".");
      OpenSnLogicalErrorIf(file_num_groupsets != groupsets.size(),
                           "Incompatible number of groupsets found in file " + file_name + ".");

      const auto mesh = LBSSolverIO::ReadFileMeshNodes(file.Id(), file_name, *grid, discretization);

      // Reads and validates one groupset's angular fluxes into result.
      const auto read_groupset = [&](const LBSGroupset& groupset)
      {
        const auto gs = std::to_string(groupset.id);
        const auto group_name = "groupset_" + gs;
        const auto& uk_man = groupset.psi_uk_man_;
        const auto& quadrature = groupset.quadrature;
        const auto num_gs_dirs = quadrature->GetNumAngles();
        const auto num_gs_groups = groupset.GetNumGroups();

        uint64_t file_num_gs_dirs = 0;
        unsigned int file_num_gs_groups = 0;
        OpenSnLogicalErrorIf(
          not H5ReadAttribute(file.Id(), group_name + "/num_directions", file_num_gs_dirs) or
            not H5ReadAttribute(file.Id(), group_name + "/num_groups", file_num_gs_groups),
          "Failed to read the metadata of groupset " + gs + " from " + file_name + ".");
        OpenSnLogicalErrorIf(file_num_gs_dirs != num_gs_dirs,
                             "Incompatible number of groupset angles found in file " + file_name +
                               " for groupset " + gs + ".");
        OpenSnLogicalErrorIf(file_num_gs_groups != num_gs_groups,
                             "Incompatible number of groupset groups found in file " + file_name +
                               " for groupset " + gs + ".");

        // A quadrature with the same number of directions is not necessarily the same quadrature.
        const bool has_omegas = H5Has(file.Id(), group_name + "/omegas");
        const bool has_weights = H5Has(file.Id(), group_name + "/weights");
        OpenSnLogicalErrorIf(has_omegas != has_weights,
                             "Incomplete angular quadrature for groupset " + gs + " in " +
                               file_name + ". Both directions and weights are required.");
        if (has_omegas)
        {
          std::vector<double> omegas, weights;
          OpenSnLogicalErrorIf(
            not H5ReadDataset1D<double>(file.Id(), group_name + "/omegas", omegas) or
              not H5ReadDataset1D<double>(file.Id(), group_name + "/weights", weights) or
              omegas.size() != 3 * num_gs_dirs or weights.size() != num_gs_dirs,
            "Failed to read the quadrature of groupset " + gs + " from " + file_name + ".");
          OpenSnLogicalErrorIf(std::any_of(omegas.begin(),
                                           omegas.end(),
                                           [](double value) { return not std::isfinite(value); }) or
                                 std::any_of(weights.begin(),
                                             weights.end(),
                                             [](double value) { return not std::isfinite(value); }),
                               "The quadrature of groupset " + gs + " in " + file_name +
                                 " contains a non-finite value.");
          const auto& problem_weights = quadrature->GetWeights();
          size_t mismatch = num_gs_dirs;
          for (size_t n = 0; n < num_gs_dirs and mismatch == num_gs_dirs; ++n)
          {
            const Vector3 file_omega(omegas[3 * n], omegas[3 * n + 1], omegas[3 * n + 2]);
            if ((quadrature->GetOmega(n) - file_omega).NormSquare() > 1.0e-20 or
                std::fabs(weights[n] - problem_weights[n]) >
                  1.0e-10 * std::fabs(problem_weights[n]))
              mismatch = n;
          }
          OpenSnLogicalErrorIf(mismatch < num_gs_dirs,
                               "The angular quadrature of groupset " + gs + " in " + file_name +
                                 " differs from the problem's quadrature (direction " +
                                 std::to_string(mismatch) + ").");
        }
        else
          log.Log0Warning() << file_name << " was written without the quadrature of groupset " << gs
                            << "; it cannot be checked against the problem's quadrature";

        std::vector<double> values;
        OpenSnLogicalErrorIf(not H5ReadDataset1D<double>(file.Id(), group_name + "/values", values),
                             "Failed to read the angular fluxes of groupset " + gs + " from " +
                               file_name + ".");
        OpenSnLogicalErrorIf(values.size() != file_num_local_nodes * num_gs_dirs * num_gs_groups,
                             "The angular fluxes of groupset " + gs + " in " + file_name +
                               " do not match the nodes, directions, and groups in its metadata.");
        OpenSnLogicalErrorIf(std::any_of(values.begin(),
                                         values.end(),
                                         [](double value) { return not std::isfinite(value); }),
                             "The angular fluxes of groupset " + gs + " in " + file_name +
                               " contain a non-finite value.");

        auto& psi = result.emplace_back(discretization.GetNumLocalDOFs(uk_man), 0.0);
        uint64_t v = 0;
        for (size_t c = 0; c < mesh.cell_ids.size(); ++c)
        {
          const auto& cell = grid->GetGlobalCell(mesh.cell_ids[c]);
          for (const auto node : mesh.node_maps[c])
            for (uint64_t n = 0; n < num_gs_dirs; ++n)
              for (unsigned int g = 0; g < num_gs_groups; ++g)
                psi[discretization.MapDOFLocal(cell, node, uk_man, n, g)] = values[v++];
        }
      };
      for (const auto& groupset : groupsets)
        read_groupset(groupset);
    });

  if (opt_dest.has_value())
  {
    opt_dest.value().get() = std::move(result);
    return;
  }
  // The file holds the nodal order; the storage converts it to its own layout.
  auto& psi = do_problem.GetPsiNewLocal();
  for (size_t gs = 0; gs < result.size(); ++gs)
    psi.SetNodalVector(gs, result[gs]);
  do_problem.RestoreAdjointSolutionOrientation();
  do_problem.ClearBoundaryInflow();
}

} // namespace opensn
