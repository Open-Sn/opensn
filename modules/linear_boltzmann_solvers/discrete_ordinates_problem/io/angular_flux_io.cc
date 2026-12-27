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
#include "modules/linear_boltzmann_solvers/lbs_problem/io/cellwise_file_set.h"
#include <algorithm>
#include <cstdint>
#include <cmath>
#include <optional>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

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

  const auto& grid = do_problem.GetGrid();
  const auto& groupsets = do_problem.GetGroupsets();
  const auto& discretization = do_problem.GetSpatialDiscretization();

  // Every rank checks its source before any rank opens its file, since H5F_ACC_TRUNC discards
  // existing data, so a rejected call leaves an existing set untouched. The source must hold every
  // local unknown of every groupset. The problem's storage holds a groupset only where it is
  // allocated, as when the problem saves its angular flux, or where the partition holds none of its
  // values.
  std::string operation;
  auto error = CaptureError(
    [&]
    {
      operation = "Writing angular fluxes to " + file_base;
      const std::string hint = " WriteAngularFluxes requires the angular flux of every groupset. "
                               "Set `options.save_angular_flux=true` and solve again.";
      if (src)
      {
        OpenSnLogicalErrorIf(src->size() != groupsets.size(),
                             "Incompatible angular flux vector provided: it has " +
                               std::to_string(src->size()) + " groupset(s), but the problem has " +
                               std::to_string(groupsets.size()) + "." + hint);
        for (const auto& groupset : groupsets)
          OpenSnLogicalErrorIf((*src)[groupset.id].size() !=
                                 discretization.GetNumLocalDOFs(groupset.psi_uk_man_),
                               "Incompatible angular flux vector provided for groupset " +
                                 std::to_string(groupset.id) + "." + hint);
      }
      else
        for (const auto& groupset : groupsets)
          OpenSnLogicalErrorIf(problem_psi.Size(groupset.id) != 0 and
                                 not problem_psi.IsAllocated(groupset.id),
                               "The problem does not hold the angular flux of groupset " +
                                 std::to_string(groupset.id) + "." + hint);
    });
  ThrowIfAnyRankFailed<std::invalid_argument>(opensn::mpi_comm, error, operation);
  const auto file_set_id = MakeFileSetId(opensn::mpi_comm);

  // Each rank writes its own file, and a failure on any rank is raised on every rank, since the
  // set is complete only if every rank's file is.
  error = CaptureError(
    [&]
    {
      log.Log() << operation;
      const auto file_name = PartitionFileName(file_base, opensn::mpi_comm.rank());
      H5FileHandle file(H5Fcreate(file_name.c_str(), H5F_ACC_TRUNC, H5P_DEFAULT, H5P_DEFAULT));
      OpenSnLogicalErrorIf(file.Id() < 0, "Failed to open " + file_name + ".");
      const auto check = [&](const bool written, const std::string& name)
      { OpenSnLogicalErrorIf(not written, "Failed to write " + name + " to " + file_name + "."); };

      // Write macro info
      const auto num_groupsets = groupsets.size();
      check(H5CreateAttribute(file.Id(), "num_groupsets", num_groupsets), "num_groupsets");
      check(H5CreateAttribute(file.Id(), "solution_role", static_cast<unsigned int>(role)),
            "solution_role");
      check(
        H5CreateAttribute(file.Id(), "adjoint_orientation", static_cast<unsigned int>(orientation)),
        "adjoint_orientation");

      WriteCellwiseFileMesh(file.Id(), *grid, discretization, opensn::mpi_comm, file_set_id);

      // Go through each groupset
      for (const auto& groupset : groupsets)
      {
        // Write groupset info
        const auto& uk_man = groupset.psi_uk_man_;
        const auto& quadrature = groupset.quadrature;

        const auto groupset_id = groupset.id;
        const auto num_gs_dirs = quadrature->GetNumAngles();
        const auto num_gs_groups = groupset.GetNumGroups();

        const auto group_name = "groupset_" + std::to_string(groupset_id);
        check(H5CreateGroup(file.Id(), group_name), group_name);
        check(H5CreateAttribute(file.Id(), group_name + "/num_directions", num_gs_dirs),
              group_name + "/num_directions");
        check(H5CreateAttribute(file.Id(), group_name + "/num_groups", num_gs_groups),
              group_name + "/num_groups");

        // The directions and weights identify the quadrature the angular fluxes belong to.
        std::vector<double> omegas;
        omegas.reserve(3 * num_gs_dirs);
        for (const auto& omega : quadrature->GetOmegas())
          omegas.insert(omegas.end(), {omega.x, omega.y, omega.z});
        check(H5WriteDataset1D(file.Id(), group_name + "/omegas", omegas), group_name + "/omegas");
        check(H5WriteDataset1D(file.Id(), group_name + "/weights", quadrature->GetWeights()),
              group_name + "/weights");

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
        check(H5WriteDataset1D(file.Id(), group_name + "/values", values), group_name + "/values");
      }
      // Buffered data may fail to reach the file only when it is flushed.
      check(H5Fflush(file.Id(), H5F_SCOPE_LOCAL) >= 0, "the buffered data");
      // A failed close is a failed write. On an earlier failure the handle closes the file.
      OpenSnLogicalErrorIf(not file.Close(), "Failed to close " + file_name + ".");
    });
  ThrowIfAnyRankFailed(opensn::mpi_comm, error, operation);
}

void
DiscreteOrdinatesProblemIO::ReadAngularFluxes(
  DiscreteOrdinatesProblem& do_problem,
  const std::string& file_base,
  std::optional<std::reference_wrapper<std::vector<std::vector<double>>>> opt_dest,
  FluxSolutionRole expected_role,
  AdjointFluxOrientation expected_orientation)
{
  const auto& grid = do_problem.GetGrid();
  const auto& discretization = do_problem.GetSpatialDiscretization();
  const auto& groupsets = do_problem.GetGroupsets();
  // A file that replaces the problem's own angular fluxes must match the problem's mode.
  const auto problem_is_adjoint =
    opt_dest.has_value() ? std::nullopt : std::optional<bool>(do_problem.IsAdjoint());

  // Per groupset, 1 if a file read on this rank has no quadrature to check for it (older files).
  std::vector<std::uint64_t> unchecked_groupsets;
  // The same flags over every rank, allocated with them before any collective of the read.
  std::vector<std::uint64_t> global_unchecked;
  // Every file of the set must record the same solution provenance.
  SetProvenanceCheck provenance;

  // Checks the counts and quadrature of one groupset of `file` against the problem.
  const auto check_groupset = [&](const hid_t file,
                                  const std::string& file_name,
                                  const std::size_t gs_index,
                                  const LBSGroupset& groupset)
  {
    const auto gs = std::to_string(groupset.id);
    const auto group_name = "groupset_" + gs;
    const auto& quadrature = groupset.quadrature;
    const auto num_gs_dirs = quadrature->GetNumAngles();
    const auto num_gs_groups = groupset.GetNumGroups();

    uint64_t file_num_gs_dirs = 0;
    unsigned int file_num_gs_groups = 0;
    OpenSnLogicalErrorIf(
      not H5ReadAttribute(file, group_name + "/num_directions", file_num_gs_dirs) or
        not H5ReadAttribute(file, group_name + "/num_groups", file_num_gs_groups),
      "Failed to read the metadata of groupset " + gs + " from " + file_name + ".");
    OpenSnLogicalErrorIf(file_num_gs_dirs != num_gs_dirs,
                         "Incompatible number of groupset angles found in file " + file_name +
                           " for groupset " + gs + ".");
    OpenSnLogicalErrorIf(file_num_gs_groups != num_gs_groups,
                         "Incompatible number of groupset groups found in file " + file_name +
                           " for groupset " + gs + ".");

    // A quadrature with the same number of directions is not necessarily the same quadrature.
    // Files that record the number of files in their set are always written with it; only older
    // files may lack it.
    const bool has_omegas = H5Has(file, group_name + "/omegas");
    const bool has_weights = H5Has(file, group_name + "/weights");
    OpenSnLogicalErrorIf(
      has_omegas != has_weights,
      "Incomplete quadrature of groupset " + gs + " in " + file_name + ": it has " +
        (has_omegas ? "directions but no weights." : "weights but no directions."));
    OpenSnLogicalErrorIf(not has_omegas and H5Aexists(file, "num_partitions") > 0,
                         "Missing quadrature of groupset " + gs + " in " + file_name + ".");
    if (has_omegas)
    {
      // The extents are checked against the problem's quadrature before the data are read.
      std::vector<double> omegas, weights;
      OpenSnLogicalErrorIf(
        not H5ReadDataset1D<double>(
          file, group_name + "/omegas", omegas, std::uint64_t{3} * num_gs_dirs) or
          not H5ReadDataset1D<double>(
            file, group_name + "/weights", weights, std::uint64_t{num_gs_dirs}),
        "Failed to read the quadrature of groupset " + gs + " from " + file_name +
          ", or its size does not match the problem's quadrature.");
      OpenSnLogicalErrorIf(
        std::any_of(
          omegas.begin(), omegas.end(), [](double value) { return not std::isfinite(value); }) or
          std::any_of(
            weights.begin(), weights.end(), [](double value) { return not std::isfinite(value); }),
        "The quadrature of groupset " + gs + " in " + file_name + " contains a non-finite value.");
      const auto& problem_weights = quadrature->GetWeights();
      size_t mismatch = num_gs_dirs;
      for (size_t n = 0; n < num_gs_dirs and mismatch == num_gs_dirs; ++n)
      {
        const Vector3 file_omega(omegas[3 * n], omegas[3 * n + 1], omegas[3 * n + 2]);
        if ((quadrature->GetOmega(n) - file_omega).NormSquare() > 1.0e-20 or
            std::fabs(weights[n] - problem_weights[n]) > 1.0e-10 * std::fabs(problem_weights[n]))
          mismatch = n;
      }
      OpenSnLogicalErrorIf(mismatch < num_gs_dirs,
                           "The angular quadrature of groupset " + gs + " in " + file_name +
                             " differs from the problem's quadrature (direction " +
                             std::to_string(mismatch) + ").");
    }
    else
      unchecked_groupsets[gs_index] = 1;
  };

  // Rank-local setup, including the result and the reader's arguments, runs before any collective
  // of the read, and a failure on one rank is raised on every rank. The result, one vector per
  // groupset, is published only after every file has been read and every local cell found.
  std::string operation;
  std::vector<CellwiseDataset> datasets;
  std::vector<std::vector<double>> result;
  std::function<void(hid_t, const std::string&)> validate_file;
  std::function<void(std::size_t, const Cell&, std::size_t, const double*)> scatter;
  const auto setup_error = CaptureError(
    [&]
    {
      operation = "Reading angular fluxes from " + file_base;
      log.Log() << operation;
      unchecked_groupsets.assign(groupsets.size(), 0);
      global_unchecked.assign(groupsets.size(), 0);
      for (const auto& groupset : groupsets)
      {
        datasets.push_back({"groupset_" + std::to_string(groupset.id) + "/values",
                            static_cast<std::uint64_t>(groupset.quadrature->GetNumAngles()) *
                              groupset.GetNumGroups()});
        result.emplace_back(discretization.GetNumLocalDOFs(groupset.psi_uk_man_), 0.0);
      }
      validate_file = [&](const hid_t file, const std::string& file_name)
      {
        uint64_t file_num_groupsets = 0;
        OpenSnLogicalErrorIf(not H5ReadAttribute(file, "num_groupsets", file_num_groupsets),
                             "Failed to read the angular-flux metadata from " + file_name + ".");
        provenance.Add(CheckSolutionProvenance(
                         file, file_name, expected_role, expected_orientation, problem_is_adjoint),
                       file_name);
        OpenSnLogicalErrorIf(file_num_groupsets != groupsets.size(),
                             "Incompatible number of groupsets found in file " + file_name + ".");
        for (std::size_t gs = 0; gs < groupsets.size(); ++gs)
          check_groupset(file, file_name, gs, groupsets[gs]);
      };
      scatter =
        [&](const std::size_t gs, const Cell& cell, const std::size_t node, const double* values)
      {
        const auto& groupset = groupsets[gs];
        const auto num_gs_dirs = groupset.quadrature->GetNumAngles();
        const auto num_gs_groups = groupset.GetNumGroups();
        auto& psi = result[gs];
        for (size_t n = 0; n < num_gs_dirs; ++n)
          for (unsigned int g = 0; g < num_gs_groups; ++g)
            psi[discretization.MapDOFLocal(cell, node, groupset.psi_uk_man_, n, g)] =
              values[n * num_gs_groups + g];
      };
    });
  ThrowIfAnyRankFailed(opensn::mpi_comm, setup_error, operation);

  ReadCellwiseFileSet(file_base,
                      false,
                      datasets,
                      *grid,
                      discretization,
                      validate_file,
                      scatter,
                      opensn::mpi_comm,
                      operation);
  provenance.Agree(opensn::mpi_comm, operation);

  // Reported once from rank 0, since the files without a quadrature may be read on any rank. Each
  // groupset is counted once, however many files lack its quadrature.
  opensn::mpi_comm.all_reduce(unchecked_groupsets.data(),
                              static_cast<int>(unchecked_groupsets.size()),
                              global_unchecked.data(),
                              mpi::op::max<std::uint64_t>());
  const auto num_unchecked_quadratures = std::count_if(
    global_unchecked.begin(), global_unchecked.end(), [](std::uint64_t flag) { return flag != 0; });
  // Best effort: a failed log must not keep this rank from the next collective.
  if (num_unchecked_quadratures > 0)
  {
    try
    {
      log.Log0Warning() << num_unchecked_quadratures << " groupset(s) in the files of " << file_base
                        << " were written without their quadrature and cannot be checked "
                           "against the problem's quadrature";
    }
    catch (...) // NOLINT(bugprone-empty-catch)
    {
      // The log is dropped without building an error message, which could itself fail.
    }
  }

  if (opt_dest.has_value())
  {
    opt_dest.value().get() = std::move(result);
    return;
  }
  // The rest of the problem's solution is brought to the solver orientation of the file before the
  // file's angular flux replaces the stored one, so that the loaded values are not reoriented.
  do_problem.RestoreAdjointSolutionOrientation();
  // The file holds the nodal order; the storage converts it to its own layout.
  auto& psi = do_problem.GetPsiNewLocal();
  for (size_t gs = 0; gs < result.size(); ++gs)
    psi.SetNodalVector(gs, result[gs]);
  do_problem.ClearBoundaryInflow();
}

} // namespace opensn
