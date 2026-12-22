// SPDX-FileCopyrightText: 2024 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#include "modules/linear_boltzmann_solvers/lbs_problem/io/lbs_problem_io.h"
#include "modules/linear_boltzmann_solvers/lbs_problem/io/cellwise_file_set.h"
#include "modules/linear_boltzmann_solvers/lbs_problem/io/moment_order.h"
#include "modules/linear_boltzmann_solvers/lbs_problem/lbs_problem.h"
#include "framework/logging/log.h"
#include "framework/runtime.h"
#include "framework/mesh/mesh/mesh.h"
#include "framework/utils/collective_error.h"
#include "framework/utils/error.h"
#include "framework/utils/hdf_utils.h"
#include <algorithm>
#include <climits>
#include <cstddef>
#include <cstdint>
#include <optional>
#include <span>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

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

  const auto& grid = lbs_problem.GetGrid();
  const auto& discretization = lbs_problem.GetSpatialDiscretization();
  const auto& transport_views = lbs_problem.GetCellTransportViews();
  const auto num_moments = lbs_problem.GetNumMoments();
  const auto num_groups = lbs_problem.GetNumGroups();
  // The file omits padding and orders unknowns by node, moment and group.
  const auto num_local_dofs = discretization.GetNumLocalNodes() * num_moments * num_groups;
  const auto num_vector_entries = lbs_problem.GetFluxMomentLayout().GetStorageSize();

  // Every rank checks its source before any rank opens its file, since H5F_ACC_TRUNC discards
  // existing data, so a rejected call leaves an existing set untouched.
  std::string operation;
  std::vector<std::int64_t> harmonics;
  auto error = CaptureError(
    [&]
    {
      operation = "Writing flux moments to " + file_base;
      OpenSnLogicalErrorIf(src.size() != num_vector_entries,
                           "The flux moments vector has " + std::to_string(src.size()) +
                             " values, but the problem has " + std::to_string(num_vector_entries) +
                             " local flux moments, including padding.");
      // The degree and order of each moment, so that a reader can match the moments by harmonic.
      harmonics = detail::MomentHarmonics(lbs_problem);
    });
  ThrowIfAnyRankFailed(opensn::mpi_comm, error, operation);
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

      check(H5CreateAttribute(file.Id(), "num_moments", num_moments), "num_moments");
      check(H5CreateAttribute(file.Id(), "num_groups", num_groups), "num_groups");
      check(H5WriteDataset1D(file.Id(), "moment_harmonics", harmonics), "moment_harmonics");
      check(H5CreateAttribute(file.Id(), "solution_role", static_cast<unsigned int>(role)),
            "solution_role");
      check(
        H5CreateAttribute(file.Id(), "adjoint_orientation", static_cast<unsigned int>(orientation)),
        "adjoint_orientation");

      WriteCellwiseFileMesh(file.Id(), *grid, discretization, opensn::mpi_comm, file_set_id);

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
      check(H5WriteDataset1D(file.Id(), "values", values), "values");
      // Buffered data may fail to reach the file only when it is flushed.
      check(H5Fflush(file.Id(), H5F_SCOPE_LOCAL) >= 0, "the buffered data");
      // A failed close is a failed write. On an earlier failure the handle closes the file.
      OpenSnLogicalErrorIf(not file.Close(), "Failed to close " + file_name + ".");
    });
  ThrowIfAnyRankFailed(opensn::mpi_comm, error, operation);
}

AdjointFluxOrientation
LBSSolverIO::ReadFluxMoments(LBSProblem& lbs_problem,
                             const std::string& file_base,
                             bool single_file,
                             std::optional<std::reference_wrapper<std::vector<double>>> opt_dest,
                             FluxSolutionRole expected_role,
                             AdjointFluxOrientation expected_orientation)
{
  const auto& grid = lbs_problem.GetGrid();
  const auto& discretization = lbs_problem.GetSpatialDiscretization();
  const auto& transport_views = lbs_problem.GetCellTransportViews();
  const auto num_moments = lbs_problem.GetNumMoments();
  const auto num_groups = lbs_problem.GetNumGroups();
  // A file that replaces the problem's own flux moments must match the problem's mode.
  const auto problem_is_adjoint =
    opt_dest.has_value() ? std::nullopt : std::optional<bool>(lbs_problem.IsAdjoint());
  // Every file of the set must record the same solution provenance.
  SetProvenanceCheck provenance;
  // The problem moment of each file moment, from the harmonic labels of the files this rank read.
  // Every file of the set must record the same labels.
  std::optional<std::vector<unsigned int>> local_order;
  // Whether the files this rank read record moment labels. Every file of the set must agree.
  std::optional<bool> local_labeled;
  // The buffers of the moment-order check below: the problem moment of each file moment, then 1 if
  // the files record moment labels, reduced over the ranks; and one node's values while the
  // moments are reordered. They are allocated before any collective of the read, so that a failed
  // allocation is raised on every rank.
  std::vector<unsigned int> local_min, local_max, order, max_order;
  std::vector<double> node_values;

  // Rank-local setup, including the result and the reader's arguments, runs before any collective
  // of the read, and a failure on one rank is raised on every rank. The result is published only
  // after every file has been read and every local cell found.
  std::string operation;
  std::vector<double> result;
  std::vector<CellwiseDataset> datasets;
  std::function<void(hid_t, const std::string&)> validate_file;
  std::function<void(std::size_t, const Cell&, std::size_t, const double*)> scatter;
  const auto setup_error = CaptureError(
    [&]
    {
      operation = "Reading flux moments from " + file_base;
      log.Log() << operation;
      result.assign(lbs_problem.GetFluxMomentLayout().GetStorageSize(), 0.0);
      datasets = {{"values", static_cast<std::uint64_t>(num_moments) * num_groups}};
      local_min.assign(num_moments + 1, UINT_MAX);
      local_max.assign(num_moments + 1, 0U);
      order.assign(num_moments + 1, 0U);
      max_order.assign(num_moments + 1, 0U);
      node_values.assign(static_cast<std::size_t>(num_moments) * num_groups, 0.0);
      validate_file = [&](const hid_t file, const std::string& file_name)
      {
        unsigned int file_num_moments = 0;
        unsigned int file_num_groups = 0;
        OpenSnLogicalErrorIf(not H5ReadAttribute(file, "num_moments", file_num_moments) or
                               not H5ReadAttribute(file, "num_groups", file_num_groups),
                             "Failed to read the flux-moment metadata from " + file_name + ".");
        provenance.Add(CheckSolutionProvenance(
                         file, file_name, expected_role, expected_orientation, problem_is_adjoint),
                       file_name);
        OpenSnLogicalErrorIf(file_num_moments != num_moments,
                             "Incompatible number of moments found in file " + file_name + ".");
        OpenSnLogicalErrorIf(file_num_groups != num_groups,
                             "Incompatible number of groups found in file " + file_name + ".");
        // Only the first file of this rank warns about missing labels, so rank 0 warns once.
        auto order = detail::ReadMomentOrder(file, lbs_problem, file_name, not local_order);
        OpenSnLogicalErrorIf(local_order.has_value() and *local_order != order,
                             "The moment labels in " + file_name +
                               " differ from those of an earlier file of the set.");
        local_order = std::move(order);
        const bool labeled = H5Lexists(file, "moment_harmonics", H5P_DEFAULT) > 0;
        OpenSnLogicalErrorIf(local_labeled.has_value() and *local_labeled != labeled,
                             file_name + (labeled ? " records" : " does not record") +
                               " moment labels, but an earlier file of the set " +
                               (labeled ? "does not." : "does."));
        local_labeled = labeled;
      };
      scatter =
        [&](std::size_t /*dataset*/, const Cell& cell, const std::size_t node, const double* values)
      {
        const auto& transport_view = transport_views[cell.local_id];
        for (unsigned int m = 0; m < num_moments; ++m)
          for (unsigned int g = 0; g < num_groups; ++g)
            result[transport_view.MapDOF(node, m, g)] =
              values[static_cast<size_t>(m) * num_groups + g];
      };
    });
  ThrowIfAnyRankFailed(opensn::mpi_comm, setup_error, operation);
  ReadCellwiseFileSet(file_base,
                      single_file,
                      datasets,
                      *grid,
                      discretization,
                      validate_file,
                      scatter,
                      opensn::mpi_comm,
                      operation);

  const auto set_provenance = provenance.Agree(opensn::mpi_comm, operation);

  // The values were scattered in the moment order of the files, which every file of the set must
  // share, as it must share whether it records labels at all. A rank that read no file does not
  // constrain either: it gives the identity of min and max.
  // A rank that read a file has both its order and whether it records labels.
  if (local_order and local_labeled)
  {
    std::copy(local_order->begin(), local_order->end(), local_min.begin());
    std::copy(local_order->begin(), local_order->end(), local_max.begin());
    local_min[num_moments] = local_max[num_moments] = *local_labeled ? 1U : 0U;
  }
  const auto count = static_cast<int>(num_moments + 1);
  opensn::mpi_comm.all_reduce(local_min.data(), count, order.data(), mpi::op::min<unsigned int>());
  opensn::mpi_comm.all_reduce(
    local_max.data(), count, max_order.data(), mpi::op::max<unsigned int>());
  if (order[num_moments] != max_order[num_moments])
    throw std::runtime_error(operation +
                             ": some files of the set record moment labels and others do not.");
  if (order != max_order)
    throw std::runtime_error(operation + ": the files of the set record different moment labels.");

  // Move each file moment m to the problem moment order[m].
  bool identity = true;
  for (unsigned int m = 0; m < num_moments; ++m)
    identity = identity and order[m] == m;
  if (not identity)
  {
    for (const auto& cell : grid->GetLocalCells())
    {
      const auto& transport_view = transport_views[cell->local_id];
      for (std::size_t node = 0; node < discretization.GetCellNumNodes(*cell); ++node)
      {
        for (unsigned int m = 0; m < num_moments; ++m)
          for (unsigned int g = 0; g < num_groups; ++g)
            node_values[static_cast<std::size_t>(m) * num_groups + g] =
              result[transport_view.MapDOF(node, m, g)];
        for (unsigned int m = 0; m < num_moments; ++m)
          for (unsigned int g = 0; g < num_groups; ++g)
            result[transport_view.MapDOF(node, order[m], g)] =
              node_values[static_cast<std::size_t>(m) * num_groups + g];
      }
    }
  }

  if (not opt_dest.has_value())
  {
    lbs_problem.RestoreAdjointSolutionOrientation();
    lbs_problem.GetPhiOldLocal().Assign(result);
  }
  else
    opt_dest.value().get() = std::move(result);
  return set_provenance.orientation;
}

} // namespace opensn
