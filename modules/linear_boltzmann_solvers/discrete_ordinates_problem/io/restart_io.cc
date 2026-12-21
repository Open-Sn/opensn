// SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/io/discrete_ordinates_problem_io.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/discrete_ordinates_problem.h"
#include "modules/linear_boltzmann_solvers/lbs_problem/groupset/lbs_groupset.h"
#include "modules/linear_boltzmann_solvers/lbs_problem/io/lbs_problem_io.h"
#include "framework/math/quadratures/angular/angular_quadrature.h"
#include "framework/utils/error.h"
#include "framework/utils/collective_error.h"
#include "framework/utils/hdf_utils.h"
#include "framework/logging/log.h"
#include "framework/runtime.h"
#include <cmath>
#include <cstdint>
#include <optional>
#include <span>
#include <string>
#include <vector>

namespace opensn
{
namespace
{

bool
ReadSizedDoubleVector(hid_t file_id,
                      const std::string& dataset_name,
                      std::vector<double>& destination,
                      size_t expected_size,
                      const std::string& problem_name)
{
  std::uint64_t size = 0;
  if (not H5GetDataset1DSize(file_id, dataset_name, size))
    return false;
  OpenSnInvalidArgumentIf(size != expected_size,
                          problem_name + ": restart dataset `" + dataset_name + "` has size " +
                            std::to_string(size) + " but expected " +
                            std::to_string(expected_size) + ".");
  return H5ReadDataset1D(file_id, dataset_name, destination);
}

/**
 * Throws std::invalid_argument with `message` if `condition` holds. The reader uses it in the
 * lambda that holds its rank-local work, where the error macros would name the lambda.
 */
void
ThrowInvalidArgumentIf(bool condition, const std::string& message)
{
  if (condition)
    throw std::invalid_argument(message);
}

// A nodal vector of the expected length may still index different directions or groups.
// Store (omega_x, omega_y, omega_z, weight) in the order of the angular flux.
bool
WriteAngularLayout(hid_t file_id, const LBSGroupset& gs)
{
  const auto suffix = "_gs" + std::to_string(gs.id);
  const auto& quad = *gs.quadrature;
  std::vector<double> directions;
  directions.reserve(4 * quad.GetNumAngles());
  for (size_t n = 0; n < quad.GetNumAngles(); ++n)
  {
    const auto& omega = quad.GetOmega(n);
    directions.insert(directions.end(), {omega.x, omega.y, omega.z, quad.GetWeight(n)});
  }
  return H5CreateAttribute(file_id, "psi_first_group" + suffix, gs.first_group) and
         H5CreateAttribute(file_id, "psi_last_group" + suffix, gs.last_group) and
         H5WriteDataset1D(file_id, "psi_quadrature" + suffix, directions);
}

bool
AngularLayoutMatches(hid_t file_id, const LBSGroupset& gs)
{
  const auto suffix = "_gs" + std::to_string(gs.id);
  const auto name = "psi_quadrature" + suffix;
  const auto& quad = *gs.quadrature;
  unsigned int first = 0, last = 0;
  std::uint64_t size = 0;
  std::vector<double> directions;
  ThrowInvalidArgumentIf(
    not H5Has(file_id, name) or not H5ReadAttribute(file_id, "psi_first_group" + suffix, first) or
      not H5ReadAttribute(file_id, "psi_last_group" + suffix, last) or
      not H5GetDataset1DSize(file_id, name, size),
    "Incomplete angular quadrature in restart for groupset " + std::to_string(gs.id) + ".");
  if (first != gs.first_group or last != gs.last_group or size != 4 * quad.GetNumAngles())
    return false;
  ThrowInvalidArgumentIf(not H5ReadDataset1D(file_id, name, directions) or
                           directions.size() != size,
                         "Failed to read the restart dataset " + name + ".");
  // Match the direction and weight tolerances of ReadAngularFluxes.
  for (size_t n = 0; n < quad.GetNumAngles(); ++n)
  {
    const auto i = 4 * n;
    const Vector3 omega(directions[i], directions[i + 1], directions[i + 2]);
    const double delta = (omega - quad.GetOmega(n)).NormSquare();
    const double dw = std::abs(directions[i + 3] - quad.GetWeight(n));
    if (not std::isfinite(delta) or delta > 1.0e-20 or not std::isfinite(dw) or
        dw > 1.0e-10 * std::abs(quad.GetWeight(n)))
      return false;
  }
  return true;
}

// A rank with no angular data for this groupset has no layout to compare. A steady
// checkpoint may store only delayed flux, with different nonempty groupsets on each rank.
RestartLayoutStatus
CheckStoredLayout(hid_t file_id, const LBSGroupset& gs, size_t num_groupsets)
{
  const auto id = std::to_string(gs.id);
  if (not H5Has(file_id, "psi_new_gs" + id) and not H5Has(file_id, "psi_old_gs" + id) and
      not H5Has(file_id, "delayed_psi_old_gs" + id))
    return RestartLayoutStatus::NO_DATA;
  const auto has_layout = H5Aexists(file_id, "psi_num_groupsets");
  if (has_layout == 0)
    return RestartLayoutStatus::UNVERIFIED;
  std::uint64_t stored_groupsets = 0;
  ThrowInvalidArgumentIf(has_layout < 0 or
                           not H5ReadAttribute(file_id, "psi_num_groupsets", stored_groupsets),
                         "Failed to read the restart groupset count.");
  return stored_groupsets == num_groupsets and AngularLayoutMatches(file_id, gs)
           ? RestartLayoutStatus::MATCHES
           : RestartLayoutStatus::DIFFERS;
}

} // namespace

RestartLayoutStatus
DiscreteOrdinatesProblem::CheckRestartLayout(hid_t file_id, const LBSGroupset& gs) const
{
  return CheckStoredLayout(file_id, gs, GetNumGroupsets());
}

bool
DiscreteOrdinatesProblemIO::ReadRestartData(DiscreteOrdinatesProblem& do_problem,
                                            hid_t file_id,
                                            bool allow_transient_initialization_from_steady,
                                            bool repartitioned,
                                            bool& angular_flux_replaced,
                                            std::optional<bool> layout)
{
  angular_flux_replaced = false;
  const auto& groupsets = do_problem.GetGroupsets();
  auto& psi_local = do_problem.GetPsiNewLocal();

  // The angular flux and the lagged angular flux are staged and set only after every rank has read
  // and checked all of them, so that a failed read leaves them as they were.
  std::vector<std::optional<std::vector<double>>> staged_psi(groupsets.size());
  std::vector<std::optional<std::vector<double>>> staged_delayed_psi(groupsets.size());
  bool discard_angular_flux = false;

  // After the four common flags comes one flag per groupset for angular data without a layout.
  constexpr size_t num_common_flags = 4;
  std::vector<int> local_flags(num_common_flags + groupsets.size());

  // Each rank reads its own file. Its checks and its angular-flux reads run first, without
  // communication, and their failure is carried in the reduction that agrees on the time-dependent
  // mode. A failure on one rank is then raised on every rank without another synchronization.
  bool file_adjoint_solution_reoriented = false;
  bool file_time_dependent = do_problem.IsTimeDependent();
  bool steady_to_transient_initial_condition = false;
  bool full_time_dependent_restart = false;
  const auto local_error = CaptureLocalError(
    [&]()
    {
      bool success = true;
      if (H5Aexists(file_id, "adjoint_solution_reoriented") > 0)
        success &= H5ReadAttribute<bool>(
          file_id, "adjoint_solution_reoriented", file_adjoint_solution_reoriented);
      ThrowInvalidArgumentIf(file_adjoint_solution_reoriented and not do_problem.IsAdjoint(),
                             do_problem.GetName() +
                               ": a forward restart cannot contain a reoriented adjoint solution.");
      if (H5Aexists(file_id, "time_dependent") > 0)
        success &= H5ReadAttribute<bool>(file_id, "time_dependent", file_time_dependent);

      steady_to_transient_initial_condition = allow_transient_initialization_from_steady and
                                              do_problem.IsTimeDependent() and
                                              (not file_time_dependent);
      full_time_dependent_restart =
        do_problem.IsTimeDependent() and not steady_to_transient_initial_condition;
      ThrowInvalidArgumentIf(file_time_dependent != do_problem.IsTimeDependent() and
                               not steady_to_transient_initial_condition,
                             do_problem.GetName() +
                               ": restart time-dependent mode does not match the configured "
                               "problem mode.");
      ThrowInvalidArgumentIf(
        repartitioned and file_time_dependent,
        do_problem.GetName() +
          ": repartitioning a transient restart is not supported because delayed and local "
          "angular flux state depends on the original decomposition.");

      if (layout)
        discard_angular_flux = not layout.value();
      else
        for (size_t gsid = 0; gsid < groupsets.size(); ++gsid)
        {
          const auto status = CheckStoredLayout(file_id, groupsets[gsid], groupsets.size());
          if (status == RestartLayoutStatus::DIFFERS)
            discard_angular_flux = true;
          else if (status == RestartLayoutStatus::UNVERIFIED)
            local_flags[num_common_flags + gsid] = 1;
        }

      // A steady initial condition is read before the switch to time-dependent mode.
      ThrowInvalidArgumentIf(discard_angular_flux and
                               (file_time_dependent or do_problem.IsTimeDependent() or
                                allow_transient_initialization_from_steady),
                             do_problem.GetName() + ": restart angular quadrature or energy "
                                                    "range does not match the transient problem.");

      if (not repartitioned and not discard_angular_flux)
      {
        if (full_time_dependent_restart)
        {
          // The files hold the nodal order; the storage converts it to its own layout. Between
          // time steps the problem stores one angular flux, the state at the restart time, as
          // psi_new_gs. Files that also hold psi_old_gs, the start of the step that ended there,
          // came from an older OpenSn that kept it equal to psi_new_gs, and psi_old_gs is read
          // only without it.
          for (size_t gsid = 0; gsid < groupsets.size(); ++gsid)
          {
            const auto new_name = "psi_new_gs" + std::to_string(gsid);
            const auto old_name = "psi_old_gs" + std::to_string(gsid);
            const bool has_psi_new = H5Has(file_id, new_name);
            ThrowInvalidArgumentIf(
              not has_psi_new and not H5Has(file_id, old_name),
              do_problem.GetName() +
                ": time-dependent restart requires saved angular flux state for groupset " +
                std::to_string(gsid) + ".");

            std::vector<double> psi;
            const bool read =
              ReadSizedDoubleVector(file_id,
                                    has_psi_new ? new_name : old_name,
                                    psi,
                                    psi_local.IsAllocated(gsid) ? psi_local.Size(gsid) : 0,
                                    do_problem.GetName());
            success &= read;
            if (read and psi_local.IsAllocated(gsid))
              staged_psi[gsid] = std::move(psi);
          }
        }
        // A steady-state restart that includes the angular flux supplies it for a transient initial
        // condition. The switch to time-dependent mode keeps a stored angular flux instead of
        // reconstructing it from the flux moments.
        else if (do_problem.GetOptions().save_angular_flux)
        {
          for (size_t gsid = 0; gsid < psi_local.GetNumGroupsets(); ++gsid)
          {
            const auto new_name = "psi_new_gs" + std::to_string(gsid);
            if (not psi_local.IsAllocated(gsid) or not H5Has(file_id, new_name))
              continue;
            std::vector<double> psi_new;
            const bool read = ReadSizedDoubleVector(
              file_id, new_name, psi_new, psi_local.Size(gsid), do_problem.GetName());
            success &= read;
            if (read)
              staged_psi[gsid] = std::move(psi_new);
          }
        }
      }
      ThrowInvalidArgumentIf(not success,
                             do_problem.GetName() +
                               ": a dataset or attribute of the restart file could not be read.");
    });

  // Every rank's file must come from the same mode, so that all ranks take the same path below.
  local_flags[0] = local_error ? 1 : 0;
  local_flags[1] = file_time_dependent ? 1 : 0;
  local_flags[2] = file_time_dependent ? 0 : 1;
  local_flags[3] = discard_angular_flux ? 1 : 0;
  std::vector<int> flags(local_flags.size());
  opensn::mpi_comm.all_reduce(
    local_flags.data(), static_cast<int>(local_flags.size()), flags.data(), mpi::op::max<int>());
  OpenSnInvalidArgumentIf(flags[1] == 1 and flags[2] == 1,
                          do_problem.GetName() +
                            ": some restart files are time-dependent and others are not.");
  if (flags[0] != 0)
    ThrowLocalErrorOnEveryRank<std::invalid_argument>(local_error);
  LBSSolverIO::WarnUnverifiedRestartLayouts(std::span(flags).subspan(num_common_flags));

  if (repartitioned or flags[3])
  {
    // The angular flux and the lagged angular flux of the files follow the writer's partition or
    // angular layout and are not read. The ones that the problem holds from an earlier solve do not
    // match the loaded flux moments. Clear them, so that a transient reconstructs its angular flux
    // from the moments.
    do_problem.ZeroPsi();
    do_problem.ZeroIncomingDelayedPsi();
    if (flags[3])
      log.Log0Warning() << do_problem.GetName()
                        << ": the restart angular quadrature or energy range differs. The solve "
                           "keeps the flux moments and discards local and delayed angular flux.";

    do_problem.NormalizeLoadedAdjointSolutionOrientation(file_adjoint_solution_reoriented);
    return true;
  }

  int gs_id = 0;
  for (const auto& gs : groupsets)
  {
    if (gs.angle_agg)
    {
      // The delayed angular flux is stored in the order of the writer's sweep layout. A file whose
      // layout fingerprint differs on any rank stores it in other slots: a different feedback arc
      // set, angle aggregation, quadrature or local cell order. Files without a fingerprint were
      // written before it existed and are checked by size only.
      const auto delayed_name = "delayed_psi_old_gs" + std::to_string(gs_id);
      const auto layout_name = "delayed_psi_layout_gs" + std::to_string(gs_id);
      const size_t expected_delayed_size = gs.angle_agg->GetNumDelayedAngularDOFs().first;
      bool has_psi = false;
      bool layout_matches = true;
      std::vector<double> psi;
      const auto read_error = CaptureLocalError(
        [&]()
        {
          const auto dataset_exists = H5Lexists(file_id, delayed_name.c_str(), H5P_DEFAULT);
          const auto layout_exists = H5Aexists(file_id, layout_name.c_str());
          ThrowInvalidArgumentIf(dataset_exists < 0 or layout_exists < 0,
                                 do_problem.GetName() +
                                   ": failed to inspect the restart dataset `" + delayed_name +
                                   "` or its layout.");
          has_psi = dataset_exists > 0;
          // Older files without angular metadata predate the layout fingerprint.
          ThrowInvalidArgumentIf(
            has_psi and layout_exists == 0 and H5Aexists(file_id, "psi_num_groupsets") > 0,
            do_problem.GetName() + ": missing restart attribute `" + layout_name + "`.");
          if (layout_exists > 0)
          {
            std::uint64_t file_layout = 0;
            ThrowInvalidArgumentIf(not H5ReadAttribute(file_id, layout_name, file_layout),
                                   do_problem.GetName() +
                                     ": failed to read the restart attribute `" + layout_name +
                                     "`.");
            layout_matches = file_layout == gs.angle_agg->GetDelayedAngularDOFLayoutFingerprint();
          }
          if (has_psi)
          {
            std::uint64_t size = 0;
            const auto message =
              do_problem.GetName() + ": failed to read the restart dataset `" + delayed_name + "`.";
            ThrowInvalidArgumentIf(not H5GetDataset1DSize(file_id, delayed_name, size), message);
            layout_matches = layout_matches and size == expected_delayed_size;
            if (layout_matches)
              ThrowInvalidArgumentIf(not H5ReadDataset1D(file_id, delayed_name, psi), message);
          }
        });
      if (full_time_dependent_restart and expected_delayed_size > 0 and not has_psi)
        layout_matches = false;

      int local_flags[2] = {layout_matches ? 0 : 1, read_error ? 1 : 0};
      int flags[2] = {0, 0};
      opensn::mpi_comm.all_reduce(local_flags, 2, flags, mpi::op::max<int>());
      if (flags[1] != 0)
        ThrowLocalErrorOnEveryRank<std::invalid_argument>(read_error);
      const bool all_match = flags[0] == 0;
      if (all_match)
      {
        if (has_psi)
          staged_delayed_psi[gs_id] = std::move(psi);
      }
      else
      {
        OpenSnInvalidArgumentIf(full_time_dependent_restart,
                                do_problem.GetName() + ": the lagged angular flux `" +
                                  delayed_name +
                                  "` of the time-dependent restart does not match this problem's "
                                  "sweep layout (feedback arc set, angle aggregation or local "
                                  "cell order), angular quadrature or groupset groups.");
        log.Log0Warning() << do_problem.GetName() << ": the lagged angular flux `" << delayed_name
                          << "` of the restart does not match this problem's sweep layout, "
                             "angular quadrature or groupset groups and is not used. The solve "
                             "starts from zero lagged angular flux.";
        // A problem that has solved before still holds its own lagged flux.
        staged_delayed_psi[gs_id] = std::vector<double>(expected_delayed_size, 0.0);
      }
    }
    ++gs_id;
  }

  // Every rank has read and checked all of its angular data. Setting it can still fail on one rank,
  // for example when the storage allocates. That failure is carried in the reduction that agrees
  // whether the angular flux of every groupset was set on every rank.
  size_t num_psi_replaced = 0;
  const auto commit_error = CaptureLocalError(
    [&]()
    {
      for (size_t gsid = 0; gsid < groupsets.size(); ++gsid)
      {
        if (staged_delayed_psi[gsid])
          groupsets[gsid].angle_agg->SetOldDelayedAngularDOFsFromSTLVector(
            *staged_delayed_psi[gsid]);
        if (staged_psi[gsid])
        {
          psi_local.SetNodalVector(gsid, *staged_psi[gsid]);
          ++num_psi_replaced;
        }
      }
      do_problem.NormalizeLoadedAdjointSolutionOrientation(file_adjoint_solution_reoriented);
    });
  int local_commit_flags[2] = {commit_error ? 1 : 0, num_psi_replaced == groupsets.size() ? 0 : 1};
  int commit_flags[2] = {0, 0};
  opensn::mpi_comm.all_reduce(local_commit_flags, 2, commit_flags, mpi::op::max<int>());
  if (commit_flags[0] != 0)
    ThrowLocalErrorOnEveryRank<std::invalid_argument>(commit_error);
  angular_flux_replaced = commit_flags[1] == 0;
  // A restart that does not set the angular flux of every groupset on every rank leaves angular
  // flux from an earlier solve, which does not match the loaded flux moments. Clear all of it, so
  // that a transient reconstructs its angular flux from the moments instead of starting from it.
  if (not angular_flux_replaced)
    do_problem.ZeroPsi();

  return true;
}

bool
DiscreteOrdinatesProblemIO::WriteRestartData(const DiscreteOrdinatesProblem& do_problem,
                                             hid_t file_id)
{
  bool success = H5CreateAttribute<bool>(file_id, "time_dependent", do_problem.IsTimeDependent());
  success &= H5CreateAttribute<bool>(
    file_id, "adjoint_solution_reoriented", do_problem.IsAdjointSolutionReoriented());

  // A time-dependent restart cannot be read without the angular flux and the lagged angular
  // flux, so they are always written in time-dependent mode. Time-dependent mode keeps the angular
  // flux regardless of `save_angular_flux`.
  const bool time_dependent = do_problem.IsTimeDependent();
  const auto& restart_options = do_problem.GetOptions().restart;
  if (time_dependent and
      not(restart_options.write_delayed_psi and restart_options.write_angular_flux))
    log.Log0Warning() << do_problem.GetName()
                      << ": write_delayed_psi_to_restart and write_angular_flux_to_restart are "
                         "ignored for time-dependent restarts, which always include the angular "
                         "flux state";
  const bool write_delayed_psi = restart_options.write_delayed_psi or time_dependent;
  const bool write_angular_flux = time_dependent or (do_problem.GetOptions().save_angular_flux and
                                                     restart_options.write_angular_flux);

  if (write_angular_flux or write_delayed_psi)
    success &= H5CreateAttribute<std::uint64_t>(
      file_id, "psi_num_groupsets", do_problem.GetGroupsets().size());

  if (write_delayed_psi)
  {
    int gs_id = 0;
    for (const auto& gs : do_problem.GetGroupsets())
    {
      if (gs.angle_agg)
      {
        const auto psi = gs.angle_agg->GetOldDelayedAngularDOFsAsSTLVector();
        if (not psi.empty())
        {
          if (not write_angular_flux)
            success &= WriteAngularLayout(file_id, gs);
          const auto delayed_name = "delayed_psi_old_gs" + std::to_string(gs_id);
          success &= H5WriteDataset1D<double>(file_id, delayed_name, psi);
        }
        success &=
          H5CreateAttribute<std::uint64_t>(file_id,
                                           "delayed_psi_layout_gs" + std::to_string(gs_id),
                                           gs.angle_agg->GetDelayedAngularDOFLayoutFingerprint());
      }
      ++gs_id;
    }
  }

  if (write_angular_flux)
  {
    const auto& psi_new_local = do_problem.GetPsiNewLocal();

    // The files hold the nodal order, whatever the storage layout. The problem stores one angular
    // flux. Older OpenSn versions read psi_new_gs when a file has no psi_old_gs.
    for (size_t gsid = 0; gsid < psi_new_local.GetNumGroupsets(); ++gsid)
    {
      success &= WriteAngularLayout(file_id, do_problem.GetGroupsets()[gsid]);
      success &= H5WriteDataset1D<double>(
        file_id, "psi_new_gs" + std::to_string(gsid), psi_new_local.GetNodalVector(gsid));
    }
  }

  return success;
}

} // namespace opensn
