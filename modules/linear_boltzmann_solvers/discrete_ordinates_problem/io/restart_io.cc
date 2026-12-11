// SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/io/discrete_ordinates_problem_io.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/discrete_ordinates_problem.h"
#include "framework/utils/error.h"
#include "framework/utils/collective_error.h"
#include "framework/utils/hdf_utils.h"
#include "framework/logging/log.h"
#include "framework/runtime.h"
#include <cstdint>
#include <optional>
#include <string>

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
  std::vector<double> values;
  const bool success = H5ReadDataset1D<double>(file_id, dataset_name, values);
  if (success)
  {
    OpenSnInvalidArgumentIf(values.size() != expected_size,
                            problem_name + ": restart dataset `" + dataset_name + "` has size " +
                              std::to_string(values.size()) + " but expected " +
                              std::to_string(expected_size) + ".");
    destination = std::move(values);
  }
  return success;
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

} // namespace

bool
DiscreteOrdinatesProblemIO::ReadRestartData(DiscreteOrdinatesProblem& do_problem,
                                            hid_t file_id,
                                            bool allow_transient_initialization_from_steady,
                                            bool repartitioned)
{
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

      if (not repartitioned)
      {
        if (do_problem.IsTimeDependent())
        {
          if (not steady_to_transient_initial_condition)
          {
            auto& psi_old_local = do_problem.GetPsiOldLocal();
            auto& psi_new_local = do_problem.GetPsiNewLocal();
            std::vector<size_t> expected_psi_old_sizes;
            std::vector<size_t> expected_psi_new_sizes;
            expected_psi_old_sizes.reserve(psi_old_local.size());
            expected_psi_new_sizes.reserve(psi_new_local.size());
            for (const auto& psi : psi_old_local)
              expected_psi_old_sizes.push_back(psi.size());
            for (const auto& psi : psi_new_local)
              expected_psi_new_sizes.push_back(psi.size());
            psi_old_local.clear();
            psi_new_local.clear();
            psi_old_local.reserve(do_problem.GetGroupsets().size());
            psi_new_local.reserve(do_problem.GetGroupsets().size());

            for (size_t gsid = 0; gsid < do_problem.GetGroupsets().size(); ++gsid)
            {
              std::vector<double> psi_old;
              std::vector<double> psi_new;
              const auto old_name = "psi_old_gs" + std::to_string(gsid);
              const auto new_name = "psi_new_gs" + std::to_string(gsid);
              const bool has_psi_old = H5Has(file_id, old_name);
              const bool has_psi_new = H5Has(file_id, new_name);
              const size_t expected_old_size = expected_psi_old_sizes.at(gsid);
              const size_t expected_new_size = expected_psi_new_sizes.at(gsid);

              ThrowInvalidArgumentIf(
                not has_psi_old and not has_psi_new,
                do_problem.GetName() +
                  ": time-dependent restart requires saved angular flux state for groupset " +
                  std::to_string(gsid) + ".");

              if (has_psi_old)
                success &= ReadSizedDoubleVector(
                  file_id, old_name, psi_old, expected_old_size, do_problem.GetName());
              if (has_psi_new)
                success &= ReadSizedDoubleVector(
                  file_id, new_name, psi_new, expected_new_size, do_problem.GetName());
              else
                psi_new = psi_old;
              if (psi_old.empty())
                psi_old = psi_new;

              psi_old_local.push_back(std::move(psi_old));
              psi_new_local.push_back(std::move(psi_new));
            }
          }
        }

        // A steady-state restart that includes the angular flux supplies it for a transient initial
        // condition. The switch to time-dependent mode keeps a stored angular flux instead of
        // reconstructing it from the flux moments.
        if (not full_time_dependent_restart and do_problem.GetOptions().save_angular_flux)
        {
          auto& psi_old_local = do_problem.GetPsiOldLocal();
          auto& psi_new_local = do_problem.GetPsiNewLocal();
          for (size_t gsid = 0; gsid < psi_new_local.size(); ++gsid)
          {
            const auto new_name = "psi_new_gs" + std::to_string(gsid);
            if (psi_new_local[gsid].empty() or not H5Has(file_id, new_name))
              continue;
            std::vector<double> psi_new;
            success &= ReadSizedDoubleVector(
              file_id, new_name, psi_new, psi_new_local[gsid].size(), do_problem.GetName());
            if (success)
            {
              psi_new_local[gsid] = psi_new;
              if (gsid < psi_old_local.size() and psi_old_local[gsid].size() == psi_new.size())
                psi_old_local[gsid] = std::move(psi_new);
            }
          }
        }
      }
      ThrowInvalidArgumentIf(not success,
                             do_problem.GetName() +
                               ": a dataset or attribute of the restart file could not be read.");
    });

  // Every rank's file must come from the same mode, so that all ranks take the same path below.
  int local_flags[3] = {
    local_error ? 1 : 0, file_time_dependent ? 1 : 0, file_time_dependent ? 0 : 1};
  int flags[3] = {0, 0, 0};
  opensn::mpi_comm.all_reduce(local_flags, 3, flags, mpi::op::max<int>());
  OpenSnInvalidArgumentIf(flags[1] == 1 and flags[2] == 1,
                          do_problem.GetName() +
                            ": some restart files are time-dependent and others are not.");
  if (flags[0] != 0)
    ThrowLocalErrorOnEveryRank<std::invalid_argument>(local_error);

  if (repartitioned)
  {
    do_problem.NormalizeLoadedAdjointSolutionOrientation(file_adjoint_solution_reoriented);
    return true;
  }

  int gs_id = 0;
  for (const auto& gs : do_problem.GetGroupsets())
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
      const bool has_psi = H5Has(file_id, delayed_name);
      // A layout or size that differs on one rank is agreed on below, like a different layout. A
      // dataset or attribute that cannot be read is an error, carried in the same reduction.
      std::optional<std::string> read_error;
      std::vector<double> psi;
      bool layout_matches = true;
      if (H5Aexists(file_id, layout_name.c_str()) > 0)
      {
        std::uint64_t file_layout = 0;
        if (H5ReadAttribute<std::uint64_t>(file_id, layout_name, file_layout))
          layout_matches = file_layout == gs.angle_agg->GetDelayedAngularDOFLayoutFingerprint();
        else
          read_error =
            do_problem.GetName() + ": failed to read the restart attribute `" + layout_name + "`.";
      }
      if (has_psi and not read_error)
      {
        if (H5ReadDataset1D<double>(file_id, delayed_name, psi))
          layout_matches = layout_matches and psi.size() == expected_delayed_size;
        else
          read_error =
            do_problem.GetName() + ": failed to read the restart dataset `" + delayed_name + "`.";
      }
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
          gs.angle_agg->SetOldDelayedAngularDOFsFromSTLVector(psi);
      }
      else
      {
        OpenSnInvalidArgumentIf(full_time_dependent_restart,
                                do_problem.GetName() + ": the lagged angular flux `" +
                                  delayed_name +
                                  "` of the time-dependent restart does not match this problem's "
                                  "sweep layout (feedback arc set, angle aggregation, quadrature "
                                  "or local cell order).");
        log.Log0Warning() << do_problem.GetName() << ": the lagged angular flux `" << delayed_name
                          << "` of the restart does not match this problem's sweep layout and "
                             "is not used. The solve starts from zero lagged angular flux.";
      }
    }
    ++gs_id;
  }

  do_problem.NormalizeLoadedAdjointSolutionOrientation(file_adjoint_solution_reoriented);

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
  // flux, so they are always written in time-dependent mode. Time-dependent mode keeps both
  // angular-flux levels regardless of `save_angular_flux`.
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
    const auto& psi_old_local = do_problem.GetPsiOldLocal();
    const auto& psi_new_local = do_problem.GetPsiNewLocal();

    for (size_t gsid = 0; gsid < psi_old_local.size(); ++gsid)
      success &= H5WriteDataset1D<double>(
        file_id, "psi_old_gs" + std::to_string(gsid), psi_old_local.at(gsid));

    for (size_t gsid = 0; gsid < psi_new_local.size(); ++gsid)
      success &= H5WriteDataset1D<double>(
        file_id, "psi_new_gs" + std::to_string(gsid), psi_new_local.at(gsid));
  }

  return success;
}

} // namespace opensn
