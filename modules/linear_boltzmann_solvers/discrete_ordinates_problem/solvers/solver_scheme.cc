// SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/solvers/solver_scheme.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/discrete_ordinates_problem.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/iterative_methods/ags_linear_solver.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/iterative_methods/classic_richardson.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/iterative_methods/sweep_wgs_context.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/iterative_methods/wgs_linear_solver.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep/angle_set/angle_set.h"
#include "modules/linear_boltzmann_solvers/lbs_problem/groupset/lbs_groupset.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep/sweep_setup_error.h"
#include "framework/utils/error.h"
#include <algorithm>
#include <string>

namespace opensn
{

namespace
{

/// Construct a sweep chunk. All ranks report the lowest failing rank's error.
std::shared_ptr<SweepChunk>
MakeSweepChunkCollectively(const SweepChunkFactory& factory, LBSGroupset& groupset)
{
  std::shared_ptr<SweepChunk> chunk;
  detail::RunSweepSetupCollectively(
    [&] { chunk = factory(groupset); },
    [&] { return "Sweep chunk construction failed for groupset " + std::to_string(groupset.id); });
  return chunk;
}

void
UpdateSweepWorkLimits(SolverScheme& scheme, LBSGroupset& groupset)
{
  scheme.max_groupset_size = std::max(scheme.max_groupset_size, groupset.GetNumGroups());

  for (auto& angleset : *groupset.angle_agg)
  {
    const auto& spds = angleset->GetSPDS();
    const auto& levelized_spls = spds.GetLevelizedLocalSubgrid();
    for (const auto& level : levelized_spls)
      scheme.max_level_size = std::max(scheme.max_level_size, level.size());

    scheme.max_angleset_size =
      std::max(scheme.max_angleset_size, angleset->GetAngleIndices().size());
  }
}

std::shared_ptr<WGSContext>
MakeWGSContext(DiscreteOrdinatesProblem& problem,
               LBSGroupset& groupset,
               const SetSourceFunction& set_source_function,
               const SweepChunkFactory& sweep_chunk_factory)
{
  const auto& options = problem.GetOptions();
  // Flux-dependent fission (prompt and implicit delayed) stays in the operator so the WGS solve
  // converges it. In time-dependent mode the decay of the previous step's precursors is a
  // right-hand-side source.
  SourceFlags rhs_scope =
    APPLY_FIXED_SOURCES | APPLY_AGS_SCATTER_SOURCES | APPLY_AGS_FISSION_SOURCES;
  if (problem.IsTimeDependent())
    rhs_scope |= APPLY_PREVIOUS_PRECURSOR_SOURCES;
  auto sweep_chunk = MakeSweepChunkCollectively(sweep_chunk_factory, groupset);
  return std::make_shared<SweepWGSContext>(problem,
                                           groupset,
                                           set_source_function,
                                           APPLY_WGS_SCATTER_SOURCES | APPLY_WGS_FISSION_SOURCES,
                                           rhs_scope,
                                           options.verbose_inner_iterations,
                                           sweep_chunk);
}

std::shared_ptr<LinearSolver>
MakeWGSSolver(LBSGroupset& groupset,
              const std::shared_ptr<WGSContext>& wgs_context,
              bool verbose_inner_iterations)
{
  if (groupset.iterative_method == LinearSystemSolver::IterativeMethod::CLASSIC_RICHARDSON)
    return std::make_shared<ClassicRichardson>(wgs_context, verbose_inner_iterations);

  return std::make_shared<WGSLinearSolver>(wgs_context);
}

std::shared_ptr<AGSLinearSolver>
MakeAGSSolver(DiscreteOrdinatesProblem& problem,
              const std::vector<std::shared_ptr<LinearSolver>>& wgs_solvers)
{
  const auto& options = problem.GetOptions();
  auto ags_solver = std::make_shared<AGSLinearSolver>(problem, wgs_solvers);
  if (problem.GetNumGroupsets() == 1)
  {
    ags_solver->SetMaxIterations(1);
    ags_solver->SetVerbosity(false);
  }
  else
  {
    // The default for fixed-source and time-dependent solves; the power iteration solver applies
    // its own default while it executes.
    ags_solver->SetMaxIterations(options.max_ags_iterations.value_or(100));
    ags_solver->SetVerbosity(options.verbose_inner_iterations);
  }
  ags_solver->SetTolerance(options.ags_tolerance);

  return ags_solver;
}

} // namespace

SolverScheme
BuildSolvers(DiscreteOrdinatesProblem& problem,
             const SetSourceFunction& set_source_function,
             const SweepChunkFactory& sweep_chunk_factory)
{
  SolverScheme result;
  const auto& options = problem.GetOptions();

  for (size_t gsid = 0; gsid < problem.GetNumGroupsets(); ++gsid)
  {
    auto& groupset = problem.GetGroupset(gsid);
    UpdateSweepWorkLimits(result, groupset);
    result.wgs_contexts.push_back(
      MakeWGSContext(problem, groupset, set_source_function, sweep_chunk_factory));
  }

  OpenSnLogicalErrorIf(result.wgs_contexts.empty(),
                       problem.GetName() + ": Cannot initialize WGS solvers before WGS contexts.");
  OpenSnLogicalErrorIf(result.wgs_contexts.size() != problem.GetNumGroupsets(),
                       problem.GetName() + ": WGS context count does not match groupset count.");

  for (size_t gsid = 0; gsid < problem.GetNumGroupsets(); ++gsid)
  {
    auto& groupset = problem.GetGroupset(gsid);
    const auto& wgs_context = result.wgs_contexts[gsid];
    OpenSnLogicalErrorIf(not wgs_context, problem.GetName() + ": Null WGS context.");
    result.wgs_solvers.push_back(
      MakeWGSSolver(groupset, wgs_context, options.verbose_inner_iterations));
  }

  result.ags_solver = MakeAGSSolver(problem, result.wgs_solvers);
  return result;
}

} // namespace opensn
