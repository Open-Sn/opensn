// SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#include "modules/linear_boltzmann_solvers/uncollided_problem/uncollided_solver.h"
#include "modules/linear_boltzmann_solvers/uncollided_problem/uncollided_problem.h"
#include "framework/logging/log.h"
#include "framework/parameters/input_parameters.h"
#include "framework/runtime.h"
#include "framework/utils/error.h"
#include "framework/utils/caliper_scopes.h"
#include "caliper/cali.h"

namespace opensn
{

InputParameters
UncollidedSolver::GetInputParameters()
{
  InputParameters params = Solver::GetInputParameters();

  params.ChangeExistingParamToOptional("name", "UncollidedSolver");
  params.AddRequiredParameter<std::shared_ptr<Problem>>("problem",
                                                        "An existing uncollided problem.");
  params.AddRequiredParameter<std::string>("file_name", "Uncollided flux HDF5 file name.");
  params.AddOptionalParameter(
    "progress_interval",
    5,
    "Progress interval in percent for physical source points and rank zero's local projection "
    "work. Set to zero to disable progress reports.");
  params.AddOptionalParameter(
    "diagnostics_file",
    "",
    "Name of an HDF5 file that receives, for each point source, the scale factor and the balance "
    "residual of every ray-traced cell after the conservation correction, and the balance "
    "residual of every swept cell, which has no scale factor; with conservation_correction = "
    "false it holds no data for the sources. Not written when empty.");
  params.ConstrainParameterRange("progress_interval", AllowableRangeLowLimit::New(0));
  params.ConstrainParameterRange("progress_interval", AllowableRangeHighLimit::New(100));

  return params;
}

std::shared_ptr<UncollidedSolver>
UncollidedSolver::Create(const ParameterBlock& params)
{
  return CreateObject<UncollidedSolver>("UncollidedSolver", params);
}

UncollidedSolver::UncollidedSolver(const InputParameters& params)
  : Solver(params),
    problem_(params.GetSharedPtrParam<Problem, UncollidedProblem>("problem")),
    file_name_(params.GetParamValue<std::string>("file_name")),
    diagnostics_file_name_(params.GetParamValue<std::string>("diagnostics_file")),
    progress_interval_(params.GetParamValue<unsigned int>("progress_interval"))
{
}

void
UncollidedSolver::ValidateState() const
{
  OpenSnLogicalErrorIf(not problem_->IsBuilt(), GetName() + ": The problem has not been built.");
  problem_->ValidateConfiguration();
}

void
UncollidedSolver::InitializeSolver()
{
  CaliperPhaseScope cali_solve_phase("Solve", CaliperSolvePhaseDepth());
  CaliperRegionScope cali_uncollided("Uncollided", CaliperUncollidedScopeDepth());
  CALI_CXX_MARK_SCOPE("Initialize");
  log.Log() << "Initializing solver " << GetName();
}

void
UncollidedSolver::ExecuteSolver()
{
  CaliperPhaseScope cali_solve_phase("Solve", CaliperSolvePhaseDepth());
  CaliperRegionScope cali_uncollided("Uncollided", CaliperUncollidedScopeDepth());
  CALI_CXX_MARK_SCOPE("Execute");

  log.Log() << "Starting solver execution " << GetName();
  // Build the source points from the sources just validated, so a source changed after
  // Initialize() is used rather than a stale copy.
  problem_->BuildSourcePoints();
  problem_->AddReflectedSourcePoints();
  problem_->Execute(file_name_, progress_interval_, diagnostics_file_name_);
  log.Log() << "Finished solver execution " << GetName();
}

} // namespace opensn
