// SPDX-FileCopyrightText: 2024 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#include "modules/linear_boltzmann_solvers/lbs_problem/volumetric_source/volumetric_source.h"
#include "modules/linear_boltzmann_solvers/lbs_problem/lbs_problem.h"
#include "framework/math/functions/function.h"
#include "framework/mesh/mesh/cell.h"
#include "framework/mesh/mesh/mesh.h"
#include "framework/mesh/logical_volume/logical_volume.h"
#include "framework/logging/log.h"
#include "framework/runtime.h"
#include "framework/utils/collective_error.h"
#include "framework/parameters/input_parameters.h"
#include "framework/math/math_time_stepping.h"
#include "framework/utils/error.h"
#include <cmath>
#include <memory>
#include <optional>
#include <limits>
#include <string>

namespace opensn
{

int VolumetricSource::next_id_ = 0;

InputParameters
VolumetricSource::GetInputParameters()
{
  InputParameters params;

  params.AddOptionalParameterArray(
    "block_ids",
    std::vector<int>(),
    "An array of block IDs the volumetric source is present within.");
  params.AddOptionalParameterArray("group_strength",
                                   std::vector<double>(),
                                   "An array of multi-group source strength values. Note that this "
                                   "is only used when a function is not provided.");
  params.AddOptionalParameter<std::shared_ptr<LogicalVolume>>(
    "logical_volume",
    std::shared_ptr<LogicalVolume>{},
    "Handle to the logical volume the volumetric source is defined within.");
  params.AddOptionalParameter<std::shared_ptr<VectorSpatialFunction>>(
    "func",
    std::shared_ptr<VectorSpatialFunction>{},
    "VectorSpatialFunction object to be used to define the source.");
  params.AddOptionalParameter<std::shared_ptr<GroupTimeFunction>>(
    "strength_function",
    std::shared_ptr<GroupTimeFunction>{},
    "Function defining group-wise strengths as a function of (group, time).");
  params.AddOptionalParameter("start_time",
                              -std::numeric_limits<double>::infinity(),
                              "Time at which the source becomes active.");
  params.AddOptionalParameter(
    "end_time", std::numeric_limits<double>::infinity(), "Time at which the source is inactive.");

  return params;
}

std::shared_ptr<VolumetricSource>
VolumetricSource::Create(const ParameterBlock& params)
{
  return CreateObject<VolumetricSource>("VolumetricSource", params);
}

VolumetricSource::VolumetricSource(const InputParameters& params)
  : id_(next_id_++),
    block_ids_(params.GetParamVectorValue<unsigned int>("block_ids")),
    logvol_(params.GetSharedPtrParam<LogicalVolume>("logical_volume", false)),
    strength_(params.GetParamVectorValue<double>("group_strength")),
    function_(params.GetSharedPtrParam<VectorSpatialFunction>("func", false)),
    strength_function_(params.GetSharedPtrParam<GroupTimeFunction>("strength_function", false)),
    start_time_(params.GetParamValue<double>("start_time")),
    end_time_(params.GetParamValue<double>("end_time"))
{
  OpenSnInvalidArgumentIf(not logvol_ and block_ids_.empty(),
                          "VolumetricSource: Specify logical_volume, block_ids, or both.");
  OpenSnInvalidArgumentIf(std::isnan(start_time_) or std::isnan(end_time_),
                          "VolumetricSource: start_time (" + ValueStr(start_time_) +
                            ") and end_time (" + ValueStr(end_time_) + ") cannot be NaN.");
  const bool has_strength = not strength_.empty();
  const bool has_spatial_func = static_cast<bool>(function_);
  const bool has_strength_func = static_cast<bool>(strength_function_);
  OpenSnInvalidArgumentIf(
    (has_strength ? 1 : 0) + (has_spatial_func ? 1 : 0) + (has_strength_func ? 1 : 0) == 0,
    "VolumetricSource: Specify one of group_strength, func, or strength_function.");
  for (std::size_t g = 0; g < strength_.size(); ++g)
    OpenSnInvalidArgumentIf(not std::isfinite(strength_[g]),
                            "VolumetricSource: group_strength[" + std::to_string(g) + "] (" +
                              ValueStr(strength_[g]) + ") is not finite.");
  OpenSnInvalidArgumentIf(
    (has_strength ? 1 : 0) + (has_spatial_func ? 1 : 0) + (has_strength_func ? 1 : 0) > 1,
    "VolumetricSource: Specify only one of group_strength, func, or strength_function.");
  OpenSnInvalidArgumentIf(function_ and has_strength,
                          "VolumetricSource: group_strength cannot be set together with func.");
  OpenSnInvalidArgumentIf(
    has_strength_func && (start_time_ != -std::numeric_limits<double>::infinity() ||
                          end_time_ != std::numeric_limits<double>::infinity()),
    "VolumetricSource: strength_function cannot be used with start_time or end_time. Define the "
    "time dependence in the callback or omit the time bounds.");
}

void
VolumetricSource::Initialize(const LBSProblem& lbs_problem)
{
  // Set the source strength vector
  if (not function_ and not strength_function_ and not strength_.empty())
    OpenSnInvalidArgumentIf(strength_.size() != lbs_problem.GetNumGroups(),
                            "VolumetricSource: group_strength has " +
                              std::to_string(strength_.size()) + " values, but problem \"" +
                              lbs_problem.GetName() + "\" has " +
                              std::to_string(lbs_problem.GetNumGroups()) + " groups.");

  auto grid = lbs_problem.GetGrid();
  // Set cell subscribers based on logical volumes, block IDs, or both
  subscribers_.clear();
  if (logvol_ and block_ids_.empty())
  {
    std::set<unsigned int> blk_ids;
    for (const auto& cell : grid->GetLocalCells())
    {
      if (logvol_->Inside(cell->centroid))
      {
        blk_ids.insert(cell->block_id);
        subscribers_.push_back(cell->local_id);
      }
    }
  }
  else if (not logvol_ and not block_ids_.empty())
  {
    for (const auto& cell : grid->GetLocalCells())
    {
      if (std::find(block_ids_.begin(), block_ids_.end(), cell->block_id) != block_ids_.end())
        subscribers_.push_back(cell->local_id);
    }
  }
  else
  {
    for (const auto& cell : grid->GetLocalCells())
    {
      if (logvol_->Inside(cell->centroid) and
          std::find(block_ids_.begin(), block_ids_.end(), cell->block_id) != block_ids_.end())
        subscribers_.push_back(cell->local_id);
    }
  }

  is_subscriber_.assign(grid->GetLocalCellCount(), false);
  for (const auto local_id : subscribers_)
    is_subscriber_[local_id] = true;

  // Only the ranks that own subscribing cells evaluate the function, so a function that returns
  // the wrong number of group values is found here, before a solve uses it. The failure is counted
  // in the reduction of the subscriber counts, which every rank makes anyway.
  std::optional<std::string> local_error;
  if (function_ and not subscribers_.empty())
    local_error = CaptureLocalError(
      [&]()
      {
        const auto& cell = grid->GetLocalCell(subscribers_.front());
        const auto num_groups = lbs_problem.GetNumGroups();
        const auto values = (*function_)(cell.centroid, num_groups);
        OpenSnInvalidArgumentIf(values.size() != num_groups,
                                "VolumetricSource: func returned " + std::to_string(values.size()) +
                                  " group values for cell " + std::to_string(cell.global_id) +
                                  ". Expected " + std::to_string(num_groups) + ".");
      });

  num_local_subsribers_ = subscribers_.size();
  const size_t local_counts[2] = {num_local_subsribers_, local_error ? size_t{1} : size_t{0}};
  size_t global_counts[2] = {0, 0};
  mpi_comm.all_reduce(local_counts, 2, global_counts, mpi::op::sum<size_t>());
  if (global_counts[1] > 0)
    ThrowLocalErrorOnEveryRank<std::invalid_argument>(local_error);
  num_global_subscribers_ = global_counts[0];

  log.LogAllVerbose1() << "Volumetric source #" << id_ << " has " << num_local_subsribers_
                       << " subscribing cells on processor " << opensn::mpi_comm.rank();
  log.Log() << "Volumetric source #" << id_ << " has " << num_global_subscribers_
            << " total subscribing cells";
}

std::vector<double>
VolumetricSource::operator()(const Cell& cell,
                             const Vector3& xyz,
                             const unsigned int num_groups) const
{
  return Evaluate(cell, xyz, num_groups, 0.0);
}

std::vector<double>
VolumetricSource::Evaluate(const Cell& cell,
                           const Vector3& xyz,
                           const unsigned int num_groups,
                           const double time) const
{
  if (cell.local_id >= is_subscriber_.size() or not is_subscriber_[cell.local_id])
    return std::vector<double>(num_groups, 0.0); // NOLINT

  if (not function_ and not strength_function_)
    return strength_;

  std::vector<double> values;
  if (function_)
    values = (*function_)(xyz, num_groups);
  else
  {
    values.resize(num_groups);
    for (unsigned int g = 0; g < num_groups; ++g)
      values[g] = (*strength_function_)(g, time);
  }

  // Non-finite values are not rejected here. Only the ranks that own the affected cells would
  // throw, and the others would wait in the next collective. The scalar-flux check after each
  // groupset solve reports them on every rank. Initialize checks the number of group values on
  // every rank. This check guards a function whose number of values depends on the position.
  if (values.size() != num_groups)
    OpenSnRuntimeError("VolumetricSource: The callback for cell " + std::to_string(cell.global_id) +
                       " returned " + std::to_string(values.size()) + " group values. Expected " +
                       std::to_string(num_groups) + ".");
  return values;
}

bool
VolumetricSource::IsActive(double time) const
{
  return IsTimeInWindow(time, start_time_, end_time_);
}

} // namespace opensn
