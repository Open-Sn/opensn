// SPDX-FileCopyrightText: 2024 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#include "modules/linear_boltzmann_solvers/lbs_problem/point_source/point_source.h"
#include "modules/linear_boltzmann_solvers/lbs_problem/lbs_problem.h"
#include "framework/math/spatial_weight_function.h"
#include "framework/mesh/mesh/mesh.h"
#include "framework/math/functions/function.h"
#include "framework/parameters/input_parameters.h"
#include "framework/logging/log.h"
#include "framework/utils/error.h"
#include "framework/runtime.h"
#include "framework/math/math_time_stepping.h"
#include <cmath>
#include <numeric>
#include <stdexcept>
#include <limits>

namespace opensn
{

InputParameters
PointSource::GetInputParameters()
{
  InputParameters params;

  params.AddRequiredParameterArray("location", "The (x, y, z) coordinate of the point source.");
  params.AddOptionalParameterArray(
    "strength", std::vector<double>(), "The group-wise point source strength");
  params.AddOptionalParameter<std::shared_ptr<GroupTimeFunction>>(
    "strength_function",
    std::shared_ptr<GroupTimeFunction>{},
    "Function defining group-wise strengths as a function of (group, time).");
  params.AddOptionalParameter("start_time",
                              -std::numeric_limits<double>::infinity(),
                              "Time at which the source becomes active.");
  params.AddOptionalParameter("end_time",
                              std::numeric_limits<double>::infinity(),
                              "Time at which the source becomes inactive.");

  return params;
}

std::shared_ptr<PointSource>
PointSource::Create(const ParameterBlock& params)
{
  return CreateObject<PointSource>("PointSource", params);
}

PointSource::PointSource(const InputParameters& params)
  : location_(params.GetParamVectorValue<double>("location")),
    strength_(params.GetParamVectorValue<double>("strength")),
    strength_function_(params.GetSharedPtrParam<GroupTimeFunction>("strength_function", false)),
    start_time_(params.GetParamValue<double>("start_time")),
    end_time_(params.GetParamValue<double>("end_time"))
{
  OpenSnInvalidArgumentIf(
    not(std::isfinite(location_.x) and std::isfinite(location_.y) and std::isfinite(location_.z)),
    "PointSource: The location " + location_.PrintStr() + " must have finite coordinates.");
  for (std::size_t g = 0; g < strength_.size(); ++g)
    OpenSnInvalidArgumentIf(not std::isfinite(strength_[g]),
                            "PointSource: strength[" + std::to_string(g) + "] (" +
                              ValueStr(strength_[g]) + ") is not finite.");
  OpenSnInvalidArgumentIf(std::isnan(start_time_) or std::isnan(end_time_),
                          "PointSource: start_time (" + ValueStr(start_time_) + ") and end_time (" +
                            ValueStr(end_time_) + ") cannot be NaN.");

  const bool has_strength = not strength_.empty();
  const bool has_strength_func = static_cast<bool>(strength_function_);
  OpenSnInvalidArgumentIf((has_strength ? 1 : 0) + (has_strength_func ? 1 : 0) == 0,
                          "PointSource: Specify strength or strength_function.");
  OpenSnInvalidArgumentIf((has_strength ? 1 : 0) + (has_strength_func ? 1 : 0) > 1,
                          "PointSource: Specify only one of strength or strength_function.");
  OpenSnInvalidArgumentIf(
    has_strength_func && (start_time_ != -std::numeric_limits<double>::infinity() ||
                          end_time_ != std::numeric_limits<double>::infinity()),
    "PointSource: strength_function cannot be used with start_time or end_time. Define the time "
    "dependence in the callback or omit the time bounds.");
  if (not strength_.empty() &&
      std::all_of(strength_.begin(), strength_.end(), [](double x) { return x == 0.0; }))
    log.Log0Warning() << "Point source at " << location_.PrintStr() << " "
                      << "does not have a non-zero source strength";
}

void
PointSource::Initialize(const LBSProblem& lbs_problem)
{
  if (not strength_function_)
  {
    OpenSnInvalidArgumentIf(strength_.size() != lbs_problem.GetNumGroups(),
                            "PointSource at " + location_.PrintStr() + ": strength has " +
                              std::to_string(strength_.size()) + " values, but problem \"" +
                              lbs_problem.GetName() + "\" has " +
                              std::to_string(lbs_problem.GetNumGroups()) + " groups.");
  }

  // Get info from solver
  const auto& grid = lbs_problem.GetGrid();
  const auto& discretization = lbs_problem.GetSpatialDiscretization();
  const auto& unit_cell_matrices = lbs_problem.GetUnitCellMatrices();
  const auto& ghost_unit_cell_matrices = lbs_problem.GetUnitGhostCellMatrices();

  // Point sources are allowed to be placed exactly on mesh faces/vertices. In that
  // case every cell incident on the face/vertex must subscribe to the source so
  // the source strength can be volume-weighted across the adjacent cells.
  //
  // An explicit face check makes the subscriber set work for sources on faces and
  // vertices, and keeps the uncollided treatment consistent with the collided
  // point-source treatment.
  auto PointIsInCellOrOnBoundary = [&grid](const Cell& cell, const Vector3& point)
  {
    if (grid->CheckPointInsideCell(cell, point))
      return true;

    for (size_t f = 0; f < cell.faces.size(); ++f)
      if (grid->CheckPointInsideCellFace(cell, f, point))
        return true;

    return false;
  };

  // Find local subscribers
  double total_volume = 0.0;
  std::vector<Subscriber> subscribers;
  for (const auto& cell : grid->GetLocalCells())
  {
    if (PointIsInCellOrOnBoundary(*cell, location_))
    {
      const auto& cell_mapping = discretization.GetCellMapping(*cell);
      const auto& fe_values = unit_cell_matrices[cell->local_id];

      // Map the point source to the finite element space
      Vector<double> shape_vals;
      cell_mapping.ShapeValues(location_, shape_vals);
      const auto M_inv = Inverse(fe_values.intV_shapeI_shapeJ);
      const auto node_wgts = Mult(M_inv, shape_vals);

      // Increment the total volume. Use the same unit-integral volume as for ghost cells below;
      // in curvilinear geometry it differs from the geometric cell volume.
      const double cell_volume =
        std::accumulate(fe_values.intV_shapeI.begin(), fe_values.intV_shapeI.end(), 0.0);
      total_volume += cell_volume;

      // Add to subscribers
      subscribers.push_back(Subscriber{cell_volume, cell->local_id, shape_vals, node_wgts});
    }
  }

  // If the point source lies on a partition boundary, ghost cells must be
  // added to the total volume.
  auto ghost_global_ids = grid->GetGhostGlobalIDs();
  for (uint64_t global_id : ghost_global_ids)
  {
    const auto& nbr_cell = grid->GetGlobalCell(global_id);
    if (PointIsInCellOrOnBoundary(nbr_cell, location_))
    {
      const auto& fe_values = ghost_unit_cell_matrices.at(nbr_cell.global_id);
      total_volume +=
        std::accumulate(fe_values.intV_shapeI.begin(), fe_values.intV_shapeI.end(), 0.0);
    }
  }

  // Create the actual subscriber list. The strength is the total emission rate; curvilinear
  // unit integrals omit the angular extent, so in RZ the source is a ring emitting strength / 2pi
  // per radian.
  const double measure_scale = IntegralMeasureScale(grid->GetCoordinateSystem());
  subscribers_.clear();
  for (const auto& sub : subscribers)
  {
    subscribers_.push_back({sub.volume_weight / (total_volume * measure_scale),
                            sub.cell_local_id,
                            sub.shape_values,
                            sub.node_weights});

    std::stringstream ss;
    ss << "Point source at " << location_.PrintStr() << " assigned to cell "
       << grid->GetLocalCell(sub.cell_local_id).global_id << " with shape values [ ";
    for (const auto& value : sub.shape_values)
      ss << value << " ";
    ss << "] and volume weight " << sub.volume_weight / (total_volume * measure_scale);
    log.LogAll() << ss.str();
  }

  size_t num_local_subs = subscribers_.size();
  mpi_comm.all_reduce(num_local_subs, num_global_subscribers_, mpi::op::sum<size_t>());

  // Catch and gracefully exit if the source has no subscribing cells.
  OpenSnInvalidArgumentIf(num_global_subscribers_ == 0,
                          "PointSource at " + location_.PrintStr() +
                            ": The location does not lie in any cell of the mesh.");

  log.LogAll() << "Point source has " << num_local_subs << " subscribing cells on processor "
               << mpi_comm.rank();
  log.Log() << "Point source has " << num_global_subscribers_ << " global subscribing cells";
}

bool
PointSource::IsActive(double time) const
{
  return IsTimeInWindow(time, start_time_, end_time_);
}

std::vector<double>
PointSource::GetStrength(const double time, const unsigned int num_groups) const
{
  if (strength_function_)
  {
    // Only the ranks that own the source's cells evaluate the callback, so a non-finite value is
    // left to the scalar-flux check after each groupset solve, which reports it on every rank.
    std::vector<double> values(num_groups, 0.0);
    for (unsigned int g = 0; g < num_groups; ++g)
      values[g] = (*strength_function_)(g, time);
    return values;
  }
  return strength_;
}

} // namespace opensn
