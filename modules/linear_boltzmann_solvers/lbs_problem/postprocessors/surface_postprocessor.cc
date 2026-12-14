// SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#include "modules/linear_boltzmann_solvers/lbs_problem/postprocessors/surface_postprocessor.h"
#include "framework/math/spatial_discretization/finite_element/finite_element_data.h"
#include "framework/math/spatial_weight_function.h"
#include "framework/runtime.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/discrete_ordinates_problem.h"
#include <cstdint>
#include <limits>
#include <memory>
#include <stdexcept>

namespace opensn
{

namespace
{

/**
 * Integral of the incoming angular flux over a boundary face for group `g`. With a `record`, the
 * incoming angular flux is the one the last solve recorded, which is what its sweeps used and so
 * matches the outflow tallies of those sweeps. Without one, it is read from the boundary.
 */
double
ComputeInflow(const DiscreteOrdinatesProblem* record,
              const LBSGroupset& groupset,
              const Cell& cell,
              const CellMapping& cell_mapping,
              SweepBoundary& bndry,
              const std::vector<Vector<double>>& IntS_shapeI,
              const CellFace& face,
              unsigned int face_idx,
              unsigned int g)
{
  double inflow = 0;
  const auto gsg = g - groupset.first_group;
  const auto& omegas = groupset.quadrature->GetOmegas();
  const auto num_face_nodes = cell_mapping.GetNumFaceNodes(face_idx);
  for (unsigned int n = 0; n < omegas.size(); ++n)
  {
    const double wt = groupset.quadrature->GetWeight(n);
    const double mu = omegas[n].Dot(face.normal);
    if (mu >= 0.)
      continue;

    for (unsigned int fi = 0; fi < num_face_nodes; ++fi)
    {
      const auto i = cell_mapping.MapFaceNode(face_idx, fi);
      const auto& IntFi_shapeI = IntS_shapeI[face_idx](i);

      double psi = 0.0;
      if (record != nullptr)
        psi = record->GetBoundaryInflow(groupset.id, cell.local_id, face_idx, fi, n, gsg);
      else
      {
        const double* psi_ptr = bndry.PsiIncoming(cell.local_id, face_idx, fi, n, groupset.id, gsg);
        psi = (psi_ptr != nullptr) ? *psi_ptr : 0.0;
      }
      inflow += mu * wt * psi * IntFi_shapeI;
    }
  }
  return inflow;
}

} // namespace

InputParameters
SurfacePostprocessor::GetInputParameters()
{
  InputParameters params;
  params.AddRequiredParameter<std::shared_ptr<Problem>>("problem",
                                                        "A handle to an existing LBS problem.");
  params.AddRequiredParameterArray(
    "boundaries", "Boundary restriction for the postprocessor. At least one boundary is required.");
  params.AddOptionalParameterArray("logical_volumes",
                                   std::vector<std::shared_ptr<LogicalVolume>>{},
                                   "Logical volume to restrict the computation to.");
  params.AddRequiredParameter<std::string>(
    "value_type", "Type of value to compute: 'integral', 'max', 'min', or 'avg'");
  params.AddRequiredParameter<std::string>(
    "current_type", "Type of current to compute: 'incoming', 'outgoing', 'net'");
  params.AddOptionalParameter(
    "group", 0, "Single group to compute (mutually exclusive with groupset).");
  params.AddOptionalParameter(
    "groupset", 0, "Single groupset to compute (mutually exclusive with group).");

  params.ConstrainParameterRange("value_type",
                                 AllowableRangeList::New({"integral", "max", "min", "avg"}));
  params.ConstrainParameterRange("current_type",
                                 AllowableRangeList::New({"incoming", "outgoing", "net"}));

  return params;
}

std::shared_ptr<SurfacePostprocessor>
SurfacePostprocessor::Create(const ParameterBlock& params)
{
  return CreateObject<SurfacePostprocessor>("lbs::SurfacePostprocessor", params);
}

SurfacePostprocessor::SurfacePostprocessor(const InputParameters& params)
  : do_problem_(params.GetSharedPtrParam<Problem, DiscreteOrdinatesProblem>("problem")),
    boundary_names_(params.GetParamVectorValue<std::string>("boundaries")),
    logical_volumes_(params.GetParamVectorValue<std::shared_ptr<LogicalVolume>>("logical_volumes")),
    selected_group_(params.IsParameterValid("group")
                      ? std::make_optional(params.GetParamValue<unsigned int>("group"))
                      : std::nullopt),
    selected_groupset_(params.IsParameterValid("groupset")
                         ? std::make_optional(params.GetParamValue<unsigned int>("groupset"))
                         : std::nullopt)
{
  if (boundary_names_.empty())
    throw std::invalid_argument("'boundaries' must contain at least one boundary name");

  // Resolve names as the problem does, so RZ meshes use rmin, rmax, zmin, and zmax.
  for (const auto& name : boundary_names_)
  {
    const auto bid = do_problem_->FindBoundaryID(name);
    if (not bid.has_value())
      throw std::invalid_argument("Unknown boundary name '" + name + "'");
    boundary_ids_.push_back(bid.value());
  }

  if (selected_group_.has_value() && selected_groupset_.has_value())
    throw std::invalid_argument("'group' and 'groupset' cannot be specified together");

  if (selected_group_.has_value() && selected_group_.value() >= do_problem_->GetNumGroups())
    throw std::invalid_argument("'group' must be less than " +
                                std::to_string(do_problem_->GetNumGroups()));

  if (selected_groupset_.has_value() &&
      selected_groupset_.value() >= do_problem_->GetGroupsets().size())
    throw std::invalid_argument("'groupset' must be less than " +
                                std::to_string(do_problem_->GetGroupsets().size()));

  const auto value_type_str = params.GetParamValue<std::string>("value_type");
  if (value_type_str == "max")
    value_type_ = ValueType::MAX;
  else if (value_type_str == "min")
    value_type_ = ValueType::MIN;
  else if (value_type_str == "integral")
    value_type_ = ValueType::INTEGRAL;
  else if (value_type_str == "avg")
    value_type_ = ValueType::AVERAGE;

  const auto current_type_str = params.GetParamValue<std::string>("current_type");
  if (current_type_str == "incoming")
    current_type_ = CurrentType::INCOMING;
  else if (current_type_str == "outgoing")
    current_type_ = CurrentType::OUTGOING;
  else if (current_type_str == "net")
    current_type_ = CurrentType::NET;

  CreateSpatialRestriction();
  CreateEnergyRestriction();

  auto n_lvs = std::max(static_cast<std::size_t>(1), logical_volumes_.size());
  values_.resize(n_lvs);
  for (auto& vals : values_)
    vals.resize(groups_.size());
}

void
SurfacePostprocessor::CreateSpatialRestriction()
{
  const auto& grid = do_problem_->GetGrid();

  std::vector<SideFace> all_side_faces;
  for (const auto& cell : grid->GetLocalCells())
  {
    for (int f = 0; f < cell->faces.size(); ++f)
    {
      const auto& face = cell->faces[f];
      // boundary face?
      if (not face.has_neighbor)
      {
        if (std::find(boundary_ids_.begin(), boundary_ids_.end(), face.neighbor_id) !=
            boundary_ids_.end())
          all_side_faces.push_back({cell->local_id, f});
      }
    }
  }

  if (logical_volumes_.empty())
  {
    side_faces_.resize(1);
    side_faces_[0] = all_side_faces;
  }
  else
  {
    side_faces_.resize(logical_volumes_.size());
    for (unsigned int i = 0; i < logical_volumes_.size(); ++i)
      side_faces_[i] = GetLogicalVolumeSides(all_side_faces, logical_volumes_[i]);
  }

  for (std::size_t i = 0; i < side_faces_.size(); ++i)
  {
    auto n_side_faces = static_cast<std::uint64_t>(side_faces_[i].size());
    mpi_comm.all_reduce(n_side_faces, mpi::op::sum<std::uint64_t>());
    if (n_side_faces == 0)
      throw std::invalid_argument("Surface restriction " + std::to_string(i) +
                                  " selects no boundary faces");
  }
}

std::vector<SurfacePostprocessor::SideFace>
SurfacePostprocessor::GetLogicalVolumeSides(const std::vector<SideFace>& all_side_faces,
                                            std::shared_ptr<LogicalVolume> log_vol)
{
  const auto& grid = do_problem_->GetGrid();
  std::vector<SideFace> side_faces;
  for (const auto& [cell, face_idx] : all_side_faces)
  {
    const auto& face = grid->GetLocalCell(cell).faces[face_idx];
    if (log_vol->Inside(face.centroid))
      side_faces.emplace_back(cell, face_idx);
  }
  return side_faces;
}

void
SurfacePostprocessor::CreateEnergyRestriction()
{
  if (selected_group_.has_value())
  {
    const auto g = selected_group_.value();
    groups_.push_back(g);
    for (unsigned int gs_id = 0; gs_id < do_problem_->GetNumGroupsets(); gs_id++)
    {
      const auto& gs = do_problem_->GetGroupset(gs_id);
      if ((gs.first_group <= g) and (g <= gs.last_group))
      {
        groupset_ids_.push_back(gs_id);
        break;
      }
    }
  }
  else if (selected_groupset_.has_value())
  {
    const auto groupset_id = selected_groupset_.value();
    const auto& groupset = do_problem_->GetGroupsets()[groupset_id];
    for (unsigned int g = groupset.first_group; g <= groupset.last_group; ++g)
    {
      groups_.push_back(g);
      groupset_ids_.push_back(groupset_id);
    }
  }
  else
  {
    const auto& groupsets = do_problem_->GetGroupsets();
    for (unsigned int gsi = 0; gsi < groupsets.size(); ++gsi)
    {
      const auto& gs = groupsets[gsi];
      for (unsigned int g = gs.first_group; g <= gs.last_group; g++)
      {
        groups_.push_back(g);
        groupset_ids_.push_back(gsi);
      }
    }
  }
}

void
SurfacePostprocessor::Execute()
{
  // After a time step with theta < 1, the sweeps and their outflow tallies are at t^{n+theta}. The
  // recorded incoming angular flux of a boundary source is at that time too, but that of a
  // reflecting boundary is the reflection of psi^{n+1}, not what the sweeps used. The boundaries
  // and their recorded types are the same on every rank, so every rank takes the same decision.
  if (current_type_ != CurrentType::OUTGOING and do_problem_->HasBoundaryInflow() and
      not do_problem_->IsBoundaryInflowAtSolutionTime())
    for (std::size_t b = 0; b < boundary_ids_.size(); ++b)
      if (do_problem_->GetBoundaryInflowType(boundary_ids_[b]) == LBSBoundaryType::REFLECTING)
        throw std::invalid_argument(
          "SurfacePostprocessor: boundary '" + boundary_names_[b] +
          "' was reflecting in the time step with theta < 1 that produced the solution, so its "
          "incoming current is not at the time of the outflow. Compute the outgoing current, or "
          "compute incoming and net currents after a step with theta = 1.");

  // Compute the local values of every region, then reduce them all at once. The last entry flags
  // a stored angular flux that mixes two time levels (IsAngularFluxMixed()), which is local, so
  // that every rank learns whether any rank has it from the same reduction.
  const auto num_regions = side_faces_.size();
  const auto num_groups = groups_.size();
  const auto num_values = num_regions * num_groups;
  const bool mixed = do_problem_->IsAngularFluxMixed();
  std::vector<double> local;
  std::vector<double> global;
  bool mixed_on_any_rank = false;
  switch (value_type_)
  {
    case ValueType::INTEGRAL:
    case ValueType::AVERAGE:
    {
      // For an average, the areas follow the integrals.
      const bool average = value_type_ == ValueType::AVERAGE;
      local.assign(num_values + (average ? num_regions : 0) + 1, 0.0);
      for (std::size_t i = 0; i < num_regions; ++i)
      {
        AccumulateLocalCurrents(side_faces_[i], &local[i * num_groups]);
        if (average)
          local[num_values + i] = ComputeLocalArea(side_faces_[i]);
      }
      local.back() = mixed ? 1.0 : 0.0;
      global.resize(local.size());
      mpi_comm.all_reduce(
        local.data(), static_cast<int>(local.size()), global.data(), mpi::op::sum<double>());
      mixed_on_any_rank = global.back() > 0.0;
      break;
    }
    case ValueType::MAX:
    case ValueType::MIN:
    {
      // Each rank contributes +/-infinity to a region that has no local faces.
      const bool is_max = value_type_ == ValueType::MAX;
      const double inf = std::numeric_limits<double>::infinity();
      local.assign(num_values + 1, is_max ? -inf : inf);
      for (std::size_t i = 0; i < num_regions; ++i)
        AccumulateLocalCurrents(side_faces_[i], &local[i * num_groups]);
      // The flag is the extremum of 1 or 0, negated for a minimum.
      local.back() = mixed ? (is_max ? 1.0 : -1.0) : 0.0;
      global.resize(local.size());
      if (is_max)
        mpi_comm.all_reduce(
          local.data(), static_cast<int>(local.size()), global.data(), mpi::op::max<double>());
      else
        mpi_comm.all_reduce(
          local.data(), static_cast<int>(local.size()), global.data(), mpi::op::min<double>());
      mixed_on_any_rank = global.back() != 0.0;
      break;
    }
  }

  if (mixed_on_any_rank)
    throw std::invalid_argument(
      "SurfacePostprocessor: a time step failed after its sweeps began to overwrite the angular "
      "flux, so the stored solution mixes two time levels. Complete a solve before computing "
      "surface currents.");

  // Report physical rates: curvilinear unit integrals omit the angular extent (2*pi in RZ). The
  // scale is positive, so it does not change which face gives an extremum. The areas are physical
  // already.
  const double measure_scale = IntegralMeasureScale(do_problem_->GetGrid()->GetCoordinateSystem());
  for (std::size_t i = 0; i < num_regions; ++i)
  {
    const double area = value_type_ == ValueType::AVERAGE ? global[num_values + i] : 1.0;
    for (std::size_t k = 0; k < num_groups; ++k)
      values_[i][k] = area > 0.0 ? measure_scale * global[i * num_groups + k] / area : 0.0;
  }
}

void
SurfacePostprocessor::AccumulateLocalCurrents(const std::vector<SideFace>& side_faces,
                                              double* values)
{
  const auto& sdm = do_problem_->GetSpatialDiscretization();
  const auto& grid = sdm.GetGrid();
  const auto& sweep_boundaries = do_problem_->GetSweepBoundaries();
  const auto& cell_outflow_views = do_problem_->GetCellOutflowViews();
  const auto& unit_cell_matrices = do_problem_->GetUnitCellMatrices();
  const auto& groupsets = do_problem_->GetGroupsets();
  const DiscreteOrdinatesProblem* record =
    do_problem_->HasBoundaryInflow() ? do_problem_.get() : nullptr;

  for (const auto [cell_id, face_idx] : side_faces)
  {
    const auto& cell = grid->GetLocalCell(cell_id);
    const auto& cell_mapping = sdm.GetCellMapping(cell);
    const auto& outflow_view = cell_outflow_views[cell.local_id];
    const auto& IntS_shapeI = unit_cell_matrices[cell.local_id].intS_shapeI;
    const auto& face = cell.faces[face_idx];
    auto& bndry = *sweep_boundaries.at(face.neighbor_id);
    for (std::size_t k = 0; k < groups_.size(); ++k)
    {
      const auto g = groups_[k];
      const auto& groupset = groupsets[groupset_ids_[k]];

      double current = 0.0;
      if (current_type_ != CurrentType::INCOMING)
        current += outflow_view.Get(face_idx, g);
      if (current_type_ != CurrentType::OUTGOING)
        current += ComputeInflow(
          record, groupset, cell, cell_mapping, bndry, IntS_shapeI, face, face_idx, g);

      switch (value_type_)
      {
        case ValueType::INTEGRAL:
        case ValueType::AVERAGE:
          values[k] += current;
          break;
        case ValueType::MAX:
          values[k] = std::max(values[k], current);
          break;
        case ValueType::MIN:
          values[k] = std::min(values[k], current);
          break;
      }
    }
  }
}

double
SurfacePostprocessor::ComputeLocalArea(const std::vector<SideFace>& side_faces) const
{
  const auto& sdm = do_problem_->GetSpatialDiscretization();
  const auto& grid = sdm.GetGrid();
  const auto coord = sdm.GetSpatialWeightingFunction();

  double area = 0.0;
  for (const auto [cell_id, face_idx] : side_faces)
  {
    const auto& cell = grid->GetLocalCell(cell_id);
    const auto& cell_mapping = sdm.GetCellMapping(cell);
    const auto fe_face_data = cell_mapping.MakeSurfaceFiniteElementData(face_idx);
    for (const std::size_t qp : fe_face_data.GetQuadraturePointIndices())
      area += coord(fe_face_data.QPointXYZ(qp)) * fe_face_data.JxW(qp);
  }
  return area;
}

std::vector<std::vector<double>>
SurfacePostprocessor::GetValue() const
{
  return values_;
}

} // namespace opensn
