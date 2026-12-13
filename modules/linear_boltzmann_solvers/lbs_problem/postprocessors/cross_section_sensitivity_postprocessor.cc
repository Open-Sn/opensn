// SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#include "modules/linear_boltzmann_solvers/lbs_problem/postprocessors/cross_section_sensitivity_postprocessor.h"
#include "framework/math/spatial_discretization/finite_element/unit_cell_matrices.h"
#include "framework/parameters/input_parameters.h"
#include "framework/runtime.h"
#include "framework/utils/error.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/io/discrete_ordinates_problem_io.h"
#include "modules/linear_boltzmann_solvers/lbs_problem/io/lbs_problem_io.h"
#include "modules/linear_boltzmann_solvers/lbs_problem/compute/lbs_compute.h"
#include <algorithm>
#include <cmath>
#include <limits>
#include <map>
#include <stdexcept>
#include <utility>

namespace opensn
{

namespace
{

/// The problem's angular flux in nodal order, one vector per groupset.
std::vector<std::vector<double>>
CopyNodalAngularFlux(const DiscreteOrdinatesProblem& problem)
{
  const auto& psi = problem.GetPsiNewLocal();
  std::vector<std::vector<double>> values(psi.GetNumGroupsets());
  for (std::size_t gs = 0; gs < values.size(); ++gs)
    values[gs] = psi.GetNodalVector(gs);
  return values;
}

} // namespace

InputParameters
CrossSectionSensitivityPostprocessor::GetInputParameters()
{
  InputParameters params;
  params.AddRequiredParameter<std::shared_ptr<Problem>>("problem",
                                                        "A handle to an existing discrete "
                                                        "ordinates problem.");
  params.AddOptionalParameterArray(
    "block_ids",
    std::vector<int>{},
    "Block restriction for the postprocessor. Empty/unspecified means no block restriction.");
  params.AddOptionalParameterArray("logical_volumes",
                                   std::vector<std::shared_ptr<LogicalVolume>>{},
                                   "Logical volumes to restrict the computation to.");
  params.AddOptionalParameter<std::string>(
    "sensitivity_type", "sigma_t", "Sensitivity type: 'sigma_t', 'scatter', or 'production'.");
  params.AddOptionalParameter("group", 0, "Group for sigma_t or production sensitivities.");
  params.AddOptionalParameter("moment", 0, "Scattering moment/order for scatter sensitivities.");
  params.AddOptionalParameter(
    "ell", 0, "Alias for 'moment'. Specify either 'moment' or 'ell', not both.");
  params.AddOptionalParameter("from_group", 0, "Source group for scatter coefficient.");
  params.AddOptionalParameter("to_group", 0, "Destination group for scatter coefficient.");
  params.AddOptionalParameter("relative", false, "Return relative sensitivities x dR/dx.");
  params.AddOptionalParameter<std::string>(
    "forward_flux_moments", "", "Forward flux-moment file prefix. Empty uses current phi.");
  params.AddOptionalParameter<std::string>(
    "adjoint_flux_moments", "", "Adjoint flux-moment file prefix. Empty uses current phi.");
  params.AddOptionalParameter<std::string>(
    "forward_angular_fluxes", "", "Forward angular-flux file prefix. Empty uses current psi.");
  params.AddOptionalParameter<std::string>(
    "adjoint_angular_fluxes", "", "Adjoint angular-flux file prefix. Empty uses current psi.");
  params.AddOptionalParameter("flux_moments_single_file",
                              false,
                              "Read flux moments from a single file instead of one file per rank. "
                              "Serial runs only.");

  params.ConstrainParameterRange("sensitivity_type",
                                 AllowableRangeList::New({"sigma_t", "scatter", "production"}));
  return params;
}

std::shared_ptr<CrossSectionSensitivityPostprocessor>
CrossSectionSensitivityPostprocessor::Create(const ParameterBlock& params)
{
  return CreateObject<CrossSectionSensitivityPostprocessor>("CrossSectionSensitivityPostprocessor",
                                                            params);
}

CrossSectionSensitivityPostprocessor::CrossSectionSensitivityPostprocessor(
  const InputParameters& params)
  : do_problem_(params.GetSharedPtrParam<Problem, DiscreteOrdinatesProblem>("problem")),
    block_ids_(params.GetParamVectorValue<int>("block_ids")),
    logical_volumes_(params.GetParamVectorValue<std::shared_ptr<LogicalVolume>>("logical_volumes")),
    selected_group_(params.IsParameterValid("group")
                      ? std::make_optional(params.GetParamValue<unsigned int>("group"))
                      : std::nullopt),
    ell_(params.IsParameterValid("moment")
           ? std::make_optional(params.GetParamValue<unsigned int>("moment"))
           : (params.IsParameterValid("ell")
                ? std::make_optional(params.GetParamValue<unsigned int>("ell"))
                : std::nullopt)),
    from_group_(params.IsParameterValid("from_group")
                  ? std::make_optional(params.GetParamValue<unsigned int>("from_group"))
                  : std::nullopt),
    to_group_(params.IsParameterValid("to_group")
                ? std::make_optional(params.GetParamValue<unsigned int>("to_group"))
                : std::nullopt),
    forward_flux_moments_prefix_(params.GetParamValue<std::string>("forward_flux_moments")),
    adjoint_flux_moments_prefix_(params.GetParamValue<std::string>("adjoint_flux_moments")),
    forward_angular_fluxes_prefix_(params.GetParamValue<std::string>("forward_angular_fluxes")),
    adjoint_angular_fluxes_prefix_(params.GetParamValue<std::string>("adjoint_angular_fluxes")),
    flux_moments_single_file_(params.GetParamValue<bool>("flux_moments_single_file")),
    relative_(params.GetParamValue<bool>("relative"))
{
  const auto type = params.GetParamValue<std::string>("sensitivity_type");
  if (type == "sigma_t")
    sensitivity_type_ = SensitivityType::SIGMA_T;
  else if (type == "scatter")
    sensitivity_type_ = SensitivityType::SCATTER;
  else if (type == "production")
    sensitivity_type_ = SensitivityType::PRODUCTION;
  else
    OpenSnInvalidArgument("CrossSectionSensitivityPostprocessor: Unsupported sensitivity_type \"" +
                          type + "\". Expected \"sigma_t\", \"scatter\", or \"production\".");

  // Adjoint solves require the standard angular operators (see
  // LBSProblem::CheckConfigurationErrors), so sensitivities are only defined for them.
  for (const auto& groupset : do_problem_->GetGroupsets())
    OpenSnInvalidArgumentIf(
      groupset.quadrature->GetOperatorConstructionMethod() != OperatorConstructionMethod::STANDARD,
      "CrossSectionSensitivityPostprocessor: Cross-section sensitivities are not supported with "
      "Galerkin quadrature operators "
      "(groupset " +
        std::to_string(groupset.id) + "). Use operator_method='standard'.");

  OpenSnInvalidArgumentIf(
    selected_group_.has_value() and selected_group_.value() >= do_problem_->GetNumGroups(),
    "CrossSectionSensitivityPostprocessor: group (" + std::to_string(selected_group_.value_or(0)) +
      ") must be less than the number of groups (" + std::to_string(do_problem_->GetNumGroups()) +
      ").");
  OpenSnInvalidArgumentIf(params.IsParameterValid("moment") and params.IsParameterValid("ell"),
                          "CrossSectionSensitivityPostprocessor: Specify either moment or ell, "
                          "not both.");

  CreateSpatialRestriction();
  CreateEnergyRestriction();
  CreateScatteringMomentRestriction();
  ValidateSelectedCoefficient();

  const auto num_columns =
    sensitivity_type_ == SensitivityType::SIGMA_T
      ? groups_.size()
      : (sensitivity_type_ == SensitivityType::SCATTER ? scattering_moments_.size() : 1);
  const auto n_lvs = std::max(static_cast<std::size_t>(1), logical_volumes_.size());
  values_ = NDArray<double, 2>({n_lvs, num_columns}, 0.0);
}

void
CrossSectionSensitivityPostprocessor::CreateSpatialRestriction()
{
  const auto& grid = do_problem_->GetGrid();

  if (logical_volumes_.empty())
  {
    cell_local_ids_.resize(1);
    for (const auto& cell : grid->GetLocalCells())
      if (block_ids_.empty() or
          std::find(block_ids_.begin(), block_ids_.end(), cell->block_id) != block_ids_.end())
        cell_local_ids_[0].push_back(cell->local_id);
  }
  else
  {
    cell_local_ids_.resize(logical_volumes_.size());
    for (unsigned int i = 0; i < logical_volumes_.size(); ++i)
      cell_local_ids_[i] = GetLogicalVolumeCellIDs(logical_volumes_[i]);
  }

  for (size_t i = 0; i < cell_local_ids_.size(); ++i)
  {
    const std::uint64_t local_count = cell_local_ids_[i].size();
    std::uint64_t global_count = 0;
    mpi_comm.all_reduce(local_count, global_count, mpi::op::sum<std::uint64_t>());
    OpenSnInvalidArgumentIf(global_count == 0,
                            "CrossSectionSensitivityPostprocessor: Spatial restriction " +
                              std::to_string(i) + " does not select any mesh cells.");
  }
}

std::vector<std::uint32_t>
CrossSectionSensitivityPostprocessor::GetLogicalVolumeCellIDs(
  std::shared_ptr<LogicalVolume> log_vol) const
{
  const auto& grid = do_problem_->GetGrid();
  std::vector<std::uint32_t> cell_ids;
  for (const auto& cell : grid->GetLocalCells())
  {
    if (not log_vol->Inside(cell->centroid))
      continue;
    if (block_ids_.empty() or
        std::find(block_ids_.begin(), block_ids_.end(), cell->block_id) != block_ids_.end())
      cell_ids.push_back(cell->local_id);
  }
  return cell_ids;
}

void
CrossSectionSensitivityPostprocessor::CreateEnergyRestriction()
{
  if (selected_group_.has_value())
  {
    groups_.push_back(selected_group_.value());
  }
  else
  {
    for (unsigned int g = 0; g < do_problem_->GetNumGroups(); ++g)
      groups_.push_back(g);
  }
}

void
CrossSectionSensitivityPostprocessor::CreateScatteringMomentRestriction()
{
  if (sensitivity_type_ != SensitivityType::SCATTER)
    return;

  if (ell_.has_value())
  {
    scattering_moments_.push_back(ell_.value());
    return;
  }

  for (unsigned int ell = 0; ell <= do_problem_->GetScatteringOrder(); ++ell)
    scattering_moments_.push_back(ell);
}

void
CrossSectionSensitivityPostprocessor::ValidateSelectedCoefficient() const
{
  if (sensitivity_type_ == SensitivityType::SIGMA_T)
    return;

  if (sensitivity_type_ == SensitivityType::PRODUCTION)
  {
    OpenSnInvalidArgumentIf(not selected_group_.has_value(),
                            "CrossSectionSensitivityPostprocessor: group is required for "
                            "production sensitivities.");
    OpenSnInvalidArgumentIf(selected_group_.value() >= do_problem_->GetNumGroups(),
                            "CrossSectionSensitivityPostprocessor: group (" +
                              std::to_string(selected_group_.value()) +
                              ") must be less than the number of groups (" +
                              std::to_string(do_problem_->GetNumGroups()) + ").");
    return;
  }

  OpenSnInvalidArgumentIf(not from_group_.has_value() or not to_group_.has_value(),
                          "CrossSectionSensitivityPostprocessor: from_group and to_group are "
                          "required for scatter sensitivities.");
  OpenSnInvalidArgumentIf(from_group_.value() >= do_problem_->GetNumGroups() or
                            to_group_.value() >= do_problem_->GetNumGroups(),
                          "CrossSectionSensitivityPostprocessor: from_group (" +
                            std::to_string(from_group_.value()) + ") and to_group (" +
                            std::to_string(to_group_.value()) +
                            ") must be less than the number of groups (" +
                            std::to_string(do_problem_->GetNumGroups()) + ").");

  OpenSnInvalidArgumentIf(scattering_moments_.empty(),
                          "CrossSectionSensitivityPostprocessor: No scattering moments were "
                          "selected.");
  for (const auto ell : scattering_moments_)
    OpenSnInvalidArgumentIf(ell > do_problem_->GetScatteringOrder(),
                            "CrossSectionSensitivityPostprocessor: Scattering moment " +
                              std::to_string(ell) + " exceeds the problem's scattering order (" +
                              std::to_string(do_problem_->GetScatteringOrder()) + ").");
}

void
CrossSectionSensitivityPostprocessor::LoadAngularFluxes(
  std::vector<std::vector<double>>& forward_psi, std::vector<std::vector<double>>& adjoint_psi)
{
  // The angular flux of a problem with an uncollided flux, forward or adjoint, holds only the
  // collided part.
  OpenSnInvalidArgumentIf(
    (forward_angular_fluxes_prefix_.empty() or adjoint_angular_fluxes_prefix_.empty()) and
      do_problem_->HasUncollidedFlux(),
    "CrossSectionSensitivityPostprocessor: sigma_t sensitivities are not available with an "
    "uncollided flux, because the angular flux holds only the collided part.");

  if (forward_angular_fluxes_prefix_.empty())
  {
    OpenSnInvalidArgumentIf(do_problem_->IsAdjoint(),
                            "CrossSectionSensitivityPostprocessor: A forward angular-flux file is "
                            "required when the problem's current solution is adjoint.");
    forward_psi = CopyNodalAngularFlux(*do_problem_);
  }
  else
    DiscreteOrdinatesProblemIO::ReadAngularFluxes(*do_problem_,
                                                  forward_angular_fluxes_prefix_,
                                                  forward_psi,
                                                  FluxSolutionRole::FORWARD,
                                                  AdjointFluxOrientation::UNSPECIFIED);

  if (adjoint_angular_fluxes_prefix_.empty())
  {
    OpenSnInvalidArgumentIf(not do_problem_->IsAdjoint(),
                            "CrossSectionSensitivityPostprocessor: An adjoint angular-flux file is "
                            "required when the problem's current solution is forward.");
    OpenSnInvalidArgumentIf(not do_problem_->IsAdjointSolutionReoriented(),
                            "CrossSectionSensitivityPostprocessor: The current adjoint angular "
                            "flux is still in solver orientation. Solve the adjoint problem "
                            "first.");
    adjoint_psi = CopyNodalAngularFlux(*do_problem_);
  }
  else
    DiscreteOrdinatesProblemIO::ReadAngularFluxes(*do_problem_,
                                                  adjoint_angular_fluxes_prefix_,
                                                  adjoint_psi,
                                                  FluxSolutionRole::ADJOINT,
                                                  AdjointFluxOrientation::PHYSICAL);

  OpenSnInvalidArgumentIf(forward_psi.empty() or adjoint_psi.empty(),
                          "CrossSectionSensitivityPostprocessor: sigma_t sensitivities require "
                          "forward and adjoint angular fluxes.");
  OpenSnInvalidArgumentIf(forward_psi.size() != adjoint_psi.size(),
                          "CrossSectionSensitivityPostprocessor: The forward and adjoint angular "
                          "fluxes have different groupset counts (" +
                            std::to_string(forward_psi.size()) + " and " +
                            std::to_string(adjoint_psi.size()) + ").");
  for (size_t gs = 0; gs < forward_psi.size(); ++gs)
    OpenSnInvalidArgumentIf(forward_psi[gs].size() != adjoint_psi[gs].size(),
                            "CrossSectionSensitivityPostprocessor: The forward and adjoint angular "
                            "fluxes of groupset " +
                              std::to_string(gs) + " have different sizes (" +
                              std::to_string(forward_psi[gs].size()) + " and " +
                              std::to_string(adjoint_psi[gs].size()) + ").");
}

void
CrossSectionSensitivityPostprocessor::LoadFluxMoments(std::vector<double>& forward_phi,
                                                      std::vector<double>& adjoint_phi)
{
  if (forward_flux_moments_prefix_.empty())
  {
    OpenSnInvalidArgumentIf(do_problem_->IsAdjoint(),
                            "CrossSectionSensitivityPostprocessor: A forward flux-moment file is "
                            "required when the problem's current solution is adjoint.");
    const auto phi_new = std::as_const(do_problem_->GetPhiNewLocal()).Data();
    forward_phi.assign(phi_new.begin(), phi_new.end());
  }
  else
    LBSSolverIO::ReadFluxMoments(*do_problem_,
                                 forward_flux_moments_prefix_,
                                 flux_moments_single_file_,
                                 forward_phi,
                                 FluxSolutionRole::FORWARD,
                                 AdjointFluxOrientation::UNSPECIFIED);

  if (adjoint_flux_moments_prefix_.empty())
  {
    OpenSnInvalidArgumentIf(not do_problem_->IsAdjoint(),
                            "CrossSectionSensitivityPostprocessor: An adjoint flux-moment file is "
                            "required when the problem's current solution is forward.");
    OpenSnInvalidArgumentIf(not do_problem_->IsAdjointSolutionReoriented(),
                            "CrossSectionSensitivityPostprocessor: The current adjoint flux "
                            "moments are still in solver orientation. Solve the adjoint problem "
                            "first.");
    const auto phi_new = std::as_const(do_problem_->GetPhiNewLocal()).Data();
    adjoint_phi.assign(phi_new.begin(), phi_new.end());
  }
  else
    LBSSolverIO::ReadFluxMoments(*do_problem_,
                                 adjoint_flux_moments_prefix_,
                                 flux_moments_single_file_,
                                 adjoint_phi,
                                 FluxSolutionRole::ADJOINT,
                                 AdjointFluxOrientation::PHYSICAL);

  OpenSnInvalidArgumentIf(forward_phi.empty() or adjoint_phi.empty(),
                          "CrossSectionSensitivityPostprocessor: Scatter and production "
                          "sensitivities require forward and adjoint flux moments.");
  OpenSnInvalidArgumentIf(forward_phi.size() != adjoint_phi.size(),
                          "CrossSectionSensitivityPostprocessor: The forward and adjoint flux "
                          "moments have different sizes (" +
                            std::to_string(forward_phi.size()) + " and " +
                            std::to_string(adjoint_phi.size()) + ").");
}

void
CrossSectionSensitivityPostprocessor::Execute()
{
  if (sensitivity_type_ == SensitivityType::SIGMA_T)
  {
    std::vector<std::vector<double>> forward_psi;
    std::vector<std::vector<double>> adjoint_psi;
    LoadAngularFluxes(forward_psi, adjoint_psi);

    for (size_t i = 0; i < cell_local_ids_.size(); ++i)
    {
      const auto sensitivities =
        ComputeTotalSensitivity(cell_local_ids_[i], forward_psi, adjoint_psi);
      for (size_t j = 0; j < sensitivities.size(); ++j)
        values_(i, j) = sensitivities[j];
    }
  }
  else
  {
    std::vector<double> forward_phi;
    std::vector<double> adjoint_phi;
    LoadFluxMoments(forward_phi, adjoint_phi);

    for (size_t i = 0; i < cell_local_ids_.size(); ++i)
    {
      const auto sensitivities =
        sensitivity_type_ == SensitivityType::SCATTER
          ? ComputeScatterSensitivity(cell_local_ids_[i], forward_phi, adjoint_phi)
          : ComputeProductionSensitivity(cell_local_ids_[i], forward_phi, adjoint_phi);
      for (size_t j = 0; j < sensitivities.size(); ++j)
        values_(i, j) = sensitivities[j];
    }
  }

  executed_ = true;
  k_eigenvalue_scaled_ = false;
}

void
CrossSectionSensitivityPostprocessor::ApplyKEigenvalueScaling(const double k_eff)
{
  OpenSnInvalidArgumentIf(k_eff <= 0.0,
                          "CrossSectionSensitivityPostprocessor: k_eff (" + ValueStr(k_eff) +
                            ") must be positive.");
  OpenSnLogicalErrorIf(not executed_,
                       "CrossSectionSensitivityPostprocessor: Call Execute before "
                       "ApplyKEigenvalueScaling.");
  OpenSnLogicalErrorIf(k_eigenvalue_scaled_,
                       "CrossSectionSensitivityPostprocessor: The sensitivities are already "
                       "k-eigenvalue scaled. Call Execute to recompute them before scaling again.");

  std::vector<double> forward_phi;
  std::vector<double> adjoint_phi;
  LoadFluxMoments(forward_phi, adjoint_phi);

  ScaleForKEigenvalueSensitivity(k_eff, ComputeFissionDenominator(forward_phi, adjoint_phi));
  k_eigenvalue_scaled_ = true;
}

std::vector<double>
CrossSectionSensitivityPostprocessor::ComputeTotalSensitivity(
  const std::vector<std::uint32_t>& cell_local_ids,
  const std::vector<std::vector<double>>& forward_psi,
  const std::vector<std::vector<double>>& adjoint_psi) const
{
  const auto& grid = do_problem_->GetGrid();
  const auto& discretization = do_problem_->GetSpatialDiscretization();
  const auto& unit_cell_matrices = do_problem_->GetUnitCellMatrices();
  const auto& groupsets = do_problem_->GetGroupsets();

  std::vector<int> group_to_column(do_problem_->GetNumGroups(), -1);
  for (size_t k = 0; k < groups_.size(); ++k)
    group_to_column[groups_[k]] = static_cast<int>(k);

  std::vector<double> local(groups_.size(), 0.0);
  for (const auto cell_id : cell_local_ids)
  {
    const auto& cell = grid->GetLocalCell(cell_id);
    const auto& fe_values = unit_cell_matrices[cell.local_id];
    const auto& xs = do_problem_->GetBlockID2XSMap().at(cell.block_id);
    const auto& sigma_t = xs->GetSigmaTotal();

    for (const auto& groupset : groupsets)
    {
      const auto gs = groupset.id;
      const auto& uk_man = groupset.psi_uk_man_;
      const auto& quadrature = groupset.quadrature;
      const auto num_gs_groups = groupset.GetNumGroups();
      const auto num_gs_angles = quadrature->GetOmegas().size();

      // The collision term enters the discrete transport equations through the consistent mass
      // matrix, so the sensitivity is W sum_ij psi^dagger_i M_ij psi_j for each direction and
      // group. A moment source Q enters each direction as Q / W, where W is the quadrature weight
      // sum, so angular inner products carry a factor W relative to moment inner products.
      const double weight_sum = quadrature->GetWeightSum();
      const auto num_nodes = discretization.GetCellNumNodes(cell);
      for (uint64_t i = 0; i < num_nodes; ++i)
        for (uint64_t j = 0; j < num_nodes; ++j)
        {
          const auto M_ij = fe_values.intV_shapeI_shapeJ(i, j);
          for (size_t n = 0; n < num_gs_angles; ++n)
          {
            const auto dof_i = discretization.MapDOFLocal(cell, i, uk_man, n, 0);
            const auto dof_j = discretization.MapDOFLocal(cell, j, uk_man, n, 0);
            const auto weight = weight_sum * quadrature->GetWeight(n) * M_ij;
            for (unsigned int gsg = 0; gsg < num_gs_groups; ++gsg)
            {
              const auto g = groupset.first_group + gsg;
              const int column = group_to_column[g];
              if (column < 0)
                continue;
              double contribution =
                -weight * adjoint_psi[gs][dof_i + gsg] * forward_psi[gs][dof_j + gsg];
              if (relative_)
                contribution *= sigma_t[g];
              local[column] += contribution;
            }
          }
        }
    }
  }

  std::vector<double> global(groups_.size(), 0.0);
  for (size_t k = 0; k < local.size(); ++k)
    mpi_comm.all_reduce(local[k], global[k], mpi::op::sum<double>());
  return global;
}

std::vector<double>
CrossSectionSensitivityPostprocessor::ComputeScatterSensitivity(
  const std::vector<std::uint32_t>& cell_local_ids,
  const std::vector<double>& forward_phi,
  const std::vector<double>& adjoint_phi) const
{
  const auto& grid = do_problem_->GetGrid();
  const auto& unit_cell_matrices = do_problem_->GetUnitCellMatrices();
  const auto& transport_views = do_problem_->GetCellTransportViews();
  const auto from_group = from_group_.value_or(0);
  const auto to_group = to_group_.value_or(0);

  const LBSGroupset* coefficient_groupset = nullptr;
  for (const auto& groupset : do_problem_->GetGroupsets())
    if (to_group >= groupset.first_group and to_group <= groupset.last_group)
    {
      coefficient_groupset = &groupset;
      break;
    }
  OpenSnInternalErrorIf(coefficient_groupset == nullptr,
                        "CrossSectionSensitivityPostprocessor: No groupset contains to_group " +
                          std::to_string(to_group) + ".");
  const auto& quadrature = *coefficient_groupset->quadrature;
  const auto& moment_map = quadrature.GetMomentToHarmonicsIndexMap();
  const auto num_moments = moment_map.size();

  // Perturbing sigma_s,ell adds sum_m M2D(n,m) phi_m to the source in direction n, which the
  // adjoint weights by W sum_n w_n psi^dagger_n, where W is the quadrature weight sum (see
  // ComputeTotalSensitivity). With the standard operators, D2M(m,n) = w_n Y_m(Omega_n) and
  // M2D(n,m) = (2 ell + 1) / W Y_m(Omega_n), so in terms of adjoint moments this is
  // (2 ell + 1) phi^dagger_m.
  std::vector<int> ell_to_column(do_problem_->GetNumMoments(), -1);
  for (size_t k = 0; k < scattering_moments_.size(); ++k)
    ell_to_column[scattering_moments_[k]] = static_cast<int>(k);

  std::vector<double> local(scattering_moments_.size(), 0.0);
  for (const auto cell_id : cell_local_ids)
  {
    const auto& cell = grid->GetLocalCell(cell_id);
    const auto& fe_values = unit_cell_matrices[cell.local_id];
    const auto& transport_view = transport_views[cell.local_id];
    const auto& xs = do_problem_->GetBlockID2XSMap().at(cell.block_id);

    for (unsigned int m = 0; m < num_moments; ++m)
    {
      const auto ell = moment_map[m].ell;
      const int column = ell < ell_to_column.size() ? ell_to_column[ell] : -1;
      if (column < 0)
        continue;

      // The relative coefficient is the cross section sigma_s,ell(from_group -> to_group), the
      // forward data, whatever mode the problem is in.
      double relative_coefficient = 1.0;
      if (relative_)
      {
        if (ell < xs->GetTransferMatrices(false).size())
          relative_coefficient = xs->GetTransferMatrix(ell, false).GetValueIJ(to_group, from_group);
        else
          relative_coefficient = 0.0;
      }

      const auto num_nodes = transport_view.GetNumNodes();
      for (int i = 0; i < num_nodes; ++i)
      {
        const double adjoint_moment =
          (2.0 * ell + 1.0) * adjoint_phi[transport_view.MapDOF(i, m, to_group)];

        for (int j = 0; j < num_nodes; ++j)
        {
          const auto dof_j = transport_view.MapDOF(j, m, from_group);
          local[column] += relative_coefficient * adjoint_moment *
                           fe_values.intV_shapeI_shapeJ(i, j) * forward_phi[dof_j];
        }
      }
    }
  }

  std::vector<double> global(scattering_moments_.size(), 0.0);
  for (size_t k = 0; k < local.size(); ++k)
    mpi_comm.all_reduce(local[k], global[k], mpi::op::sum<double>());
  return global;
}

std::vector<double>
CrossSectionSensitivityPostprocessor::GetFissionProductionMatrix(const MultiGroupXS& xs) const
{
  const auto num_groups = do_problem_->GetNumGroups();
  std::vector<double> production(static_cast<size_t>(num_groups) * num_groups, 0.0);
  if (not xs.IsFissionable())
    return production;

  // The forward data, whatever mode the problem is in. When delayed neutrons are included, the
  // production matrix is prompt only and the delayed production is added, as in the solvers.
  const auto& F = xs.GetProductionMatrix(false);
  OpenSnLogicalErrorIf(F.size() != num_groups,
                       "CrossSectionSensitivityPostprocessor: The fission production matrix has " +
                         std::to_string(F.size()) + " rows. Expected " +
                         std::to_string(num_groups) + ".");
  const bool include_delayed = UseDelayedNeutronProduction(*do_problem_);
  for (unsigned int g = 0; g < num_groups; ++g)
  {
    OpenSnLogicalErrorIf(F[g].size() != num_groups,
                         "CrossSectionSensitivityPostprocessor: Row " + std::to_string(g) +
                           " of the fission production matrix has " + std::to_string(F[g].size()) +
                           " entries. Expected " + std::to_string(num_groups) + ".");
    for (unsigned int gp = 0; gp < num_groups; ++gp)
      production[g * num_groups + gp] =
        F[g][gp] + (include_delayed ? ComputeDelayedFissionProduction(xs, g, gp) : 0.0);
  }
  return production;
}

std::vector<double>
CrossSectionSensitivityPostprocessor::ComputeProductionSensitivity(
  const std::vector<std::uint32_t>& cell_local_ids,
  const std::vector<double>& forward_phi,
  const std::vector<double>& adjoint_phi) const
{
  const auto& grid = do_problem_->GetGrid();
  const auto& unit_cell_matrices = do_problem_->GetUnitCellMatrices();
  const auto& transport_views = do_problem_->GetCellTransportViews();
  const auto num_groups = do_problem_->GetNumGroups();
  const auto group = selected_group_.value_or(0);

  // The coefficient is nu_sigma_f of the selected source group g' with the fission spectra and
  // the delayed fraction held fixed, so column g' of the fission production matrix F scales with
  // it: dF[g][g'] / d(nu_sigma_f[g']) = F[g][g'] / nu_sigma_f[g']. The relative sensitivity
  // nu_sigma_f[g'] dR/d(nu_sigma_f[g']) is therefore <phi^dagger, F[:, g'] phi_g'>.
  // Where nu_sigma_f[g'] is zero, column g' of F is zero and does not define the spectrum. The
  // relative sensitivity is then zero, but the absolute sensitivity is undefined and rejected.
  const auto no_block = std::numeric_limits<unsigned int>::max();
  auto local_zero_block = no_block;
  std::map<const MultiGroupXS*, std::vector<double>> production_by_xs;
  double local = 0.0;
  for (const auto cell_id : cell_local_ids)
  {
    const auto& cell = grid->GetLocalCell(cell_id);
    const auto& fe_values = unit_cell_matrices[cell.local_id];
    const auto& transport_view = transport_views[cell.local_id];
    const auto& xs = do_problem_->GetBlockID2XSMap().at(cell.block_id);

    if (not xs->IsFissionable())
      continue;

    const auto& nu_sigma_f = xs->GetNuSigmaF();
    OpenSnLogicalErrorIf(group >= nu_sigma_f.size(),
                         "CrossSectionSensitivityPostprocessor: group (" + std::to_string(group) +
                           ") is outside the nu_sigma_f data of block " +
                           std::to_string(cell.block_id) + ", which has " +
                           std::to_string(nu_sigma_f.size()) + " groups.");
    if (nu_sigma_f[group] == 0.0)
    {
      if (not relative_)
        local_zero_block = std::min(local_zero_block, cell.block_id);
      continue;
    }
    const double coefficient = relative_ ? 1.0 : 1.0 / nu_sigma_f[group];
    auto it = production_by_xs.find(xs.get());
    if (it == production_by_xs.end())
      it = production_by_xs.emplace(xs.get(), GetFissionProductionMatrix(*xs)).first;
    const auto& production = it->second;

    const auto num_nodes = transport_view.GetNumNodes();
    for (int i = 0; i < num_nodes; ++i)
    {
      double adjoint_fission_importance = 0.0;
      for (unsigned int g = 0; g < num_groups; ++g)
        adjoint_fission_importance +=
          production[g * num_groups + group] * adjoint_phi[transport_view.MapDOF(i, 0, g)];

      for (int j = 0; j < num_nodes; ++j)
      {
        const auto dof_j = transport_view.MapDOF(j, 0, group);
        local += coefficient * adjoint_fission_importance * fe_values.intV_shapeI_shapeJ(i, j) *
                 forward_phi[dof_j];
      }
    }
  }

  auto zero_block = no_block;
  mpi_comm.all_reduce(local_zero_block, zero_block, mpi::op::min<unsigned int>());
  OpenSnInvalidArgumentIf(zero_block != no_block,
                          "CrossSectionSensitivityPostprocessor: The absolute production "
                          "sensitivity to group " +
                            std::to_string(group) + " is undefined in block " +
                            std::to_string(zero_block) +
                            ", where nu_sigma_f of that group is zero and does not define the "
                            "fission spectrum. Use relative=True, which is zero there, or exclude "
                            "the block.");

  double global = 0.0;
  mpi_comm.all_reduce(local, global, mpi::op::sum<double>());
  return {global};
}

double
CrossSectionSensitivityPostprocessor::ComputeFissionDenominator(
  const std::vector<double>& forward_phi, const std::vector<double>& adjoint_phi) const
{
  const auto& grid = do_problem_->GetGrid();
  const auto& unit_cell_matrices = do_problem_->GetUnitCellMatrices();
  const auto& transport_views = do_problem_->GetCellTransportViews();
  const auto num_groups = do_problem_->GetNumGroups();

  // <phi^dagger, F phi> with the fission production operator the solvers apply.
  std::map<const MultiGroupXS*, std::vector<double>> production_by_xs;
  double local = 0.0;
  for (const auto& cell : grid->GetLocalCells())
  {
    const auto& xs = do_problem_->GetBlockID2XSMap().at(cell->block_id);
    if (not xs->IsFissionable())
      continue;
    auto it = production_by_xs.find(xs.get());
    if (it == production_by_xs.end())
      it = production_by_xs.emplace(xs.get(), GetFissionProductionMatrix(*xs)).first;
    const auto& production = it->second;

    const auto& fe_values = unit_cell_matrices[cell->local_id];
    const auto& transport_view = transport_views[cell->local_id];
    const auto num_nodes = transport_view.GetNumNodes();
    std::vector<double> forward_fission_source(static_cast<size_t>(num_nodes) * num_groups, 0.0);
    for (int j = 0; j < num_nodes; ++j)
    {
      for (unsigned int g = 0; g < num_groups; ++g)
        for (unsigned int gp = 0; gp < num_groups; ++gp)
          forward_fission_source[j * num_groups + g] +=
            production[g * num_groups + gp] * forward_phi[transport_view.MapDOF(j, 0, gp)];
    }

    for (int i = 0; i < num_nodes; ++i)
    {
      for (int j = 0; j < num_nodes; ++j)
      {
        const double M_ij = fe_values.intV_shapeI_shapeJ(i, j);
        for (unsigned int g = 0; g < num_groups; ++g)
          local += adjoint_phi[transport_view.MapDOF(i, 0, g)] * M_ij *
                   forward_fission_source[j * num_groups + g];
      }
    }
  }

  double global = 0.0;
  mpi_comm.all_reduce(local, global, mpi::op::sum<double>());
  return global;
}

void
CrossSectionSensitivityPostprocessor::ScaleForKEigenvalueSensitivity(const double k_eff,
                                                                     const double denominator)
{
  OpenSnInvalidArgumentIf(std::abs(denominator) == 0.0,
                          "CrossSectionSensitivityPostprocessor: The fission normalization "
                          "denominator <psi_adj,F psi> is zero.");

  const double scale = sensitivity_type_ == SensitivityType::PRODUCTION
                         ? k_eff / denominator
                         : k_eff * k_eff / denominator;
  const auto num_columns =
    sensitivity_type_ == SensitivityType::SIGMA_T
      ? groups_.size()
      : (sensitivity_type_ == SensitivityType::SCATTER ? scattering_moments_.size()
                                                       : static_cast<std::size_t>(1));

  for (size_t i = 0; i < cell_local_ids_.size(); ++i)
    for (size_t j = 0; j < num_columns; ++j)
      values_(i, j) *= scale;
}

const NDArray<double, 2>&
CrossSectionSensitivityPostprocessor::GetValue() const
{
  return values_;
}

} // namespace opensn
