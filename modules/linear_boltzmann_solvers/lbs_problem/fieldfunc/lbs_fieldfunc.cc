// SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#include "modules/linear_boltzmann_solvers/lbs_problem/lbs_problem.h"
#include "framework/field_functions/field_function_grid_based.h"
#include "framework/materials/multi_group_xs/multi_group_xs.h"
#include "framework/math/spatial_weight_function.h"
#include "framework/runtime.h"
#include "framework/utils/error.h"
#include <cmath>
#include <iomanip>
#include <memory>
#include <sstream>
#include <stdexcept>
#include <utility>

namespace opensn
{

std::shared_ptr<FieldFunctionGridBased>
LBSProblem::CreateScalarFluxFieldFunction(unsigned int g, unsigned int m)
{
  OpenSnLogicalErrorIf(g >= num_groups_,
                       GetName() + ": Group " + std::to_string(g) +
                         " does not exist. The problem has " + std::to_string(num_groups_) +
                         " groups.");
  OpenSnLogicalErrorIf(m >= num_moments_,
                       GetName() + ": Moment " + std::to_string(m) +
                         " does not exist. The problem has " + std::to_string(num_moments_) +
                         " moments.");

  auto ff_ptr = CreateEmptyFieldFunction(MakeScalarFluxFieldFunctionName(g, m));
  UpdateScalarFluxFieldFunction(*ff_ptr, g, m);

  const std::weak_ptr<LBSProblem> weak_owner = weak_from_this();
  ff_ptr->SetUpdateCallback(
    [weak_owner, g, m](FieldFunctionGridBased& ff)
    {
      auto owner = weak_owner.lock();
      OpenSnLogicalErrorIf(not owner,
                           "Scalar flux field function \"" + ff.GetName() +
                             "\": Cannot update it after its problem has been destroyed.");
      owner->UpdateScalarFluxFieldFunction(ff, g, m);
    },
    [weak_owner]() { return not weak_owner.expired(); });
  return ff_ptr;
}

std::shared_ptr<FieldFunctionGridBased>
LBSProblem::CreateFieldFunction(const std::string& name,
                                const std::string& xs_name,
                                const double power_normalization_target)
{
  OpenSnInvalidArgumentIf(not std::isfinite(power_normalization_target),
                          GetName() + ": power_normalization_target (" +
                            ValueStr(power_normalization_target) + ") must be finite.");
  const std::string ff_name = MakeFieldFunctionName(name);
  auto ff_ptr = CreateEmptyFieldFunction(ff_name);

  UpdateDerivedFieldFunction(*ff_ptr, xs_name, power_normalization_target);

  const std::weak_ptr<LBSProblem> weak_owner = weak_from_this();
  auto xs_name_copy = xs_name;
  ff_ptr->SetUpdateCallback(
    [weak_owner, xs_name = std::move(xs_name_copy), power_normalization_target](
      FieldFunctionGridBased& ff)
    {
      auto owner = weak_owner.lock();
      OpenSnLogicalErrorIf(not owner,
                           "Field function \"" + ff.GetName() +
                             "\": Cannot update it after its problem has been destroyed.");
      owner->UpdateDerivedFieldFunction(ff, xs_name, power_normalization_target);
    },
    [weak_owner]() { return not weak_owner.expired(); });
  return ff_ptr;
}

std::string
LBSProblem::MakeFieldFunctionName(const std::string& base_name) const
{
  std::string prefix;
  if (options_.field_function_prefix_option == "prefix")
  {
    prefix = options_.field_function_prefix;
    if (not prefix.empty())
      prefix += "_";
  }
  if (options_.field_function_prefix_option == "solver_name")
    prefix = GetName() + "_";

  return prefix + base_name;
}

std::string
LBSProblem::MakeScalarFluxFieldFunctionName(const unsigned int g, const unsigned int m) const
{
  std::ostringstream oss;
  oss << MakeFieldFunctionName("phi_g") << std::setw(3) << std::setfill('0') << static_cast<int>(g)
      << "_m" << std::setw(2) << std::setfill('0') << static_cast<int>(m);
  return oss.str();
}

std::shared_ptr<FieldFunctionGridBased>
LBSProblem::CreateEmptyFieldFunction(const std::string& name) const
{
  auto discretization = discretization_;
  return std::make_shared<FieldFunctionGridBased>(
    name, discretization, Unknown(UnknownType::SCALAR));
}

void
LBSProblem::UpdateScalarFluxFieldFunction(FieldFunctionGridBased& ff,
                                          const unsigned int g,
                                          const unsigned int m)
{
  ff.UpdateFieldVector(ComputeScalarFluxFieldFunctionData(g, m));
}

void
LBSProblem::UpdateDerivedFieldFunction(FieldFunctionGridBased& ff,
                                       const std::string& xs_name,
                                       const double power_normalization_target)
{
  std::vector<double> data_vector_local;
  if (xs_name == "power")
  {
    double local_total_power = 0.0;
    data_vector_local = ComputePowerFieldFunctionData(local_total_power);
  }
  else if (const auto specialized_data = ComputeDerivedFieldFunctionData(xs_name))
  {
    data_vector_local = *specialized_data;
  }
  else
  {
    data_vector_local = ComputeXSFieldFunctionData(xs_name);
  }

  if (power_normalization_target > 0.0)
  {
    const double scale_factor = ComputeFieldFunctionPowerScaleFactor(power_normalization_target);
    Scale(data_vector_local, scale_factor);
  }

  ff.UpdateFieldVector(data_vector_local);
}

std::vector<double>
LBSProblem::ComputeScalarFluxFieldFunctionData(const unsigned int g, const unsigned int m) const
{
  const auto& sdm = *discretization_;
  std::vector<double> data_vector_local(local_node_count_, 0.0);
  const auto phi_new_local = phi_new_local_.Data();

  for (const auto& cell : grid_->GetLocalCells())
  {
    const auto& cell_mapping = sdm.GetCellMapping(*cell);
    const size_t num_nodes = cell_mapping.GetNumNodes();
    const auto& transport_view = cell_transport_views_[cell->local_id];

    for (size_t i = 0; i < num_nodes; ++i)
    {
      const auto imapA = transport_view.MapDOF(i, m, g);
      const auto imapB = sdm.MapDOFLocal(*cell, i);
      data_vector_local[imapB] = phi_new_local[imapA];
    }
  }

  return data_vector_local;
}

double
LBSProblem::ComputeFieldFunctionPowerScaleFactor(const double power_normalization_target) const
{
  OpenSnInvalidArgumentIf(
    not std::isfinite(power_normalization_target) or power_normalization_target <= 0.0,
    GetName() + ": power_normalization_target (" + ValueStr(power_normalization_target) +
      ") must be finite and positive.");

  double local_total_power = 0.0;
  auto power_vector = ComputePowerFieldFunctionData(local_total_power);
  (void)power_vector;

  double global_total_power = 0.0;
  mpi_comm.all_reduce(local_total_power, global_total_power, mpi::op::sum<double>());
  OpenSnLogicalErrorIf(
    not std::isfinite(global_total_power) or global_total_power <= 0.0,
    GetName() + ": Power normalization requires a finite and positive global total power. It is " +
      ValueStr(global_total_power) + ".");

  const double scale_factor = power_normalization_target / global_total_power;
  OpenSnLogicalErrorIf(not std::isfinite(scale_factor) or scale_factor == 0.0,
                       GetName() + ": The power normalization scale factor (" +
                         ValueStr(scale_factor) + ") is out of range.");
  return scale_factor;
}

std::optional<std::vector<double>>
LBSProblem::ComputeDerivedFieldFunctionData(const std::string& /*xs_name*/) const
{
  return std::nullopt;
}

std::vector<double>
LBSProblem::ComputeXSFieldFunctionData(const std::string& xs_name) const
{
  const auto& sdm = *discretization_;
  std::vector<double> data_vector_local(local_node_count_, 0.0);
  const auto phi_new_local = phi_new_local_.Data();

  for (const auto& cell : grid_->GetLocalCells())
  {
    const auto& cell_mapping = sdm.GetCellMapping(*cell);
    const size_t num_nodes = cell_mapping.GetNumNodes();
    const auto& transport_view = cell_transport_views_[cell->local_id];
    const auto& xs = block_id_to_xs_map_.at(cell->block_id);
    const auto* coeffs = xs->GetByName(xs_name);

    if (coeffs == nullptr)
      continue;

    OpenSnLogicalErrorIf(coeffs->size() != num_groups_,
                         GetName() + ": Cross section \"" + xs_name + "\" has " +
                           std::to_string(coeffs->size()) + " groups. Expected " +
                           std::to_string(num_groups_) + ".");

    for (size_t i = 0; i < num_nodes; ++i)
    {
      const auto imapA = sdm.MapDOFLocal(*cell, i);

      double nodal_value = 0.0;
      for (unsigned int g = 0; g < num_groups_; ++g)
        nodal_value += coeffs->at(g) * phi_new_local[transport_view.MapDOF(i, 0, g)];

      data_vector_local[imapA] = nodal_value;
    }
  }

  return data_vector_local;
}

std::vector<double>
LBSProblem::ComputePowerFieldFunctionData(double& local_total_power) const
{
  const auto& sdm = *discretization_;
  std::vector<double> data_vector_power_local(local_node_count_, 0.0);
  local_total_power = 0.0;
  const auto phi_new_local = phi_new_local_.Data();

  for (const auto& cell : grid_->GetLocalCells())
  {
    const auto& cell_mapping = sdm.GetCellMapping(*cell);
    const size_t num_nodes = cell_mapping.GetNumNodes();
    const auto& transport_view = cell_transport_views_[cell->local_id];

    const auto& Vi = unit_cell_matrices_[cell->local_id].intV_shapeI;
    const auto& xs = block_id_to_xs_map_.at(cell->block_id);

    if (not xs->IsFissionable())
      continue;

    for (size_t i = 0; i < num_nodes; ++i)
    {
      const auto imapA = sdm.MapDOFLocal(*cell, i);

      double nodal_power = 0.0;
      for (unsigned int g = 0; g < num_groups_; ++g)
      {
        const double sigma_fg = xs->GetSigmaFission()[g];
        const double kappa_g = options_.power_default_kappa;
        nodal_power += kappa_g * sigma_fg * phi_new_local[transport_view.MapDOF(i, 0, g)];
      }

      data_vector_power_local[imapA] = nodal_power;
      local_total_power += nodal_power * Vi(i);
    }
  }

  // Report physical power: curvilinear unit integrals omit the angular extent (2*pi in RZ).
  local_total_power *= IntegralMeasureScale(grid_->GetCoordinateSystem());

  return data_vector_power_local;
}

} // namespace opensn
