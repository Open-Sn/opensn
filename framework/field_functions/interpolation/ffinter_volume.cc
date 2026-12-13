// SPDX-FileCopyrightText: 2024 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#include "framework/field_functions/interpolation/ffinter_volume.h"
#include "framework/field_functions/field_function_grid_based.h"
#include "framework/math/spatial_discretization/spatial_discretization.h"
#include "framework/math/spatial_discretization/finite_element/finite_element_data.h"
#include "framework/data_types/vector_ghost_communicator/vector_ghost_communicator.h"
#include "framework/mesh/mesh/mesh.h"
#include "framework/logging/log.h"
#include "framework/runtime.h"
#include "framework/utils/collective_error.h"
#include <algorithm>
#include <cmath>
#include <limits>

namespace opensn
{

std::shared_ptr<FieldFunctionInterpolationVolume>
FieldFunctionInterpolationVolume::Create()
{
  return std::make_shared<FieldFunctionInterpolationVolume>();
}

void
FieldFunctionInterpolationVolume::RebuildVolumeCellList()
{
  log.Log0Verbose1() << "Initializing volume interpolator";

  OpenSnLogicalErrorIf(not field_function_,
                       "FieldFunctionInterpolationVolume: No field function is set.");

  OpenSnLogicalErrorIf(logical_volume_ == nullptr,
                       "FieldFunctionInterpolationVolume: No logical volume is set.");

  // Checked here, on every rank, because only the ranks with cells in the volume call the function.
  OpenSnLogicalErrorIf(op_type_ >= FieldFunctionInterpolationOperation::OP_SUM_FUNC and
                         op_type_ <= FieldFunctionInterpolationOperation::OP_MIN_FUNC and
                         not oper_function_,
                       "FieldFunctionInterpolationVolume: The operation type requires an "
                       "operation function. Set one with SetOperationFunction.");

  const auto& grid = field_function_->GetSpatialDiscretization().GetGrid();

  // Find cells inside volume
  cell_local_ids_inside_logvol_.clear();
  for (const auto& cell : grid->GetLocalCells())
    if (logical_volume_->Inside(cell->centroid))
      cell_local_ids_inside_logvol_.push_back(cell->local_id);
}

void
FieldFunctionInterpolationVolume::Execute()
{
  has_result_ = false;
  RebuildVolumeCellList();

  const auto& ref_ff = *field_function_;
  const auto& sdm = ref_ff.GetSpatialDiscretization();
  const auto& grid = sdm.GetGrid();

  const auto& uk_man = ref_ff.GetUnknownManager();
  const auto uid = 0;
  const auto cid = ref_component_;

  const auto field_data = ref_ff.GetGhostedFieldVector();
  // Physical volume measure (2*pi*r in RZ, 4*pi*r^2 in 1D spherical geometry).
  const auto spatial_weight = sdm.GetSpatialWeightingFunction();

  double local_volume = 0.0;
  double local_sum = 0.0;
  double local_max = -std::numeric_limits<double>::infinity();
  double local_min = std::numeric_limits<double>::infinity();
  // Only the ranks that own cells in the volume call the operation function. A failure there,
  // including an exception raised by a Python function, is carried as one more value in the
  // reduction of the operation, and then raised on every rank.
  const auto operation = [this](double value, const Cell& cell)
  {
    const double result = oper_function_(value, cell.block_id);
    OpenSnLogicalErrorIf(not std::isfinite(result),
                         "FieldFunctionInterpolationVolume: The operation function returned a "
                         "nonfinite value in cell " +
                           std::to_string(cell.global_id) + ".");
    return result;
  };
  const auto local_error = CaptureLocalError(
    [&]()
    {
      for (const uint64_t cell_local_id : cell_local_ids_inside_logvol_)
      {
        const auto& cell = grid->GetLocalCell(cell_local_id);
        const auto& cell_mapping = sdm.GetCellMapping(cell);
        const size_t num_nodes = cell_mapping.GetNumNodes();
        const auto fe_vol_data = cell_mapping.MakeVolumetricFiniteElementData();

        // A NaN field value is an error for every operation. std::fmax and std::fmin would skip
        // it in the maximum and the minimum.
        std::vector<double> node_dof_values(num_nodes, 0.0);
        for (size_t i = 0; i < num_nodes; ++i)
        {
          const auto imap = sdm.MapDOFLocal(cell, i, uk_man, uid, cid);
          node_dof_values[i] = field_data[imap];
          OpenSnLogicalErrorIf(std::isnan(node_dof_values[i]),
                               "FieldFunctionInterpolationVolume: The field function value is NaN "
                               "in cell " +
                                 std::to_string(cell.global_id) + ".");
        }

        for (size_t i = 0; i < num_nodes; ++i)
        {
          double value = node_dof_values[i];
          if (op_type_ == FieldFunctionInterpolationOperation::OP_MAX_FUNC or
              op_type_ == FieldFunctionInterpolationOperation::OP_MIN_FUNC)
            value = operation(value, cell);
          local_max = std::fmax(value, local_max);
          local_min = std::fmin(value, local_min);
        }

        for (const size_t qp : fe_vol_data.GetQuadraturePointIndices())
        {
          double ff_value = 0.0;
          for (size_t j = 0; j < num_nodes; ++j)
            ff_value += fe_vol_data.ShapeValue(j, qp) * node_dof_values[j];

          double function_value = ff_value;
          if (op_type_ >= FieldFunctionInterpolationOperation::OP_SUM_FUNC and
              op_type_ <= FieldFunctionInterpolationOperation::OP_MIN_FUNC)
            function_value = operation(ff_value, cell);

          const double dV = spatial_weight(fe_vol_data.QPointXYZ(qp)) * fe_vol_data.JxW(qp);
          local_volume += dV;
          local_sum += function_value * dV;
          local_max = std::fmax(function_value, local_max);
          local_min = std::fmin(function_value, local_min);
        }
      }
    });

  const double failed = local_error ? 1.0 : 0.0;
  const auto throw_if_any_failed = [&local_error](double any_failed)
  {
    if (any_failed > 0.0)
      ThrowLocalErrorOnEveryRank<std::logic_error>(local_error);
  };

  if (op_type_ == FieldFunctionInterpolationOperation::OP_SUM or
      op_type_ == FieldFunctionInterpolationOperation::OP_SUM_FUNC)
  {
    double local_data[] = {local_sum, failed};
    double global_data[] = {0.0, 0.0};
    mpi_comm.all_reduce(local_data, 2, global_data, mpi::op::sum<double>());
    throw_if_any_failed(global_data[1]);
    op_value_ = global_data[0];
    OpenSnLogicalErrorIf(not std::isfinite(op_value_),
                         "FieldFunctionInterpolationVolume: The volume integral is nonfinite.");
  }
  else if (op_type_ == FieldFunctionInterpolationOperation::OP_AVG or
           op_type_ == FieldFunctionInterpolationOperation::OP_AVG_FUNC)
  {
    double local_data[] = {local_volume, local_sum, failed};
    double global_data[] = {0.0, 0.0, 0.0};

    mpi_comm.all_reduce(local_data, 3, global_data, mpi::op::sum<double>());
    throw_if_any_failed(global_data[2]);
    double global_volume = global_data[0];
    double global_sum = global_data[1];
    OpenSnLogicalErrorIf(global_volume <= 0.0,
                         "FieldFunctionInterpolationVolume: The logical volume contains "
                         "no cells or has zero integrated volume.");
    op_value_ = global_sum / global_volume;
    OpenSnLogicalErrorIf(not std::isfinite(op_value_),
                         "FieldFunctionInterpolationVolume: The volume average is nonfinite.");
  }
  else if (op_type_ == FieldFunctionInterpolationOperation::OP_MAX or
           op_type_ == FieldFunctionInterpolationOperation::OP_MAX_FUNC)
  {
    double local_data[] = {local_max, failed};
    double global_data[] = {0.0, 0.0};
    mpi_comm.all_reduce(local_data, 2, global_data, mpi::op::max<double>());
    throw_if_any_failed(global_data[1]);
    op_value_ = global_data[0];
    OpenSnLogicalErrorIf(not std::isfinite(op_value_),
                         "FieldFunctionInterpolationVolume: The logical volume contains "
                         "no cells.");
  }
  else if (op_type_ == FieldFunctionInterpolationOperation::OP_MIN or
           op_type_ == FieldFunctionInterpolationOperation::OP_MIN_FUNC)
  {
    // The flag is negated, so that the minimum finds it.
    double local_data[] = {local_min, -failed};
    double global_data[] = {0.0, 0.0};
    mpi_comm.all_reduce(local_data, 2, global_data, mpi::op::min<double>());
    throw_if_any_failed(-global_data[1]);
    op_value_ = global_data[0];
    OpenSnLogicalErrorIf(not std::isfinite(op_value_),
                         "FieldFunctionInterpolationVolume: The logical volume contains "
                         "no cells.");
  }
  has_result_ = true;
}

double
FieldFunctionInterpolationVolume::GetValue() const
{
  OpenSnLogicalErrorIf(not has_result_,
                       "FieldFunctionInterpolationVolume: Execute must succeed before GetValue.");
  return op_value_;
}

} // namespace opensn
