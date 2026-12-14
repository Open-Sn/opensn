// SPDX-FileCopyrightText: 2024 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#include "framework/field_functions/interpolation/ffinter_line.h"
#include "framework/math/spatial_discretization/spatial_discretization.h"
#include "framework/data_types/vector_ghost_communicator/vector_ghost_communicator.h"
#include "framework/mesh/mesh/mesh.h"
#include "framework/field_functions/field_function_grid_based.h"
#include "framework/field_functions/interpolation/point_support.h"
#include "framework/mesh/mesh/cell.h"
#include "framework/logging/log.h"
#include "framework/runtime.h"
#include <algorithm>
#include <cmath>
#include <fstream>
#include <limits>
#include <locale>
#include <stdexcept>
#include <cstdint>
#include <utility>

namespace opensn
{

std::shared_ptr<FieldFunctionInterpolationLine>
FieldFunctionInterpolationLine::Create()
{
  return std::make_shared<FieldFunctionInterpolationLine>();
}

void
FieldFunctionInterpolationLine::RebuildLineLocationData()
{
  log.Log0Verbose1() << "Initializing line interpolator";

  if (not field_function_)
    throw std::logic_error("Unassigned field function in line field function interpolator.");
  if (number_of_points_ < 2)
    throw std::logic_error("FieldFunctionInterpolationLine: number_of_points must be at least 2.");

  // Create points;
  const Vector3 vif = pf_ - pi_;
  const double length = vif.Norm();
  if (not std::isfinite(length))
    throw std::invalid_argument(
      "FieldFunctionInterpolationLine: endpoint separation must be finite.");
  if (not(length > 0.0))
    throw std::invalid_argument(
      "FieldFunctionInterpolationLine: initial and final points must differ.");
  double delta_d = length / (number_of_points_ - 1);
  const auto omega = vif.Normalized();
  std::vector<Vector3> tmp_points(number_of_points_);
  tmp_points[0] = pi_;
  for (int k = 1; k < number_of_points_; ++k)
    tmp_points[k] = pi_ + omega * delta_d * k;

  ref_ff_ = field_function_;
  const auto& sdm = ref_ff_->GetSpatialDiscretization();
  const auto& grid = sdm.GetGrid();

  // Assign each interpolation point to a single globally-determined owning cell.
  auto estimated_local_size = number_of_points_ / opensn::mpi_comm.size();
  local_interpolation_points_.clear();
  local_cells_.clear();
  local_interpolation_values_.clear();
  local_interpolation_points_.reserve(estimated_local_size);
  local_cells_.reserve(estimated_local_size);

  const auto no_owner = std::numeric_limits<uint64_t>::max();
  std::vector<uint64_t> local_owner_cell_gids(number_of_points_, no_owner);
  std::vector<uint32_t> local_owner_cell_lids(number_of_points_,
                                              std::numeric_limits<uint32_t>::max());

  // Point k is at line parameter t = k * delta_d. Only points where the line crosses a cell's
  // bounding box can be inside the cell, so each cell tests just that range of points. The box
  // uses the coordinates the point-in-cell test uses: z in 1D, x and y in 2D, all in 3D.
  Vector<double> shape_values;
  const auto dim = grid->GetDimension();
  const unsigned int first_axis = dim == 1 ? 2 : 0;
  const unsigned int last_axis = dim == 2 ? 1 : 2;
  for (const auto& cell : grid->GetLocalCells())
  {
    Vector3 box_min = grid->GlobalVertex(cell->vertex_ids.front());
    Vector3 box_max = box_min;
    for (const uint64_t vid : cell->vertex_ids)
    {
      const auto& vertex = grid->GlobalVertex(vid);
      for (unsigned int a = 0; a < 3; ++a)
      {
        box_min(a) = std::min(box_min(a), vertex[a]);
        box_max(a) = std::max(box_max(a), vertex[a]);
      }
    }

    // Clip the line parameter range [0, length] to the box, padded so that rounding cannot
    // exclude a point the point-in-cell test accepts.
    double t_min = 0.0;
    double t_max = length;
    for (unsigned int a = first_axis; a <= last_axis and t_min <= t_max; ++a)
    {
      const double pad =
        1.0e-9 * (std::fabs(box_min[a]) + std::fabs(box_max[a]) + box_max[a] - box_min[a]) +
        1.0e-12;
      const double lo = box_min[a] - pad;
      const double hi = box_max[a] + pad;
      if (std::fabs(omega[a]) < 1.0e-14)
      {
        if (pi_[a] < lo or pi_[a] > hi)
          t_max = -1.0;
        continue;
      }
      double t_lo = (lo - pi_[a]) / omega[a];
      double t_hi = (hi - pi_[a]) / omega[a];
      if (t_lo > t_hi)
        std::swap(t_lo, t_hi);
      t_min = std::max(t_min, t_lo);
      t_max = std::min(t_max, t_hi);
    }
    if (t_min > t_max)
      continue;

    const int p_first = std::max(0, static_cast<int>(std::floor(t_min / delta_d)));
    const int p_last =
      std::min(number_of_points_ - 1, static_cast<int>(std::ceil(t_max / delta_d)));
    for (int p = p_first; p <= p_last; ++p)
    {
      auto& point = tmp_points[p];
      if (cell->global_id < local_owner_cell_gids[p] and
          grid->CheckPointInsideCell(*cell, point) and
          EvaluatePointShapeValues(sdm.GetCellMapping(*cell), point, shape_values))
      {
        local_owner_cell_gids[p] = cell->global_id;
        local_owner_cell_lids[p] = cell->local_id;
      }
    }
  }

  std::vector<uint64_t> global_owner_cell_gids(number_of_points_, no_owner);
  mpi_comm.all_reduce(local_owner_cell_gids.data(),
                      number_of_points_,
                      global_owner_cell_gids.data(),
                      mpi::op::min<uint64_t>());

  for (int p = 0; p < number_of_points_; ++p)
  {
    OpenSnLogicalErrorIf(global_owner_cell_gids[p] == no_owner,
                         "FieldFunctionInterpolationLine: No cell identified "
                         "containing interpolation point " +
                           std::to_string(p) + ".");
    if (local_owner_cell_gids[p] == global_owner_cell_gids[p])
    {
      local_interpolation_points_.push_back(tmp_points[p]);
      local_cells_.push_back(local_owner_cell_lids[p]);
    }
  }

  log.Log0Verbose1() << "Finished initializing interpolator";
}

void
FieldFunctionInterpolationLine::Execute()
{
  has_results_ = false;
  RebuildLineLocationData();

  log.Log0Verbose1() << "Executing line interpolator";

  const auto& sdm = ref_ff_->GetSpatialDiscretization();
  const auto& grid = sdm.GetGrid();
  const auto& uk_man = ref_ff_->GetUnknownManager();
  const auto uid = 0;
  const auto cid = ref_component_;
  const auto field_data = ref_ff_->GetGhostedFieldVector();

  double local_max = -std::numeric_limits<double>::infinity();
  double local_min = std::numeric_limits<double>::infinity();
  double local_sum = 0.0;
  size_t local_size = local_interpolation_points_.size();
  local_interpolation_values_.resize(local_size);
  for (size_t p = 0; p < local_size; ++p)
  {
    auto& point = local_interpolation_points_[p];
    auto cell_local_index = local_cells_[p];
    const auto& cell = grid->GetLocalCell(cell_local_index);
    const auto& cell_mapping = sdm.GetCellMapping(cell);
    const size_t num_nodes = cell_mapping.GetNumNodes();

    Vector<double> shape_function_vals(num_nodes, 0.0);
    cell_mapping.ShapeValues(point, shape_function_vals);
    double point_value = 0.0;
    for (size_t i = 0; i < num_nodes; ++i)
    {
      const auto imap = sdm.MapDOFLocal(cell, i, uk_man, uid, cid);
      point_value += shape_function_vals(i) * field_data[imap];
    }
    local_interpolation_values_[p] = point_value;
    local_max = std::max(point_value, local_max);
    local_min = std::min(point_value, local_min);
    local_sum += point_value;
  }

  if (op_type_ == FieldFunctionInterpolationOperation::OP_SUM)
    mpi_comm.all_reduce(local_sum, op_value_, mpi::op::sum<double>());
  else if (op_type_ == FieldFunctionInterpolationOperation::OP_AVG)
  {
    size_t global_size = 0;
    mpi_comm.all_reduce(local_size, global_size, mpi::op::sum<size_t>());
    if (global_size == 0)
      throw std::logic_error("FieldFunctionInterpolationLine: No interpolation points were found.");
    double global_sum = 0.0;
    mpi_comm.all_reduce(local_sum, global_sum, mpi::op::sum<double>());
    op_value_ = global_sum / static_cast<double>(global_size);
  }
  else if (op_type_ == FieldFunctionInterpolationOperation::OP_MAX)
  {
    mpi_comm.all_reduce(local_max, op_value_, mpi::op::max<double>());
    OpenSnLogicalErrorIf(not std::isfinite(op_value_),
                         "FieldFunctionInterpolationLine: No interpolation points were "
                         "found.");
  }
  else if (op_type_ == FieldFunctionInterpolationOperation::OP_MIN)
  {
    mpi_comm.all_reduce(local_min, op_value_, mpi::op::min<double>());
    OpenSnLogicalErrorIf(not std::isfinite(op_value_),
                         "FieldFunctionInterpolationLine: No interpolation points were "
                         "found.");
  }
  has_results_ = true;
}

void
FieldFunctionInterpolationLine::ExportToCSV(std::string base_name) const
{
  if (not has_results_)
    throw std::logic_error("FieldFunctionInterpolationLine: Execute must succeed before export.");

  // Populate local coordinate and interpolation data
  std::vector<double> local_data;
  local_data.reserve(4 * number_of_points_ / opensn::mpi_comm.size());
  for (auto p = 0; p < local_interpolation_points_.size(); ++p)
  {
    const auto& point = local_interpolation_points_[p];
    local_data.push_back(point.x);
    local_data.push_back(point.y);
    local_data.push_back(point.z);
    local_data.push_back(local_interpolation_values_[p]);
  }

  // Compute size of local coordinate and interpolation data and send to rank 0
  std::vector<int> local_data_sizes(opensn::mpi_comm.size(), 0);
  auto local_size = static_cast<int>(local_data.size());
  opensn::mpi_comm.gather(local_size, local_data_sizes, 0);

  // Compute global size of coordinate and interpolation data and each location's offset
  std::vector<double> global_data;
  std::vector<int> offsets(opensn::mpi_comm.size(), 0);
  int global_data_size = 0;
  if (opensn::mpi_comm.rank() == 0)
  {
    offsets.resize(opensn::mpi_comm.size());
    for (int i = 0; i < opensn::mpi_comm.size(); ++i)
    {
      offsets[i] = global_data_size;
      global_data_size += local_data_sizes[i];
    }
    global_data.resize(global_data_size);
  }

  // Send all local data to rank 0
  opensn::mpi_comm.gather(local_data, global_data, local_data_sizes, offsets, 0);

  // Empty unless rank 0 fails to write the file
  std::string write_error;
  if (opensn::mpi_comm.rank() == 0)
  {
    // Zip data and sort data by coordinate
    std::vector<std::tuple<double, double, double, double>> values;
    values.reserve(global_data_size / 4);
    for (int i = 0; i < global_data_size; i += 4)
    {
      values.emplace_back(
        global_data[i], global_data[i + 1], global_data[i + 2], global_data[i + 3]);
    }

    std::stable_sort(values.begin(),
                     values.end(),
                     [](const std::tuple<double, double, double, double>& a,
                        const std::tuple<double, double, double, double>& b)
                     { return std::get<2>(a) < std::get<2>(b); });
    std::stable_sort(values.begin(),
                     values.end(),
                     [](const std::tuple<double, double, double, double>& a,
                        const std::tuple<double, double, double, double>& b)
                     { return std::get<1>(a) < std::get<1>(b); });
    std::stable_sort(values.begin(),
                     values.end(),
                     [](const std::tuple<double, double, double, double>& a,
                        const std::tuple<double, double, double, double>& b)
                     { return std::get<0>(a) < std::get<0>(b); });

    // Write sorted data to CSV file
    std::ofstream ofile;
    std::string filename = base_name + "_" + ref_ff_->GetName() + std::string(".csv");
    ofile.open(filename);
    if (ofile)
    {
      ofile.imbue(std::locale::classic());
      ofile << std::setprecision(std::numeric_limits<double>::max_digits10);
      ofile << "x,y,z," << ref_ff_->GetName() << "\n";
      for (auto point_data : values)
      {
        auto [x, y, z, fv] = point_data;
        ofile << x << "," << y << "," << z << "," << fv << "\n";
      }
      ofile.close();
      if (not ofile)
        write_error = "Failed to write CSV file \"" + filename + "\".";
    }
    else
      write_error = "Failed to open CSV file \"" + filename + "\".";

    if (write_error.empty())
      log.Log() << "Exported CSV file for field func \"" << ref_ff_->GetName() << "\" to \""
                << filename << "\"";
  }

  // Rank 0 tells every rank whether it wrote the file, so that every rank raises a write error.
  // Every rank may read the file once the export returns.
  int error_length = static_cast<int>(write_error.size());
  opensn::mpi_comm.broadcast(error_length, 0);
  if (error_length > 0)
  {
    write_error.resize(error_length);
    opensn::mpi_comm.broadcast(write_error.data(), error_length, 0);
    throw std::runtime_error("FieldFunctionInterpolationLine: " + write_error);
  }
}

} // namespace opensn
