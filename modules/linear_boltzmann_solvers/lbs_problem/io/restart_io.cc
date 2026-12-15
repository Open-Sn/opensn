// SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#include "modules/linear_boltzmann_solvers/lbs_problem/io/lbs_problem_io.h"
#include "modules/linear_boltzmann_solvers/lbs_problem/io/moment_order.h"
#include "modules/linear_boltzmann_solvers/lbs_problem/lbs_problem.h"
#include "framework/utils/error.h"
#include "framework/utils/collective_error.h"
#include "framework/utils/hdf_utils.h"
#include "framework/logging/log.h"
#include "framework/mesh/mesh/mesh.h"
#include "framework/runtime.h"
#include "framework/utils/caliper_scopes.h"
#include <algorithm>
#include <array>
#include <random>
#include <chrono>
#include <cstdint>
#include <cmath>
#include <iostream>
#include <limits>
#include <numeric>
#include <optional>
#include <span>
#include <stdexcept>
#include <string>

namespace opensn
{
namespace
{

constexpr unsigned int PRECURSOR_NODE_LAYOUT_VERSION = 2;
constexpr unsigned int CELLWISE_RESTART_VERSION = 3;

/// How a cellwise restart dataset maps to a rank-local vector.
enum class CellwiseField
{
  /// The flux moments: each node holds every moment and group, in the transport view's layout.
  PHI,
  /// `stride` values at each node, starting at MapDOFLocal(cell, i) * stride.
  NODAL,
  /// `stride` values at each cell, starting at local_id * stride.
  CELL
};

/// Index of component `c` of node `i` of `cell` in a rank-local vector.
size_t
CellwiseIndex(const LBSProblem& problem,
              const Cell& cell,
              size_t i,
              size_t c,
              CellwiseField field,
              size_t stride)
{
  switch (field)
  {
    case CellwiseField::PHI:
      return problem.GetCellTransportViews()[cell.local_id].MapDOF(
        i, c / problem.GetNumGroups(), c % problem.GetNumGroups());
    case CellwiseField::NODAL:
      return problem.GetSpatialDiscretization().MapDOFLocal(cell, i) * stride + c;
    case CellwiseField::CELL:
      return cell.local_id * stride + c;
  }
  return 0;
}

struct RestartMeshData
{
  std::vector<uint64_t> cell_ids;
  std::vector<uint64_t> num_cell_nodes;
  std::vector<double> nodes_x;
  std::vector<double> nodes_y;
  std::vector<double> nodes_z;
};

/**
 * Throws std::invalid_argument with `message` if `condition` holds. The restart reader uses it in
 * the lambdas that hold its rank-local work, where the error macros would name the lambda.
 */
void
ThrowInvalidArgumentIf(bool condition, const std::string& message)
{
  if (condition)
    throw std::invalid_argument(message);
}

std::filesystem::path
RankRestartPath(const std::filesystem::path& current_rank_path, int target_rank)
{
  auto path = current_rank_path.string();
  const auto suffix = std::to_string(opensn::mpi_comm.rank()) + std::string(".restart.h5");
  OpenSnInvalidArgumentIf(not path.ends_with(suffix),
                          "Restart path `" + path +
                            "` does not follow the <stem><rank>.restart.h5 convention.");
  path.resize(path.size() - suffix.size());
  return path + std::to_string(target_rank) + ".restart.h5";
}

bool
ReadRestartMeshData(hid_t file_id, RestartMeshData& data)
{
  bool success = true;
  success &= H5ReadDataset1D<uint64_t>(file_id, "mesh/cell_ids", data.cell_ids);
  success &= H5ReadDataset1D<uint64_t>(file_id, "mesh/num_cell_nodes", data.num_cell_nodes);
  success &= H5ReadDataset1D<double>(file_id, "mesh/nodes_x", data.nodes_x);
  success &= H5ReadDataset1D<double>(file_id, "mesh/nodes_y", data.nodes_y);
  success &= H5ReadDataset1D<double>(file_id, "mesh/nodes_z", data.nodes_z);
  if (not success)
    return false;

  OpenSnInvalidArgumentIf(data.cell_ids.size() != data.num_cell_nodes.size(),
                          "Restart mesh cell ID and node-count datasets have different sizes.");
  const auto num_nodes =
    std::accumulate(data.num_cell_nodes.begin(), data.num_cell_nodes.end(), uint64_t{0});
  OpenSnInvalidArgumentIf(data.nodes_x.size() != num_nodes or data.nodes_y.size() != num_nodes or
                            data.nodes_z.size() != num_nodes,
                          "Restart mesh coordinate datasets do not match the cell-node counts.");
  return true;
}

bool
WriteRestartMeshData(hid_t file_id, const LBSProblem& problem)
{
  const auto& grid = problem.GetGrid();
  const auto& discretization = problem.GetSpatialDiscretization();
  std::vector<uint64_t> cell_ids;
  std::vector<uint64_t> num_cell_nodes;
  std::vector<double> nodes_x;
  std::vector<double> nodes_y;
  std::vector<double> nodes_z;
  cell_ids.reserve(grid->GetLocalCellCount());
  num_cell_nodes.reserve(grid->GetLocalCellCount());

  for (const auto& cell : grid->GetLocalCells())
  {
    cell_ids.push_back(cell->global_id);
    const auto num_nodes = discretization.GetCellNumNodes(*cell);
    num_cell_nodes.push_back(num_nodes);
    const auto& nodes = discretization.GetCellNodeLocations(*cell);
    OpenSnLogicalErrorIf(nodes.size() != num_nodes,
                         problem.GetName() + ": inconsistent local cell-node metadata.");
    for (const auto& node : nodes)
    {
      nodes_x.push_back(node.x);
      nodes_y.push_back(node.y);
      nodes_z.push_back(node.z);
    }
  }

  bool success = H5CreateGroup(file_id, "mesh");
  success &= H5WriteDataset1D<uint64_t>(file_id, "mesh/cell_ids", cell_ids);
  success &= H5WriteDataset1D<uint64_t>(file_id, "mesh/num_cell_nodes", num_cell_nodes);
  success &= H5WriteDataset1D<double>(file_id, "mesh/nodes_x", nodes_x);
  success &= H5WriteDataset1D<double>(file_id, "mesh/nodes_y", nodes_y);
  success &= H5WriteDataset1D<double>(file_id, "mesh/nodes_z", nodes_z);
  return success;
}

bool
WriteCellwiseDataset(hid_t file_id,
                     const std::string& dataset_name,
                     const LBSProblem& problem,
                     std::span<const double> source,
                     CellwiseField field,
                     size_t stride)
{
  const auto& grid = problem.GetGrid();
  const auto& discretization = problem.GetSpatialDiscretization();
  std::vector<double> values;
  values.reserve(source.size());

  for (const auto& cell : grid->GetLocalCells())
  {
    const size_t num_entities =
      field == CellwiseField::CELL ? 1 : discretization.GetCellNumNodes(*cell);
    for (size_t i = 0; i < num_entities; ++i)
      for (size_t c = 0; c < stride; ++c)
      {
        const auto dof = CellwiseIndex(problem, *cell, i, c, field, stride);
        OpenSnLogicalErrorIf(dof >= source.size(),
                             problem.GetName() + ": restart source DOF is out of range.");
        values.push_back(source[dof]);
      }
  }

  const auto expected_size =
    field == CellwiseField::PHI ? problem.GetFluxMomentLayout().GetNumLocalDOFs() : source.size();
  OpenSnLogicalErrorIf(values.size() != expected_size,
                       problem.GetName() + ": restart source has an incompatible size.");
  return H5WriteDataset1D<double>(file_id, dataset_name, values);
}

bool
SameLocalPartition(const LBSProblem& problem, const RestartMeshData& data)
{
  const auto& grid = problem.GetGrid();
  const auto& discretization = problem.GetSpatialDiscretization();
  if (data.cell_ids.size() != grid->GetLocalCellCount())
    return false;

  size_t c = 0;
  size_t node_offset = 0;
  for (const auto& cell : grid->GetLocalCells())
  {
    if (data.cell_ids[c] != cell->global_id or
        data.num_cell_nodes[c] != discretization.GetCellNumNodes(*cell))
      return false;
    const auto& local_nodes = discretization.GetCellNodeLocations(*cell);
    for (size_t i = 0; i < local_nodes.size(); ++i)
    {
      const Vector3 file_node(data.nodes_x[node_offset + i],
                              data.nodes_y[node_offset + i],
                              data.nodes_z[node_offset + i]);
      const auto coordinate_scale =
        std::max({1.0, std::abs(file_node.x), std::abs(file_node.y), std::abs(file_node.z)});
      const auto tolerance = 64.0 * std::numeric_limits<double>::epsilon() * coordinate_scale;
      if ((local_nodes[i] - file_node).NormSquare() > tolerance * tolerance)
        return false;
    }
    node_offset += local_nodes.size();
    ++c;
  }
  return true;
}

bool
ReadCellwiseDataset(const std::filesystem::path& current_rank_path,
                    int writer_mpi_size,
                    bool same_partition,
                    const std::string& dataset_name,
                    LBSProblem& problem,
                    std::span<double> destination,
                    CellwiseField field,
                    size_t stride)
{
  const auto& grid = problem.GetGrid();
  const auto& discretization = problem.GetSpatialDiscretization();
  std::vector<bool> found(grid->GetLocalCellCount(), false);
  std::fill(destination.begin(), destination.end(), 0.0);

  const int first_writer_rank = same_partition ? opensn::mpi_comm.rank() : 0;
  const int end_writer_rank = same_partition ? first_writer_rank + 1 : writer_mpi_size;
  for (int writer_rank = first_writer_rank; writer_rank < end_writer_rank; ++writer_rank)
  {
    const auto path = RankRestartPath(current_rank_path, writer_rank);
    const H5FileHandle file(H5Fopen(path.c_str(), H5F_ACC_RDONLY, H5P_DEFAULT));
    OpenSnInvalidArgumentIf(
      file.Id() < 0, problem.GetName() + ": failed to open restart file `" + path.string() + "`.");

    // Each file owns its moment labels, including after a change of partition.
    const auto order =
      field == CellwiseField::PHI
        ? detail::ReadMomentOrder(file.Id(),
                                  problem,
                                  path.string(),
                                  dataset_name == "phi_old" and writer_rank == first_writer_rank)
        : std::vector<unsigned int>{};
    RestartMeshData data;
    bool success = ReadRestartMeshData(file.Id(), data);
    std::vector<double> values;
    success &= H5ReadDataset1D<double>(file.Id(), dataset_name, values);
    OpenSnInvalidArgumentIf(not success,
                            problem.GetName() + ": failed to read restart dataset `" +
                              dataset_name + "` from `" + path.string() + "`.");

    const auto num_entities =
      field == CellwiseField::CELL
        ? static_cast<uint64_t>(data.cell_ids.size())
        : std::accumulate(data.num_cell_nodes.begin(), data.num_cell_nodes.end(), uint64_t{0});
    OpenSnInvalidArgumentIf(values.size() != num_entities * stride,
                            problem.GetName() + ": restart dataset `" + dataset_name +
                              "` has size " + std::to_string(values.size()) +
                              " but its cell metadata requires " +
                              std::to_string(num_entities * stride) + ".");

    size_t node_offset = 0;
    size_t value_offset = 0;
    for (size_t c = 0; c < data.cell_ids.size(); ++c)
    {
      const auto cell_id = data.cell_ids[c];
      const auto num_nodes_in_cell = data.num_cell_nodes[c];
      if (grid->IsCellLocal(cell_id))
      {
        const auto& cell = grid->GetGlobalCell(cell_id);
        OpenSnInvalidArgumentIf(found.at(cell.local_id),
                                problem.GetName() + ": restart contains duplicate cell " +
                                  std::to_string(cell_id) + ".");
        const auto& local_nodes = discretization.GetCellNodeLocations(cell);
        OpenSnInvalidArgumentIf(local_nodes.size() != num_nodes_in_cell,
                                problem.GetName() + ": restart cell " + std::to_string(cell_id) +
                                  " has an incompatible node count.");

        std::vector<size_t> file_to_local_node(num_nodes_in_cell, 0);
        std::vector<bool> local_node_used(num_nodes_in_cell, false);
        for (size_t i = 0; i < num_nodes_in_cell; ++i)
        {
          const Vector3 file_node(data.nodes_x[node_offset + i],
                                  data.nodes_y[node_offset + i],
                                  data.nodes_z[node_offset + i]);
          size_t best_node = num_nodes_in_cell;
          double best_distance = std::numeric_limits<double>::max();
          for (size_t j = 0; j < local_nodes.size(); ++j)
          {
            if (local_node_used[j])
              continue;
            const auto distance = (local_nodes[j] - file_node).NormSquare();
            if (distance < best_distance)
            {
              best_distance = distance;
              best_node = j;
            }
          }
          const auto coordinate_scale =
            std::max({1.0, std::abs(file_node.x), std::abs(file_node.y), std::abs(file_node.z)});
          const auto tolerance = 64.0 * std::numeric_limits<double>::epsilon() * coordinate_scale;
          OpenSnInvalidArgumentIf(
            best_node == num_nodes_in_cell or best_distance > tolerance * tolerance,
            problem.GetName() + ": restart node coordinates do not match cell " +
              std::to_string(cell_id) + ".");
          file_to_local_node[i] = best_node;
          local_node_used[best_node] = true;
        }

        const size_t num_entities_in_cell = field == CellwiseField::CELL ? 1 : num_nodes_in_cell;
        for (size_t i = 0; i < num_entities_in_cell; ++i)
          for (size_t component = 0; component < stride; ++component)
          {
            // File moment m holds local moment order[m].
            const size_t num_groups = problem.GetNumGroups();
            const size_t local_component =
              field == CellwiseField::PHI
                ? static_cast<size_t>(order[component / num_groups]) * num_groups +
                    component % num_groups
                : component;
            const auto dof =
              CellwiseIndex(problem, cell, file_to_local_node[i], local_component, field, stride);
            OpenSnLogicalErrorIf(dof >= destination.size(),
                                 "Restart dataset `" + dataset_name +
                                   "` maps a value outside the local vector.");
            destination[dof] = values.at(value_offset + i * stride + component);
          }
        found[cell.local_id] = true;
      }
      node_offset += num_nodes_in_cell;
      value_offset += (field == CellwiseField::CELL ? 1 : num_nodes_in_cell) * stride;
    }
  }

  const auto missing = std::find(found.begin(), found.end(), false);
  if (missing != found.end())
  {
    const auto local_id = std::distance(found.begin(), missing);
    const auto& cell = *std::next(grid->GetLocalCells().begin(), local_id);
    throw std::invalid_argument(problem.GetName() + ": restart data is missing global cell " +
                                std::to_string(cell->global_id) + ".");
  }
  return true;
}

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

bool
ReadPrecursorVector(hid_t file_id,
                    std::vector<double>& destination,
                    size_t expected_size,
                    const LBSProblem& problem,
                    unsigned int restart_format_version,
                    bool allow_size_remap)
{
  std::vector<double> values;
  const bool success = H5ReadDataset1D<double>(file_id, "precursors_new", values);
  if (not success)
    return false;

  const bool node_layout = restart_format_version >= PRECURSOR_NODE_LAYOUT_VERSION;
  if (node_layout and values.size() == expected_size)
  {
    destination = std::move(values);
    return true;
  }

  // Precursors are stored per spatial node (index node * J + j). Files written before this layout
  // stored one value per cell and family; expand those to the nodes of each cell.
  const auto& grid = problem.GetGrid();
  const auto& discretization = problem.GetSpatialDiscretization();
  const size_t num_local_nodes = discretization.GetNumLocalNodes();
  const size_t num_local_cells = grid->GetLocalCellCount();
  const size_t num_layout_entities = node_layout ? num_local_nodes : num_local_cells;
  OpenSnInvalidArgumentIf(num_layout_entities == 0 or num_local_nodes == 0,
                          problem.GetName() +
                            ": cannot remap restart precursor data without local cells and nodes.");
  OpenSnInvalidArgumentIf(
    values.size() % num_layout_entities != 0 or expected_size % num_local_nodes != 0,
    problem.GetName() + ": restart dataset `precursors_new` cannot be remapped from size " +
      std::to_string(values.size()) + " to " + std::to_string(expected_size) + ".");

  const size_t old_stride = values.size() / num_layout_entities;
  const size_t new_stride = expected_size / num_local_nodes;
  OpenSnInvalidArgumentIf(not allow_size_remap and old_stride != new_stride,
                          problem.GetName() + ": restart dataset `precursors_new` has size " +
                            std::to_string(values.size()) + " but expected " +
                            std::to_string(expected_size) + ".");
  if (not node_layout)
    log.Log0Warning() << problem.GetName()
                      << ": restart precursors use the former cell-averaged layout; expanding "
                         "each cell value to the nodes of that cell";
  const size_t copy_stride = std::min(old_stride, new_stride);

  std::vector<double> remapped(expected_size, 0.0);
  for (const auto& cell : grid->GetLocalCells())
  {
    const auto& cell_mapping = discretization.GetCellMapping(*cell);
    for (size_t i = 0; i < cell_mapping.GetNumNodes(); ++i)
    {
      const auto node_id = discretization.MapDOFLocal(*cell, i);
      const size_t old_base = (node_layout ? node_id : cell->local_id) * old_stride;
      const size_t new_base = node_id * new_stride;
      for (size_t j = 0; j < copy_stride; ++j)
        remapped[new_base + j] = values[old_base + j];
    }
  }

  destination = std::move(remapped);
  return true;
}

/// Metadata of rank zero's restart file, which every rank needs.
struct RestartHeader
{
  unsigned int format_version = 1;
  int writer_mpi_size = 0;
  unsigned int num_moments = 0;
  unsigned int num_groups = 0;
  unsigned int num_precursors = 0;
  /// Whether the file has the attributes time, dt and theta, in that order.
  std::array<bool, 3> has_time_attributes{};
  /// The values of time, dt and theta, where present.
  std::array<double, 3> time_attributes{};
  bool has_adjoint = false;
  bool adjoint = false;
  bool has_phi_new = false;
  bool has_precursors_new = false;
  /// Whether the file has the restart run ID and the generation. Files written before they existed
  /// have neither.
  bool has_identity = false;
  std::uint64_t run_id = 0;
  std::uint64_t generation = 0;
};

/// Run IDs use 52 bits, so that the header broadcast carries them exactly as doubles.
constexpr std::uint64_t restart_run_id_mask = (std::uint64_t{1} << 52) - 1;

constexpr std::array<const char*, 3> time_attribute_names{"time", "dt", "theta"};

/**
 * Reads the metadata of rank zero's restart file on rank zero and sends it to every rank in one
 * broadcast, which also says whether rank zero failed. Only rank zero opens the file, so the other
 * ranks' files may be on storage that only their nodes can see. Throws std::invalid_argument on
 * every rank if rank zero cannot read it. Collective.
 */
RestartHeader
ReadRestartHeader(const std::filesystem::path& fname, const std::string& problem_name)
{
  RestartHeader header;
  std::optional<std::string> local_error;
  if (opensn::mpi_comm.rank() == 0)
    local_error = CaptureLocalError(
      [&]()
      {
        const auto header_path = RankRestartPath(fname, 0);
        const H5FileHandle file(H5Fopen(header_path.c_str(), H5F_ACC_RDONLY, H5P_DEFAULT));
        ThrowInvalidArgumentIf(file.Id() < 0,
                               problem_name + ": failed to open restart file `" +
                                 header_path.string() + "`.");
        bool success = H5ReadOptionalAttribute<unsigned int>(
          file.Id(), "restart_format_version", header.format_version);
        if (header.format_version >= CELLWISE_RESTART_VERSION)
        {
          success &= H5ReadAttribute<int>(file.Id(), "mpi_size", header.writer_mpi_size);
          success &= H5ReadAttribute<unsigned int>(file.Id(), "num_moments", header.num_moments);
          success &= H5ReadAttribute<unsigned int>(file.Id(), "num_groups", header.num_groups);
          success &=
            H5ReadAttribute<unsigned int>(file.Id(), "num_precursors", header.num_precursors);
          for (size_t i = 0; i < time_attribute_names.size(); ++i)
          {
            header.has_time_attributes[i] = H5Aexists(file.Id(), time_attribute_names[i]) > 0;
            if (header.has_time_attributes[i])
              success &= H5ReadAttribute<double>(
                file.Id(), time_attribute_names[i], header.time_attributes[i]);
          }
          header.has_adjoint = H5Aexists(file.Id(), "adjoint") > 0;
          if (header.has_adjoint)
            success &= H5ReadAttribute<bool>(file.Id(), "adjoint", header.adjoint);
          header.has_phi_new = H5Has(file.Id(), "phi_new");
          header.has_precursors_new = H5Has(file.Id(), "precursors_new");
          const bool has_run_id = H5Aexists(file.Id(), "restart_run_id") > 0;
          header.has_identity = H5Aexists(file.Id(), "restart_generation") > 0;
          ThrowInvalidArgumentIf(has_run_id != header.has_identity,
                                 problem_name + ": restart file `" + header_path.string() +
                                   "` has only one of restart_run_id and restart_generation.");
          if (header.has_identity)
          {
            success &= H5ReadAttribute<std::uint64_t>(file.Id(), "restart_run_id", header.run_id);
            success &=
              H5ReadAttribute<std::uint64_t>(file.Id(), "restart_generation", header.generation);
          }
        }
        ThrowInvalidArgumentIf(not success,
                               problem_name + ": failed to read the metadata of restart file `" +
                                 header_path.string() + "`.");
      });

  // The integers are small enough to be exact as doubles.
  std::array<double, 19> values{local_error ? 1.0 : 0.0,
                                static_cast<double>(header.format_version),
                                static_cast<double>(header.writer_mpi_size),
                                static_cast<double>(header.num_moments),
                                static_cast<double>(header.num_groups),
                                static_cast<double>(header.num_precursors),
                                header.has_time_attributes[0] ? 1.0 : 0.0,
                                header.has_time_attributes[1] ? 1.0 : 0.0,
                                header.has_time_attributes[2] ? 1.0 : 0.0,
                                header.time_attributes[0],
                                header.time_attributes[1],
                                header.time_attributes[2],
                                (header.has_adjoint ? 1.0 : 0.0) + (header.adjoint ? 2.0 : 0.0),
                                header.has_phi_new ? 1.0 : 0.0,
                                header.has_precursors_new ? 1.0 : 0.0,
                                header.has_identity ? 1.0 : 0.0,
                                static_cast<double>(header.run_id & restart_run_id_mask),
                                static_cast<double>(header.generation >> 32),
                                static_cast<double>(header.generation & 0xffffffffULL)};
  opensn::mpi_comm.broadcast(values.data(), static_cast<int>(values.size()), 0);
  if (values[0] != 0.0)
    ThrowLocalErrorOnEveryRank<std::invalid_argument>(local_error);
  header.format_version = static_cast<unsigned int>(values[1]);
  header.writer_mpi_size = static_cast<int>(values[2]);
  header.num_moments = static_cast<unsigned int>(values[3]);
  header.num_groups = static_cast<unsigned int>(values[4]);
  header.num_precursors = static_cast<unsigned int>(values[5]);
  for (size_t i = 0; i < header.has_time_attributes.size(); ++i)
  {
    header.has_time_attributes[i] = values[6 + i] != 0.0;
    header.time_attributes[i] = values[9 + i];
  }
  const auto adjoint_flags = static_cast<int>(values[12]);
  header.has_adjoint = (adjoint_flags & 1) != 0;
  header.adjoint = (adjoint_flags & 2) != 0;
  header.has_phi_new = values[13] != 0.0;
  header.has_precursors_new = values[14] != 0.0;
  header.has_identity = values[15] != 0.0;
  header.run_id = static_cast<std::uint64_t>(values[16]);
  // The generation is sent as two 32-bit halves, which doubles hold exactly.
  header.generation =
    (static_cast<std::uint64_t>(values[17]) << 32) | static_cast<std::uint64_t>(values[18]);
  return header;
}

} // namespace

bool
LBSProblem::ReadRestartData(const RestartDataHook& extra_reader,
                            const std::filesystem::path& read_path,
                            bool allow_transient_initialization_from_steady)
{
  CaliperRegionScope cali_restart_io_scope("RestartIO", CaliperRestartIOScopeDepth());

  const auto& fname = read_path.empty() ? GetOptions().restart.read_path : read_path;
  OpenSnInvalidArgumentIf(fname.empty(), GetName() + ": restart read path is empty.");

  // Each rank builds the paths of the files it opens where their failures are carried to every
  // rank: rank 0 in the header read, the others in the file checks below.
  const auto header = ReadRestartHeader(fname, GetName());
  bool success = true;

  const unsigned int restart_format_version = header.format_version;
  OpenSnInvalidArgumentIf(
    restart_format_version == 0 or restart_format_version > CELLWISE_RESTART_VERSION,
    GetName() + ": unsupported restart format version " + std::to_string(restart_format_version) +
      ". The newest supported version is " + std::to_string(CELLWISE_RESTART_VERSION) + ".");

  if (restart_format_version < CELLWISE_RESTART_VERSION)
  {
    // Each rank reads its own file, including the solver's restart data. A failure on one rank is
    // raised on every rank, because the others would otherwise wait in the collective calls that
    // follow.
    const H5FileHandle file(H5Fopen(fname.c_str(), H5F_ACC_RDONLY, H5P_DEFAULT));
    RunWithCollectiveErrors<std::invalid_argument>(
      [&]()
      {
        success &= (file.Id() >= 0);
        ThrowInvalidArgumentIf(
          file.Id() < 0, GetName() + ": failed to open restart file `" + fname.string() + "`.");

        // Legacy files hold each rank's unknowns without the pad entries of the flux-moment layout.
        const size_t expected_phi_size = flux_moment_layout_.GetNumLocalDOFs();
        const size_t expected_precursor_size = precursor_new_local_.size();
        if (H5Aexists(file.Id(), "mpi_size") > 0)
        {
          int restart_mpi_size = 0;
          success &= H5ReadAttribute<int>(file.Id(), "mpi_size", restart_mpi_size);
          ThrowInvalidArgumentIf(
            restart_mpi_size != opensn::mpi_comm.size(),
            GetName() + ": legacy restart was written with " + std::to_string(restart_mpi_size) +
              " MPI ranks but this run uses " + std::to_string(opensn::mpi_comm.size()) + ".");
        }
        if (H5Aexists(file.Id(), "mpi_rank") > 0)
        {
          int restart_mpi_rank = -1;
          success &= H5ReadAttribute<int>(file.Id(), "mpi_rank", restart_mpi_rank);
          ThrowInvalidArgumentIf(restart_mpi_rank != opensn::mpi_comm.rank(),
                                 GetName() + ": legacy restart file rank metadata is " +
                                   std::to_string(restart_mpi_rank) + " but this process rank is " +
                                   std::to_string(opensn::mpi_comm.rank()) + ".");
        }

        // Legacy files hold each rank's flux in [node][moment][group] order.
        std::vector<double> legacy_phi;
        const bool read_phi_old =
          ReadSizedDoubleVector(file.Id(), "phi_old", legacy_phi, expected_phi_size, GetName());
        success &= read_phi_old;
        if (read_phi_old)
          phi_old_local_.Assign(flux_moment_layout_.FromNodeMomentGroupOrder(legacy_phi));
        if (H5Has(file.Id(), "phi_new"))
        {
          const bool read_phi_new =
            ReadSizedDoubleVector(file.Id(), "phi_new", legacy_phi, expected_phi_size, GetName());
          success &= read_phi_new;
          if (read_phi_new)
            phi_new_local_.Assign(flux_moment_layout_.FromNodeMomentGroupOrder(legacy_phi));
        }
        else
          phi_new_local_.Assign(phi_old_local_.Data());

        if (H5Has(file.Id(), "precursors_new"))
          success &= ReadPrecursorVector(file.Id(),
                                         precursor_new_local_,
                                         expected_precursor_size,
                                         *this,
                                         restart_format_version,
                                         allow_transient_initialization_from_steady);

        double time = GetTime();
        double dt = GetTimeStep();
        double theta = GetTheta();
        bool adjoint = GetOptions().adjoint;
        success &= H5ReadOptionalAttribute<double>(file.Id(), "time", time);
        success &= H5ReadOptionalAttribute<double>(file.Id(), "dt", dt);
        success &= H5ReadOptionalAttribute<double>(file.Id(), "theta", theta);
        success &= H5ReadOptionalAttribute<bool>(file.Id(), "adjoint", adjoint);
        ThrowInvalidArgumentIf(adjoint != GetOptions().adjoint,
                               GetName() + ": restart adjoint mode does not match the configured "
                                           "problem mode.");
        // These datasets were added with the cellwise format.
        if (const auto vectors = GetRestartCellwiseVectors(); not vectors.empty())
          throw std::invalid_argument(GetName() + ": restart format version " +
                                      std::to_string(restart_format_version) +
                                      " does not hold the dataset `" + vectors.front().name +
                                      "` that this problem requires.");
        if (extra_reader)
          success &= extra_reader(file.Id());
        ThrowInvalidArgumentIf(not success,
                               GetName() + ": failed to read restart file `" + fname.string() +
                                 "`. A dataset or attribute could not be read.");
        SetTime(time);
        SetTimeStep(dt);
        SetTheta(theta);
      });
    ReadProblemRestartData(
      file.Id(), allow_transient_initialization_from_steady, false, std::nullopt);
  }
  else
  {
    const int writer_mpi_size = header.writer_mpi_size;
    const unsigned int file_num_moments = header.num_moments;
    const unsigned int file_num_groups = header.num_groups;
    const unsigned int file_num_precursors = header.num_precursors;
    OpenSnInvalidArgumentIf(writer_mpi_size <= 0,
                            GetName() + ": restart contains an invalid writer MPI size.");
    OpenSnInvalidArgumentIf(file_num_moments != GetNumMoments() or
                              file_num_groups != GetNumGroups(),
                            GetName() + ": restart moment/group layout is incompatible with the "
                                        "configured problem.");
    OpenSnInvalidArgumentIf(file_num_precursors != GetNumPrecursors() and
                              not allow_transient_initialization_from_steady,
                            GetName() + ": restart precursor layout is incompatible with the "
                                        "configured problem.");

    // Each rank checks the writer files rank, rank + P, rank + 2P and so on, for P ranks, so
    // every file is checked when fewer ranks read than wrote. Every file's checkpoint must come
    // from the same time step as rank zero's. A rank's own file must also hold readable mesh data,
    // which decides whether the partition is the same. A bad file is raised on every rank, because
    // the others would otherwise wait in the next collective.
    bool same_partition = writer_mpi_size == opensn::mpi_comm.size();
    if (opensn::mpi_comm.rank() >= writer_mpi_size)
      same_partition = false;
    // A rank beyond the writers reads the solver's restart data from rank zero's file.
    std::filesystem::path local_writer_path;
    // After the two common flags come one flag per groupset for a match, for a mismatch, and for
    // angular data without a stored layout. A writer with no angular data for a groupset, or a
    // reader with no assigned file, sets none of them.
    const size_t num_gs = groupsets_.size();
    OpenSnInvalidArgumentIf(num_gs > (std::numeric_limits<int>::max() - 2) / 3,
                            GetName() + ": too many groupsets for the restart layout reduction.");
    const size_t matched_flags = 2;
    const size_t differed_flags = matched_flags + num_gs;
    const size_t unverified_flags = differed_flags + num_gs;
    std::vector<int> local_flags(unverified_flags + num_gs);
    const auto validation_error = CaptureLocalError(
      [&]()
      {
        local_writer_path = RankRestartPath(
          fname, opensn::mpi_comm.rank() < writer_mpi_size ? opensn::mpi_comm.rank() : 0);
        for (int writer_rank = opensn::mpi_comm.rank(); writer_rank < writer_mpi_size;
             writer_rank += opensn::mpi_comm.size())
        {
          const auto writer_path = RankRestartPath(fname, writer_rank);
          const H5FileHandle writer_file(H5Fopen(writer_path.c_str(), H5F_ACC_RDONLY, H5P_DEFAULT));
          ThrowInvalidArgumentIf(writer_file.Id() < 0,
                                 GetName() + ": failed to open restart file `" +
                                   writer_path.string() + "`.");
          unsigned int writer_version = 0;
          ThrowInvalidArgumentIf(
            not H5ReadAttribute(writer_file.Id(), "restart_format_version", writer_version) or
              writer_version != restart_format_version,
            GetName() + ": format version differs in restart file `" + writer_path.string() + "`.");
          for (size_t i = 0; i < time_attribute_names.size(); ++i)
          {
            const auto* attribute = time_attribute_names[i];
            const bool header_has = header.has_time_attributes[i];
            double actual = 0.0;
            ThrowInvalidArgumentIf(
              header_has != (H5Aexists(writer_file.Id(), attribute) > 0) or
                (header_has and (not H5ReadAttribute(writer_file.Id(), attribute, actual) or
                                 actual != header.time_attributes[i])),
              GetName() + ": restart file `" + writer_path.string() + "` has `" + attribute +
                "` metadata that differs from rank zero's restart file.");
          }
          // Steady-state and k-eigenvalue restarts all have the same time, so the run ID and the
          // generation tell their files apart.
          std::uint64_t run_id = 0;
          std::uint64_t generation = 0;
          const bool has_run_id = H5Aexists(writer_file.Id(), "restart_run_id") > 0;
          const bool has_identity = H5Aexists(writer_file.Id(), "restart_generation") > 0;
          ThrowInvalidArgumentIf(
            has_run_id != has_identity or header.has_identity != has_identity or
              (has_identity and
               (not H5ReadAttribute<std::uint64_t>(writer_file.Id(), "restart_run_id", run_id) or
                not H5ReadAttribute<std::uint64_t>(
                  writer_file.Id(), "restart_generation", generation) or
                (run_id & restart_run_id_mask) != header.run_id or
                generation != header.generation)),
            GetName() + ": restart file `" + writer_path.string() +
              "` is from a different restart than rank zero's restart file.");
          for (size_t gs = 0; gs < num_gs; ++gs)
          {
            const auto status = CheckRestartLayout(writer_file.Id(), groupsets_[gs]);
            if (status == RestartLayoutStatus::MATCHES)
              local_flags[matched_flags + gs] = 1;
            else if (status == RestartLayoutStatus::DIFFERS)
              local_flags[differed_flags + gs] = 1;
            else if (status == RestartLayoutStatus::UNVERIFIED)
              local_flags[unverified_flags + gs] = 1;
          }
          if (writer_rank == opensn::mpi_comm.rank())
          {
            RestartMeshData local_data;
            ThrowInvalidArgumentIf(not ReadRestartMeshData(writer_file.Id(), local_data),
                                   GetName() + ": failed to read the mesh data in restart file `" +
                                     writer_path.string() + "`.");
            same_partition = same_partition and SameLocalPartition(*this, local_data);
          }
        }
      });
    // The failure of the checks is carried in the reduction that decides the partition.
    local_flags[0] = validation_error ? 1 : 0;
    local_flags[1] = same_partition ? 0 : 1;
    std::vector<int> global_flags(local_flags.size());
    opensn::mpi_comm.all_reduce(local_flags.data(),
                                static_cast<int>(local_flags.size()),
                                global_flags.data(),
                                mpi::op::max<int>());
    if (global_flags[0] != 0)
      ThrowLocalErrorOnEveryRank<std::invalid_argument>(validation_error);
    same_partition = global_flags[1] == 0;
    bool layout_matches = true;
    for (size_t gs = 0; gs < num_gs; ++gs)
    {
      const bool matched = global_flags[matched_flags + gs];
      const bool differed = global_flags[differed_flags + gs];
      OpenSnInvalidArgumentIf(
        matched and differed,
        GetName() + ": inconsistent restart angular quadrature across writer files for groupset " +
          std::to_string(gs) + ".");
      if (differed)
        layout_matches = false;
    }
    LBSSolverIO::WarnUnverifiedRestartLayouts(std::span(global_flags).subspan(unverified_flags));

    // Every rank wrote the solver's restart data, such as k, to its own file. A rank beyond the
    // writers reads rank zero's.
    const H5FileHandle local_writer_file(
      H5Fopen(local_writer_path.c_str(), H5F_ACC_RDONLY, H5P_DEFAULT));

    RunWithCollectiveErrors<std::invalid_argument>(
      [&]()
      {
        const size_t phi_stride = static_cast<size_t>(GetNumMoments()) * GetNumGroups();
        success &= ReadCellwiseDataset(fname,
                                       writer_mpi_size,
                                       same_partition,
                                       "phi_old",
                                       *this,
                                       phi_old_local_.Data(),
                                       CellwiseField::PHI,
                                       phi_stride);
        if (header.has_phi_new)
          success &= ReadCellwiseDataset(fname,
                                         writer_mpi_size,
                                         same_partition,
                                         "phi_new",
                                         *this,
                                         phi_new_local_.Data(),
                                         CellwiseField::PHI,
                                         phi_stride);
        else
          phi_new_local_.Assign(phi_old_local_.Data());

        if (header.has_precursors_new)
          success &= ReadCellwiseDataset(fname,
                                         writer_mpi_size,
                                         same_partition,
                                         "precursors_new",
                                         *this,
                                         precursor_new_local_,
                                         CellwiseField::NODAL,
                                         GetMaxPrecursorsPerMaterial());

        for (const auto& vector : GetRestartCellwiseVectors())
          success &=
            ReadCellwiseDataset(fname,
                                writer_mpi_size,
                                same_partition,
                                vector.name,
                                *this,
                                vector.values,
                                vector.per_node ? CellwiseField::NODAL : CellwiseField::CELL,
                                vector.stride);

        const double time = header.has_time_attributes[0] ? header.time_attributes[0] : GetTime();
        const double dt = header.has_time_attributes[1] ? header.time_attributes[1] : GetTimeStep();
        const double theta = header.has_time_attributes[2] ? header.time_attributes[2] : GetTheta();
        const bool adjoint = header.has_adjoint ? header.adjoint : GetOptions().adjoint;
        ThrowInvalidArgumentIf(adjoint != GetOptions().adjoint,
                               GetName() + ": restart adjoint mode does not match the configured "
                                           "problem mode.");
        ThrowInvalidArgumentIf(local_writer_file.Id() < 0,
                               GetName() + ": failed to open restart file `" +
                                 local_writer_path.string() + "`.");
        if (extra_reader)
          success &= extra_reader(local_writer_file.Id());
        ThrowInvalidArgumentIf(not success,
                               GetName() + ": failed to read restart data from `" + fname.string() +
                                 "`. A dataset or attribute could not be read.");
        SetTime(time);
        SetTimeStep(dt);
        SetTheta(theta);
      });

    ReadProblemRestartData(local_writer_file.Id(),
                           allow_transient_initialization_from_steady,
                           not same_partition,
                           layout_matches);
  }

  // Every failure above is raised on every rank, so the ranks agree that the read succeeded. A
  // dataset or attribute that cannot be read is an error rather than a fallback to the initial
  // state. After an error the problem holds partly loaded data, so it must not be solved.
  RestartDataRead();
  log.Log() << "Successfully read restart data" << std::endl;
  return true;
}

bool
LBSProblem::TriggerRestartDump() const
{
  const auto& restart = GetOptions().restart;
  if (restart.write_time_interval <= std::chrono::seconds(0))
    return false;

  bool write_due = mpi_comm.rank() == 0 and restart.IsWriteDue();
  mpi_comm.broadcast(write_due, 0);
  return write_due;
}

bool
LBSProblem::WriteRestartData(const RestartDataHook& extra_writer)
{
  CaliperRegionScope cali_restart_io_scope("RestartIO", CaliperRestartIOScopeDepth());

  const auto& fname = GetOptions().restart.write_path;
  OpenSnInvalidArgumentIf(fname.empty(), GetName() + ": restart write path is empty.");
  // Before the file is created, so that a refused write does not truncate an earlier restart.
  CheckRestartWritable();

  // Every rank writes the same run ID and generation, which tell this restart's files from those of
  // other restarts. Rank 0 chooses the run ID at the first write of each problem, also when the
  // problem started from a restart, so that two runs resumed from one restart write different
  // IDs. It costs one broadcast per problem.
  if (restart_run_id_ == 0)
  {
    if (opensn::mpi_comm.rank() == 0)
    {
      // std::random_device can throw when no entropy source is available. Rank 0 then seeds from
      // the clock alone, so that it always reaches the broadcast.
      auto seed =
        static_cast<std::uint64_t>(std::chrono::steady_clock::now().time_since_epoch().count());
      try
      {
        std::random_device device;
        seed ^= (static_cast<std::uint64_t>(device()) << 32) ^ device();
      }
      catch (const std::exception&)
      {
        seed ^=
          static_cast<std::uint64_t>(std::chrono::system_clock::now().time_since_epoch().count());
      }
      std::mt19937_64 generator(seed);
      while (restart_run_id_ == 0)
        restart_run_id_ = generator() & restart_run_id_mask;
    }
    opensn::mpi_comm.broadcast(restart_run_id_, 0);
  }
  ++restart_generation_;

  // Write a temporary file first. The previous checkpoint stays in place until every rank has
  // written its new file.
  auto tmp_fname = fname;
  tmp_fname += ".tmp";
  H5FileHandle file(H5Fcreate(tmp_fname.c_str(), H5F_ACC_TRUNC, H5P_DEFAULT, H5P_DEFAULT));
  // A rank removes the temporary file after a failure only if it created it, because another
  // process may own a file of that name.
  const bool created = file.Id() >= 0;
  bool success = created;
  // An exception while writing, for example from `extra_writer`, is carried in the vote below, so
  // that the other ranks do not wait for this one.
  const auto local_error = CaptureLocalError(
    [&]()
    {
      if (not created)
        return;
      success &= H5CreateAttribute<unsigned int>(
        file.Id(), "restart_format_version", CELLWISE_RESTART_VERSION);
      success &= H5CreateAttribute<int>(file.Id(), "mpi_size", opensn::mpi_comm.size());
      success &= H5CreateAttribute<int>(file.Id(), "mpi_rank", opensn::mpi_comm.rank());
      success &= H5CreateAttribute<std::uint64_t>(file.Id(), "restart_run_id", restart_run_id_);
      success &=
        H5CreateAttribute<std::uint64_t>(file.Id(), "restart_generation", restart_generation_);
      success &= H5CreateAttribute<unsigned int>(file.Id(), "num_moments", GetNumMoments());
      success &= H5CreateAttribute<unsigned int>(file.Id(), "num_groups", GetNumGroups());
      success &= H5WriteDataset1D(file.Id(), "moment_harmonics", detail::MomentHarmonics(*this));
      success &= H5CreateAttribute<unsigned int>(file.Id(), "num_precursors", GetNumPrecursors());
      success &= H5CreateAttribute<double>(file.Id(), "time", GetTime());
      success &= H5CreateAttribute<double>(file.Id(), "dt", GetTimeStep());
      success &= H5CreateAttribute<double>(file.Id(), "theta", GetTheta());
      success &= H5CreateAttribute<bool>(file.Id(), "adjoint", GetOptions().adjoint);
      success &= WriteRestartMeshData(file.Id(), *this);
      const size_t phi_stride = static_cast<size_t>(GetNumMoments()) * GetNumGroups();
      success &= WriteCellwiseDataset(
        file.Id(), "phi_old", *this, phi_old_local_.Data(), CellwiseField::PHI, phi_stride);
      success &= WriteCellwiseDataset(
        file.Id(), "phi_new", *this, phi_new_local_.Data(), CellwiseField::PHI, phi_stride);

      const auto& precursors_new_local = GetPrecursorsNewLocal();
      if (not precursors_new_local.empty())
        success &= WriteCellwiseDataset(file.Id(),
                                        "precursors_new",
                                        *this,
                                        precursors_new_local,
                                        CellwiseField::NODAL,
                                        GetMaxPrecursorsPerMaterial());

      for (const auto& vector : GetRestartCellwiseVectors())
        success &=
          WriteCellwiseDataset(file.Id(),
                               vector.name,
                               *this,
                               vector.values,
                               vector.per_node ? CellwiseField::NODAL : CellwiseField::CELL,
                               vector.stride);

      success &= WriteProblemRestartData(file.Id());
      if (extra_writer)
        success &= extra_writer(file.Id());
      success &= H5Fflush(file.Id(), H5F_SCOPE_GLOBAL) >= 0;
    });
  // Close the file before it is renamed or removed. A failed close fails the write.
  success = file.Close() and success and not local_error;

  int local_flags[2] = {success ? 0 : 1, local_error ? 1 : 0};
  int flags[2] = {0, 0};
  opensn::mpi_comm.all_reduce(local_flags, 2, flags, mpi::op::max<int>());
  if (flags[0] != 0)
  {
    std::error_code error;
    if (created)
      std::filesystem::remove(tmp_fname, error);
    if (flags[1] != 0)
      ThrowLocalErrorOnEveryRank(local_error);
    if (not success)
      log.LogAllWarning() << "Failed to write restart file " << fname;
    log.Log0Warning() << "Failed to write restart data. Any previous restart files are kept.";
    return false;
  }

  // The rename is not agreed between ranks, which would cost a synchronization in every write. A
  // rank whose rename fails reports it and returns false.
  std::error_code error;
  std::filesystem::rename(tmp_fname, fname, error);
  if (error)
  {
    log.LogAllWarning() << "Failed to rename " << tmp_fname << " to " << fname << ": "
                        << error.message() << ". This rank's previous restart file is kept.";
    return false;
  }

  UpdateRestartWriteTime();
  log.Log() << "Wrote restart data. A rank whose rename failed reported it.";
  return true;
}

void
LBSSolverIO::WarnUnverifiedRestartLayouts(std::span<const int> unverified)
{
  for (size_t gs = 0; gs < unverified.size(); ++gs)
    if (unverified[gs] != 0)
      log.Log0Warning() << "Restart has no angular quadrature for groupset " << gs
                        << ". Verify that directions and groups match.";
}

bool
LBSSolverIO::ReadRestartData(LBSProblem& lbs_problem,
                             const std::function<bool(hid_t)>& extra_reader,
                             const std::filesystem::path& read_path,
                             bool allow_transient_initialization_from_steady)
{
  return lbs_problem.ReadRestartData(
    extra_reader, read_path, allow_transient_initialization_from_steady);
}

bool
LBSSolverIO::WriteRestartData(LBSProblem& lbs_problem,
                              const std::function<bool(hid_t)>& extra_writer)
{
  return lbs_problem.WriteRestartData(extra_writer);
}

} // namespace opensn
