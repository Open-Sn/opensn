// SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#include "modules/linear_boltzmann_solvers/lbs_problem/io/lbs_problem_io.h"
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
#include <stdexcept>
#include <string>

namespace opensn
{
namespace
{

constexpr unsigned int PRECURSOR_NODE_LAYOUT_VERSION = 2;
constexpr unsigned int CELLWISE_RESTART_VERSION = 3;

enum class CellwiseField
{
  PHI,
  PRECURSOR
};

struct RestartMeshData
{
  std::vector<uint64_t> cell_ids;
  std::vector<uint64_t> num_cell_nodes;
  std::vector<double> nodes_x;
  std::vector<double> nodes_y;
  std::vector<double> nodes_z;
};

std::filesystem::path
RankRestartPath(const std::filesystem::path& current_rank_path, int target_rank)
{
  auto path = current_rank_path.string();
  const auto suffix = std::to_string(opensn::mpi_comm.rank()) + std::string(".restart.h5");
  OpenSnInvalidArgumentIf(not path.ends_with(suffix),
                          "Restart path \"" + path + "\" does not end in \"" + suffix +
                            "\". Expected the form <stem><rank>.restart.h5.");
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
                          "Restart file: The datasets \"mesh/cell_ids\" (" +
                            std::to_string(data.cell_ids.size()) +
                            ") and \"mesh/num_cell_nodes\" (" +
                            std::to_string(data.num_cell_nodes.size()) + ") have different sizes.");
  const auto num_nodes =
    std::accumulate(data.num_cell_nodes.begin(), data.num_cell_nodes.end(), uint64_t{0});
  OpenSnInvalidArgumentIf(data.nodes_x.size() != num_nodes or data.nodes_y.size() != num_nodes or
                            data.nodes_z.size() != num_nodes,
                          "Restart file: The node coordinates do not have the " +
                            std::to_string(num_nodes) + " nodes of \"mesh/num_cell_nodes\".");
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
    OpenSnInternalErrorIf(nodes.size() != num_nodes,
                          problem.GetName() + ": Cell " + std::to_string(cell->global_id) +
                            " has " + std::to_string(nodes.size()) + " node locations but " +
                            std::to_string(num_nodes) + " nodes.");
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
                     CellwiseField field)
{
  const auto& grid = problem.GetGrid();
  const auto& discretization = problem.GetSpatialDiscretization();
  const auto& transport_views = problem.GetCellTransportViews();
  const auto stride = field == CellwiseField::PHI ? problem.GetNumMoments() * problem.GetNumGroups()
                                                  : problem.GetMaxPrecursorsPerMaterial();
  std::vector<double> values;
  values.reserve(source.size());

  for (const auto& cell : grid->GetLocalCells())
    for (size_t i = 0; i < discretization.GetCellNumNodes(*cell); ++i)
      for (size_t c = 0; c < stride; ++c)
      {
        size_t dof = 0;
        if (field == CellwiseField::PHI)
        {
          const auto m = c / problem.GetNumGroups();
          const auto g = c % problem.GetNumGroups();
          dof = transport_views[cell->local_id].MapDOF(i, m, g);
        }
        else
          dof = discretization.MapDOFLocal(*cell, i) * stride + c;
        OpenSnInternalErrorIf(dof >= source.size(),
                              problem.GetName() + ": Restart dataset \"" + dataset_name +
                                "\" maps DOF " + std::to_string(dof) +
                                " outside the source vector of size " +
                                std::to_string(source.size()) + ".");
        values.push_back(source[dof]);
      }

  OpenSnInternalErrorIf(values.size() != source.size(),
                        problem.GetName() + ": Restart dataset \"" + dataset_name + "\" has " +
                          std::to_string(values.size()) + " values, but the source vector has " +
                          std::to_string(source.size()) + ".");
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
                    CellwiseField field)
{
  const auto& grid = problem.GetGrid();
  const auto& discretization = problem.GetSpatialDiscretization();
  const auto& transport_views = problem.GetCellTransportViews();
  const auto stride = field == CellwiseField::PHI ? problem.GetNumMoments() * problem.GetNumGroups()
                                                  : problem.GetMaxPrecursorsPerMaterial();
  std::vector<bool> found(grid->GetLocalCellCount(), false);
  std::fill(destination.begin(), destination.end(), 0.0);

  const int first_writer_rank = same_partition ? opensn::mpi_comm.rank() : 0;
  const int end_writer_rank = same_partition ? first_writer_rank + 1 : writer_mpi_size;
  for (int writer_rank = first_writer_rank; writer_rank < end_writer_rank; ++writer_rank)
  {
    const auto path = RankRestartPath(current_rank_path, writer_rank);
    const H5FileHandle file(H5Fopen(path.c_str(), H5F_ACC_RDONLY, H5P_DEFAULT));
    OpenSnInvalidArgumentIf(file.Id() < 0,
                            problem.GetName() + ": Failed to open restart file \"" + path.string() +
                              "\".");

    RestartMeshData data;
    bool success = ReadRestartMeshData(file.Id(), data);
    std::vector<double> values;
    success &= H5ReadDataset1D<double>(file.Id(), dataset_name, values);
    OpenSnInvalidArgumentIf(not success,
                            problem.GetName() + ": Failed to read the mesh data or the dataset \"" +
                              dataset_name + "\" from restart file \"" + path.string() + "\".");

    const auto num_nodes =
      std::accumulate(data.num_cell_nodes.begin(), data.num_cell_nodes.end(), uint64_t{0});
    OpenSnInvalidArgumentIf(values.size() != num_nodes * stride,
                            problem.GetName() + ": Restart dataset \"" + dataset_name + "\" in \"" +
                              path.string() + "\" has size " + std::to_string(values.size()) +
                              ", but its cell metadata requires " +
                              std::to_string(num_nodes * stride) + ".");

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
                                problem.GetName() + ": Cell " + std::to_string(cell_id) +
                                  " appears more than once in the restart data (again in \"" +
                                  path.string() + "\").");
        const auto& local_nodes = discretization.GetCellNodeLocations(cell);
        OpenSnInvalidArgumentIf(local_nodes.size() != num_nodes_in_cell,
                                problem.GetName() + ": Cell " + std::to_string(cell_id) + " has " +
                                  std::to_string(num_nodes_in_cell) + " nodes in restart file \"" +
                                  path.string() + "\", but " + std::to_string(local_nodes.size()) +
                                  " in the problem.");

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
            problem.GetName() + ": The node coordinates of cell " + std::to_string(cell_id) +
              " in restart file \"" + path.string() + "\" do not match the mesh.");
          file_to_local_node[i] = best_node;
          local_node_used[best_node] = true;
        }

        for (size_t i = 0; i < num_nodes_in_cell; ++i)
          for (size_t component = 0; component < stride; ++component)
          {
            size_t dof = 0;
            if (field == CellwiseField::PHI)
            {
              const auto m = component / problem.GetNumGroups();
              const auto g = component % problem.GetNumGroups();
              dof = transport_views[cell.local_id].MapDOF(file_to_local_node[i], m, g);
            }
            else
              dof = discretization.MapDOFLocal(cell, file_to_local_node[i]) * stride + component;
            OpenSnInternalErrorIf(dof >= destination.size(),
                                  problem.GetName() + ": Restart dataset \"" + dataset_name +
                                    "\" maps DOF " + std::to_string(dof) +
                                    " outside the local vector of size " +
                                    std::to_string(destination.size()) + ".");
            destination[dof] = values.at(value_offset + i * stride + component);
          }
        found[cell.local_id] = true;
      }
      node_offset += num_nodes_in_cell;
      value_offset += num_nodes_in_cell * stride;
    }
  }

  const auto missing = std::find(found.begin(), found.end(), false);
  if (missing != found.end())
  {
    const auto local_id = std::distance(found.begin(), missing);
    const auto& cell = *std::next(grid->GetLocalCells().begin(), local_id);
    OpenSnInvalidArgument(problem.GetName() + ": The restart dataset \"" + dataset_name +
                          "\" is missing global cell " + std::to_string(cell->global_id) + ".");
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
                            problem_name + ": Restart dataset \"" + dataset_name + "\" has size " +
                              std::to_string(values.size()) + ". Expected " +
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
                            ": Cannot remap restart precursor data without local cells and nodes.");
  OpenSnInvalidArgumentIf(
    values.size() % num_layout_entities != 0 or expected_size % num_local_nodes != 0,
    problem.GetName() + ": Restart dataset \"precursors_new\" cannot be remapped from size " +
      std::to_string(values.size()) + " to " + std::to_string(expected_size) + ".");

  const size_t old_stride = values.size() / num_layout_entities;
  const size_t new_stride = expected_size / num_local_nodes;
  OpenSnInvalidArgumentIf(not allow_size_remap and old_stride != new_stride,
                          problem.GetName() + ": Restart dataset \"precursors_new\" has size " +
                            std::to_string(values.size()) + ". Expected " +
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
        OpenSnInvalidArgumentIf(file.Id() < 0,
                                problem_name + ": Failed to open restart file \"" +
                                  header_path.string() + "\".");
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
          OpenSnInvalidArgumentIf(has_run_id != header.has_identity,
                                  problem_name + ": Restart file \"" + header_path.string() +
                                    "\" has only one of the attributes \"restart_run_id\" and "
                                    "\"restart_generation\".");
          if (header.has_identity)
          {
            success &= H5ReadAttribute<std::uint64_t>(file.Id(), "restart_run_id", header.run_id);
            success &=
              H5ReadAttribute<std::uint64_t>(file.Id(), "restart_generation", header.generation);
          }
        }
        OpenSnInvalidArgumentIf(not success,
                                problem_name + ": Failed to read the metadata of restart file \"" +
                                  header_path.string() + "\".");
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
  OpenSnInvalidArgumentIf(fname.empty(), GetName() + ": The restart read path is empty.");

  // Each rank builds the paths of the files it opens where their failures are carried to every
  // rank: rank 0 in the header read, the others in the file checks below.
  const auto header = ReadRestartHeader(fname, GetName());
  bool success = true;

  const unsigned int restart_format_version = header.format_version;
  OpenSnInvalidArgumentIf(
    restart_format_version == 0 or restart_format_version > CELLWISE_RESTART_VERSION,
    GetName() + ": Restart file \"" + RankRestartPath(fname, 0).string() +
      "\" has unsupported format version " + std::to_string(restart_format_version) +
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
        OpenSnInvalidArgumentIf(
          file.Id() < 0, GetName() + ": Failed to open restart file \"" + fname.string() + "\".");

        const size_t expected_phi_size = phi_old_local_.Size();
        const size_t expected_precursor_size = precursor_new_local_.size();
        if (H5Aexists(file.Id(), "mpi_size") > 0)
        {
          int restart_mpi_size = 0;
          success &= H5ReadAttribute<int>(file.Id(), "mpi_size", restart_mpi_size);
          OpenSnInvalidArgumentIf(restart_mpi_size != opensn::mpi_comm.size(),
                                  GetName() + ": Legacy restart file \"" + fname.string() +
                                    "\" was written with " + std::to_string(restart_mpi_size) +
                                    " MPI ranks, but this run uses " +
                                    std::to_string(opensn::mpi_comm.size()) + ".");
        }
        if (H5Aexists(file.Id(), "mpi_rank") > 0)
        {
          int restart_mpi_rank = -1;
          success &= H5ReadAttribute<int>(file.Id(), "mpi_rank", restart_mpi_rank);
          OpenSnInvalidArgumentIf(restart_mpi_rank != opensn::mpi_comm.rank(),
                                  GetName() + ": Legacy restart file \"" + fname.string() +
                                    "\" was written by rank " + std::to_string(restart_mpi_rank) +
                                    ", but this process rank is " +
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
        OpenSnInvalidArgumentIf(adjoint != GetOptions().adjoint,
                                GetName() + ": The restart adjoint mode (" +
                                  (adjoint ? "true" : "false") +
                                  ") does not match the problem's adjoint option (" +
                                  (GetOptions().adjoint ? "true" : "false") + ").");
        if (extra_reader)
          success &= extra_reader(file.Id());
        OpenSnInvalidArgumentIf(not success,
                                GetName() + ": Failed to read restart file \"" + fname.string() +
                                  "\". A dataset or attribute could not be read.");
        SetTime(time);
        SetTimeStep(dt);
        SetTheta(theta);
      });
    ReadProblemRestartData(file.Id(), allow_transient_initialization_from_steady, false);
  }
  else
  {
    const int writer_mpi_size = header.writer_mpi_size;
    const unsigned int file_num_moments = header.num_moments;
    const unsigned int file_num_groups = header.num_groups;
    const unsigned int file_num_precursors = header.num_precursors;
    OpenSnInvalidArgumentIf(writer_mpi_size <= 0,
                            GetName() + ": Restart file \"" + RankRestartPath(fname, 0).string() +
                              "\" has no valid attribute \"mpi_size\".");
    OpenSnInvalidArgumentIf(
      file_num_moments != GetNumMoments() or file_num_groups != GetNumGroups(),
      GetName() + ": Restart file \"" + RankRestartPath(fname, 0).string() + "\" has " +
        std::to_string(file_num_moments) + " moments and " + std::to_string(file_num_groups) +
        " groups, but the problem has " + std::to_string(GetNumMoments()) + " moments and " +
        std::to_string(GetNumGroups()) + " groups.");
    OpenSnInvalidArgumentIf(
      file_num_precursors != GetNumPrecursors() and not allow_transient_initialization_from_steady,
      GetName() + ": Restart file \"" + RankRestartPath(fname, 0).string() + "\" has " +
        std::to_string(file_num_precursors) + " precursors, but the problem has " +
        std::to_string(GetNumPrecursors()) + ".");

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
          OpenSnInvalidArgumentIf(writer_file.Id() < 0,
                                  GetName() + ": Failed to open restart file \"" +
                                    writer_path.string() + "\".");
          for (size_t i = 0; i < time_attribute_names.size(); ++i)
          {
            const auto* attribute = time_attribute_names[i];
            const bool header_has = header.has_time_attributes[i];
            double actual = 0.0;
            OpenSnInvalidArgumentIf(
              header_has != (H5Aexists(writer_file.Id(), attribute) > 0) or
                (header_has and (not H5ReadAttribute(writer_file.Id(), attribute, actual) or
                                 actual != header.time_attributes[i])),
              GetName() + ": Restart file \"" + writer_path.string() + "\" has \"" + attribute +
                "\" metadata that differs from rank zero's restart file.");
          }
          // Steady-state and k-eigenvalue restarts all have the same time, so the run ID and the
          // generation tell their files apart.
          std::uint64_t run_id = 0;
          std::uint64_t generation = 0;
          const bool has_run_id = H5Aexists(writer_file.Id(), "restart_run_id") > 0;
          const bool has_identity = H5Aexists(writer_file.Id(), "restart_generation") > 0;
          OpenSnInvalidArgumentIf(
            has_run_id != has_identity or header.has_identity != has_identity or
              (has_identity and
               (not H5ReadAttribute<std::uint64_t>(writer_file.Id(), "restart_run_id", run_id) or
                not H5ReadAttribute<std::uint64_t>(
                  writer_file.Id(), "restart_generation", generation) or
                (run_id & restart_run_id_mask) != header.run_id or
                generation != header.generation)),
            GetName() + ": Restart file \"" + writer_path.string() +
              "\" is from a different restart than rank zero's restart file.");
          if (writer_rank == opensn::mpi_comm.rank())
          {
            RestartMeshData local_data;
            OpenSnInvalidArgumentIf(not ReadRestartMeshData(writer_file.Id(), local_data),
                                    GetName() +
                                      ": Failed to read the mesh data in restart file \"" +
                                      writer_path.string() + "\".");
            same_partition = same_partition and SameLocalPartition(*this, local_data);
          }
        }
      });
    // The failure of the checks is carried in the reduction that decides the partition.
    int local_flags[2] = {validation_error ? 1 : 0, same_partition ? 0 : 1};
    int global_flags[2] = {0, 0};
    opensn::mpi_comm.all_reduce(local_flags, 2, global_flags, mpi::op::max<int>());
    if (global_flags[0] != 0)
      ThrowLocalErrorOnEveryRank<std::invalid_argument>(validation_error);
    same_partition = global_flags[1] == 0;

    // Every rank wrote the solver's restart data, such as k, to its own file. A rank beyond the
    // writers reads rank zero's.
    const H5FileHandle local_writer_file(
      H5Fopen(local_writer_path.c_str(), H5F_ACC_RDONLY, H5P_DEFAULT));

    RunWithCollectiveErrors<std::invalid_argument>(
      [&]()
      {
        success &= ReadCellwiseDataset(fname,
                                       writer_mpi_size,
                                       same_partition,
                                       "phi_old",
                                       *this,
                                       phi_old_local_.Data(),
                                       CellwiseField::PHI);
        if (header.has_phi_new)
          success &= ReadCellwiseDataset(fname,
                                         writer_mpi_size,
                                         same_partition,
                                         "phi_new",
                                         *this,
                                         phi_new_local_.Data(),
                                         CellwiseField::PHI);
        else
          phi_new_local_.Assign(phi_old_local_.Data());

        if (header.has_precursors_new)
          success &= ReadCellwiseDataset(fname,
                                         writer_mpi_size,
                                         same_partition,
                                         "precursors_new",
                                         *this,
                                         precursor_new_local_,
                                         CellwiseField::PRECURSOR);

        const double time = header.has_time_attributes[0] ? header.time_attributes[0] : GetTime();
        const double dt = header.has_time_attributes[1] ? header.time_attributes[1] : GetTimeStep();
        const double theta = header.has_time_attributes[2] ? header.time_attributes[2] : GetTheta();
        const bool adjoint = header.has_adjoint ? header.adjoint : GetOptions().adjoint;
        OpenSnInvalidArgumentIf(adjoint != GetOptions().adjoint,
                                GetName() + ": The restart adjoint mode (" +
                                  (adjoint ? "true" : "false") +
                                  ") does not match the problem's adjoint option (" +
                                  (GetOptions().adjoint ? "true" : "false") + ").");
        OpenSnInvalidArgumentIf(local_writer_file.Id() < 0,
                                GetName() + ": Failed to open restart file \"" +
                                  local_writer_path.string() + "\".");
        if (extra_reader)
          success &= extra_reader(local_writer_file.Id());
        OpenSnInvalidArgumentIf(not success,
                                GetName() + ": Failed to read restart data from \"" +
                                  fname.string() + "\". A dataset or attribute could not be read.");
        SetTime(time);
        SetTimeStep(dt);
        SetTheta(theta);
      });

    ReadProblemRestartData(
      local_writer_file.Id(), allow_transient_initialization_from_steady, not same_partition);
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
  OpenSnInvalidArgumentIf(fname.empty(),
                          GetName() + ": The restart write path is empty. Set write_restart_path.");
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
      success &= H5CreateAttribute<unsigned int>(file.Id(), "num_precursors", GetNumPrecursors());
      success &= H5CreateAttribute<double>(file.Id(), "time", GetTime());
      success &= H5CreateAttribute<double>(file.Id(), "dt", GetTimeStep());
      success &= H5CreateAttribute<double>(file.Id(), "theta", GetTheta());
      success &= H5CreateAttribute<bool>(file.Id(), "adjoint", GetOptions().adjoint);
      success &= WriteRestartMeshData(file.Id(), *this);
      success &= WriteCellwiseDataset(
        file.Id(), "phi_old", *this, phi_old_local_.Data(), CellwiseField::PHI);
      success &= WriteCellwiseDataset(
        file.Id(), "phi_new", *this, phi_new_local_.Data(), CellwiseField::PHI);

      const auto& precursors_new_local = GetPrecursorsNewLocal();
      if (not precursors_new_local.empty())
        success &= WriteCellwiseDataset(
          file.Id(), "precursors_new", *this, precursors_new_local, CellwiseField::PRECURSOR);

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
