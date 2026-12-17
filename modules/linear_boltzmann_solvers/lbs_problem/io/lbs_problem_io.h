// SPDX-FileCopyrightText: 2024 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#pragma once

#include "hdf5.h"
#include <cstddef>
#include <cstdint>
#include <string>
#include <optional>
#include <vector>
#include <functional>
#include <span>
#include <filesystem>

namespace opensn
{

class Cell;
class LBSProblem;
class Mesh;
class SpatialDiscretization;

enum class FluxSolutionRole : unsigned int
{
  UNSPECIFIED = 0,
  FORWARD = 1,
  ADJOINT = 2
};

enum class AdjointFluxOrientation : unsigned int
{
  UNSPECIFIED = 0,
  SOLVER = 1,
  PHYSICAL = 2
};

class LBSSolverIO
{
public:
  static bool ReadRestartData(LBSProblem& lbs_problem,
                              const std::function<bool(hid_t)>& extra_reader = {},
                              const std::filesystem::path& read_path = {},
                              bool allow_transient_initialization_from_steady = false);

  static bool WriteRestartData(LBSProblem& lbs_problem,
                               const std::function<bool(hid_t)>& extra_writer = {});

  /**
   * Write a flux moments vector to a file.
   *
   * \param lbs_problem LBS problem
   * \param file_base File name base
   * \param opt_src Optional source vector to write instead of the problem-owned flux moments.
   * \param role Solution role. For problem-owned data, unspecified is inferred from the problem.
   * \param orientation Adjoint orientation. For problem-owned data, unspecified is inferred.
   */
  static void WriteFluxMoments(
    LBSProblem& lbs_problem,
    const std::string& file_base,
    std::optional<const std::reference_wrapper<std::vector<double>>> opt_src = std::nullopt,
    FluxSolutionRole role = FluxSolutionRole::UNSPECIFIED,
    AdjointFluxOrientation orientation = AdjointFluxOrientation::UNSPECIFIED);

  /**
   * Read a flux moments vector from a file.
   *
   * \param lbs_problem LBS problem
   * \param file_base File name base
   * \param single_file Read the single file `<file_base>.h5` instead of the per-rank file
   * `<file_base><rank>.h5`. Serial runs only: throws std::invalid_argument on every rank of a
   * multi-rank run, before any file is opened.
   * \param opt_dest Optional destination vector to populate instead of the problem-owned flux
   * moments.
   * \param expected_role Required solution role, or unspecified to accept any role.
   * \param expected_orientation Required orientation of a file that records the adjoint role, or
   * unspecified to accept any. Files of other roles, and files without provenance, pass.
   *
   * The file must have been written with the same rank count and partition. Collective: a file
   * that cannot be read or does not match the problem raises an error on every rank, and the
   * destination is left unchanged. Without opt_dest the file is read twice, to check it and then to
   * store it; a file that changes or cannot be read between the two reads raises an error on its
   * rank only and leaves the flux moments partly loaded. Returns the adjoint orientation recorded
   * in this rank's file,
   * unspecified for a forward file or a file without provenance.
   */
  static AdjointFluxOrientation ReadFluxMoments(
    LBSProblem& lbs_problem,
    const std::string& file_base,
    bool single_file,
    std::optional<std::reference_wrapper<std::vector<double>>> opt_dest = std::nullopt,
    FluxSolutionRole expected_role = FluxSolutionRole::UNSPECIFIED,
    AdjointFluxOrientation expected_orientation = AdjointFluxOrientation::UNSPECIFIED);

  /**
   * Writes the "mesh" group of a flux-moment, angular-flux, or cellwise restart file: the
   * datasets cell_ids and num_cell_nodes, with the global ID and node count of each local cell in
   * local cell order, and nodes_x, nodes_y, and nodes_z, with the coordinates of the nodes of
   * those cells in cell node order. The datasets are written through buffers of bounded size, so
   * no copy of the mesh is made. The caller writes the attributes of its own format. Returns false
   * if HDF5 fails. Throws std::logic_error if the discretization gives a cell a different number
   * of node locations than nodes.
   */
  static bool
  WriteFileMesh(hid_t file, const Mesh& grid, const SpatialDiscretization& discretization);

  /// Receives a cell of a file and, for each of its file nodes, the matching local cell node.
  using FileMeshCellVisitor = std::function<void(const Cell&, std::span<const std::size_t>)>;

  /**
   * Reads and validates the "mesh" group of a flux-moment or angular-flux file one cell at a
   * time, and calls `visit` with each file cell, in file order. Every file cell must be a distinct
   * local cell whose nodes match the file node locations one to one, and the dataset sizes must
   * match the metadata. The sizes are checked before the first cell, the cells as they are read.
   * Throws std::logic_error on the calling rank only, possibly after `visit` has been called for
   * the cells before the one that is rejected.
   */
  static void ForEachFileMeshCell(hid_t file,
                                  const std::string& file_name,
                                  const Mesh& grid,
                                  const SpatialDiscretization& discretization,
                                  const FileMeshCellVisitor& visit);
};

} // namespace opensn
