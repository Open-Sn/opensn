// SPDX-FileCopyrightText: 2024 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#pragma once

#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep/sweep.h"
#include "framework/mesh/logical_volume/logical_volume.h"
#include "framework/data_types/vector3.h"
#include "framework/graphs/feedback_arc_set.h"
#include <cstdint>
#include <memory>
#include <span>
#include <vector>

namespace opensn
{

struct SPDSFaceNeighborInfo
{
  bool has_neighbor = false;
  bool neighbor_local = false;
  bool owns_face = true;
  std::uint32_t neighbor_local_id = 0;
  int neighbor_partition_id = -1;
  unsigned int neighbor_adj_face = 0;
};

using SPDSFaceNeighborInfoVec = std::vector<std::vector<SPDSFaceNeighborInfo>>;

SPDSFaceNeighborInfoVec BuildSPDSFaceNeighborInfo(const Mesh& grid);

/**
 * The orientation of every face of every local cell with respect to a sweep direction. Every
 * direction of an unstructured mesh has its own orientations, so they are stored flat: the faces
 * of cell c are entries offsets[c] to offsets[c + 1] - 1, in the order of the cell's faces.
 */
class CellFaceOrientations
{
public:
  CellFaceOrientations() = default;

  /// Sizes the storage for the faces of every local cell of the grid and sets them to value.
  CellFaceOrientations(const Mesh& grid, FaceOrientation value);

  /// Returns the orientations of the faces of the cell with the given local id.
  std::span<const FaceOrientation> operator[](std::size_t cell_local_id) const
  {
    return {orientations_.data() + offsets_[cell_local_id],
            offsets_[cell_local_id + 1] - offsets_[cell_local_id]};
  }

  /// Returns the orientations of the faces of the cell with the given local id.
  std::span<FaceOrientation> operator[](std::size_t cell_local_id)
  {
    return {orientations_.data() + offsets_[cell_local_id],
            offsets_[cell_local_id + 1] - offsets_[cell_local_id]};
  }

  /**
   * Return the orientations of all local cell faces.
   *
   * The faces of a cell start at the sum of the face counts of cells with lower local IDs.
   * A caller with this offset can access the faces without looking it up again.
   *
   * \return Read-only view of the flat orientation array.
   */
  std::span<const FaceOrientation> GetAll() const noexcept { return orientations_; }

  /// Prefix offsets into the flat face array, by local cell ID.
  const std::vector<std::uint32_t>& GetOffsets() const noexcept { return offsets_; }

  /// Returns the number of cells.
  std::size_t size() const { return offsets_.empty() ? 0 : offsets_.size() - 1; }

private:
  std::vector<std::uint32_t> offsets_;
  std::vector<FaceOrientation> orientations_;
};

class SPDS
{
public:
  /**
   * Constructs an sweep-plane data strcture (SPDS) with the given direction and grid.
   *
   * \param omega The angular direction vector.
   * \param grid Reference to the grid.
   */
  SPDS(const Vector3& omega, const std::shared_ptr<Mesh>& grid) : omega_(omega), grid_(grid) {}

  /// Return a reference to the Mesh object.
  std::shared_ptr<Mesh> GetGrid() const { return grid_; }

  /// Return a reference to the direction vector.
  const Vector3& GetOmega() const { return omega_; }

  /**
   * Return a reference to the Sweep-Plane Local Subgrid (SPLS) associated with this SPDS. A SPLS
   * (“spills”) is a contiguous collection of cells that is the lowest level in the SPDS hierarchy.
   * The intent is that the locations responsible for executing sweeps on this collection of cells
   * can readily read to and write from a common data structure. A SPLS contains one or more entire
   * cellsets — it cannot split a cellset.
   */
  const auto& GetLocalSubgrid() const { return spls_; }

  /// Return a reference to the levelized SPLS.
  const std::vector<std::vector<std::uint32_t>>& GetLevelizedLocalSubgrid() const
  {
    return levelized_spls_;
  }

  /// Returns the location dependencies for this SPDS.
  const std::vector<int>& GetLocationDependencies() const { return location_dependencies_; }

  /// Returns the location successors for this SPDS.
  const std::vector<int>& GetLocationSuccessors() const { return location_successors_; }

  /// Returns the delayed location dependencies for this SPDS.
  const std::vector<int>& GetDelayedLocationDependencies() const
  {
    return delayed_location_dependencies_;
  }

  /// Returns the delayed location successors for this SPDS.
  const std::vector<int>& GetDelayedLocationSuccessors() const
  {
    return delayed_location_successors_;
  }

  /// Returns the feedback arc set (FAS) for the local cell sweep graph.
  const std::vector<std::pair<std::uint32_t, std::uint32_t>>& GetLocalSweepFAS() const
  {
    return local_sweep_fas_;
  }

  /// Return the cell face orientations for this SPDS.
  const CellFaceOrientations& GetCellFaceOrientations() const { return cell_face_orientations_; }

  /// Maps location J to a predecessor location.
  int MapLocJToPrelocI(int locJ) const;

  /// Maps location J to a dependent location.
  int MapLocJToDeplocI(int locJ) const;

  virtual ~SPDS() = default;

protected:
  /**
   * Populates cell relationships and face orientations.
   *
   * \param omega The angular direction vector.
   * \param face_info Per-cell, per-face neighbor ownership and locality information, indexed as
   * returned by BuildSPDSFaceNeighborInfo().
   * \param location_dependencies Location dependencies.
   * \param location_successors Location successors.
   * \param cell_successors Cell successors, or an empty span to omit weighted local edges.
   */
  void PopulateCellRelationships(
    const Vector3& omega,
    const SPDSFaceNeighborInfoVec& face_info,
    std::vector<int>& location_dependencies,
    std::vector<int>& location_successors,
    std::span<std::vector<std::pair<std::uint32_t, double>>> cell_successors);

protected:
  /// Angular direction vector.
  Vector3 omega_;
  /// Reference to the grid.
  const std::shared_ptr<Mesh> grid_;
  /// Sweep-plane local subgrid associated with this SPDS.
  std::vector<std::uint32_t> spls_;
  /// Levelized sweep-plane local subgrid associated with this SPDS.
  std::vector<std::vector<std::uint32_t>> levelized_spls_;
  /// Location dependencies.
  std::vector<int> location_dependencies_;
  /// Location successors.
  std::vector<int> location_successors_;
  /// Delayed location dependencies.
  std::vector<int> delayed_location_dependencies_;
  /// Delayed location successors.
  std::vector<int> delayed_location_successors_;
  /// Vector of edges representing the FAS used to break cycles in the local cell sweep graph.
  std::vector<std::pair<std::uint32_t, std::uint32_t>> local_sweep_fas_;
  /// Cell face orientations for the cells in the local cell graph.
  CellFaceOrientations cell_face_orientations_;
};

} // namespace opensn
