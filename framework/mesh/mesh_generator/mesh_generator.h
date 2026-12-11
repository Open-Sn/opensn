// SPDX-FileCopyrightText: 2024 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#pragma once

#include "framework/parameters/input_parameters.h"
#include "framework/mesh/unpartitioned_mesh/unpartitioned_mesh.h"
#include "mpicpp-lite/mpicpp-lite.h"
#include <optional>
#include <string>

namespace mpi = mpicpp_lite;

namespace opensn
{
class GraphPartitioner;
class Mesh;

/**
 * Mesh generation can be very complicated in parallel. Some mesh formats
 * do not store connectivity information and therefore we have to establish
 * connectivity after the file is read. Most mesh formats are also not
 * partitioned for multiple processors when read/generated. The design of these
 * types of objects need to consider the previous generation of how we did this.
 * We had the concept of a VolumeMesher, which essentially took an
 * `UnpartitionedMesh` and converted it into a partitioned mesh (i.e. the
 * required `Mesh` object). Up to now we've really only had two
 * variants. The `VolumeMesherPredefinedUnpartitioned` and the
 * `VolumeMesherExtruder`. Both of which operated on an `UnpartitionedMesh`
 * object. With this new design we want to unify these concepts to make them
 * more extendable and therefore we split a `MeshGenerator`'s execution into a
 * phase that generates an unpartitioned mesh and a phase that then converts
 * this mesh into real mesh (with both steps customizable). The phase that
 * creates the real mesh can be hooked up to a partitioner that can also be
 * designed to be pluggable.
 */
class MeshGenerator
{
public:
  /**
   * Builds the mesh and partitions it over the ranks. Collective.
   *
   * Every rank builds the mesh, and rank 0 partitions it. When the partitioning fails on rank 0,
   * every rank throws std::runtime_error with its message.
   */
  virtual std::shared_ptr<Mesh> Execute();

  explicit MeshGenerator(const InputParameters& params);
  virtual ~MeshGenerator() = default;

  /**
   * Virtual method to generate the unpartitioned mesh for the next step.
   *
   * Default behavior here is to return the input umesh unaltered.
   */
  virtual std::shared_ptr<UnpartitionedMesh>
  GenerateUnpartitionedMesh(std::shared_ptr<UnpartitionedMesh> input_umesh);

protected:
  /**
   * Builds a cell-graph and executes the partitioner that assigns cell partition ids based on the
   * supplied number of partitions.
   */
  std::vector<int> PartitionMesh(const UnpartitionedMesh& input_umesh, int num_partitions) const;

  /// Executes the partitioner and configures the mesh as a real mesh.
  std::shared_ptr<Mesh> SetupMesh(const std::shared_ptr<UnpartitionedMesh>& input_umesh,
                                  const std::vector<int>& cell_pids) const;

  /// Determines if a cells needs to be included as a ghost or as a local cell.
  bool CellHasLocalScope(int location_id,
                         const UnpartitionedMesh::LightWeightCell& lwcell,
                         uint64_t cell_global_id,
                         const std::vector<std::set<uint64_t>>& vertex_subscriptions,
                         const std::vector<int>& cell_partition_ids) const;

  const bool replicated_;
  std::vector<std::shared_ptr<MeshGenerator>> inputs_;
  std::shared_ptr<GraphPartitioner> partitioner_ = nullptr;

public:
  static InputParameters GetInputParameters();
  static std::shared_ptr<MeshGenerator> Create(const ParameterBlock& params);

protected:
  /// Converts a light-weight cell to a real cell.
  static std::unique_ptr<Cell> SetupCell(const UnpartitionedMesh::LightWeightCell& raw_cell,
                                         uint64_t global_id,
                                         int partition_id);

  /**
   * Computes and logs the mesh statistics. `local_error` is this rank's failure while setting up
   * its part of the mesh, for example in Mesh::ComputeGeometricInfo, which makes no MPI calls. It
   * is carried in the first reduction of the statistics, and every rank then throws the error of
   * the lowest failing rank, so no rank is left waiting. `grid` may be null on a failing rank.
   * Collective.
   */
  static void ComputeAndPrintStats(const std::shared_ptr<Mesh>& grid,
                                   const std::optional<std::string>& local_error = std::nullopt);

  /// Broadcasts PIDs to other locations.
  static void
  BroadcastPIDs(std::vector<int>& cell_pids, int root, const mpi::Communicator& communicator);
};

} // namespace opensn
