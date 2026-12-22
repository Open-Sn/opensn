#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/acceleration/cmfd_coarse_mesh.h"
#include "framework/mesh/logical_volume/logical_volume.h"
#include "framework/mesh/mesh/mesh.h"
#include "framework/mpi/mpi_utils.h"
#include "framework/runtime.h"
#include "test/unit/common/mesh_builders.h"
#include "framework/materials/multi_group_xs/multi_group_xs.h"
#include "framework/math/quadratures/angular/product_quadrature.h"
#include "framework/parameters/parameter_block.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/acceleration/cmfd_acceleration.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/discrete_ordinates_problem.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/solvers/pi_keigen_solver.h"
#include "framework/utils/error.h"
#include "gtest/gtest.h"
#include <petscmat.h>
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/acceleration/cmfd_vector_tools.h"
#include <algorithm>
#include <array>
#include <cmath>
#include <functional>
#include <limits>
#include <stdexcept>
#include <utility>

using namespace opensn;

namespace
{

class PredicateLogicalVolume : public LogicalVolume
{
public:
  explicit PredicateLogicalVolume(std::function<bool(const Vector3&)> predicate)
    : predicate_(std::move(predicate))
  {
  }

  bool Inside(const Vector3& point) const override { return predicate_(point); }

private:
  std::function<bool(const Vector3&)> predicate_;
};

} // namespace

TEST(CMFDCoarseMesh, ExchangeCountsCheckTheReceivingRankBeforePacking)
{
  // Only rank zero receives data. Each peer fits on its own with two or more ranks.
  constexpr auto limit = static_cast<std::size_t>(std::numeric_limits<int>::max()) / 4;
  const auto per_rank = limit / mpi_comm.size();
  EXPECT_NO_THROW(CMFDCheckExchangeSize({{0, per_rank}}, 4, "test"));
  EXPECT_THROW(CMFDCheckExchangeSize({{0, per_rank + 1}}, 4, "test"), std::logic_error);
  EXPECT_THROW(CMFDCheckExchangeSize({{0, std::numeric_limits<std::size_t>::max()}}, 4, "test"),
               std::logic_error);
}

TEST(CMFDCoarseMesh, GlobalAggregationHasReciprocalFaces)
{
  if (opensn::mpi_comm.size() != 1)
    GTEST_SKIP() << "The 3 by 3 partition exercises a merge next to an unmerged cell in serial";

  const auto grid = BuildSquareMesh(3.0, 3, 0.0);
  const auto mesh = CMFDCoarseMesh::BuildGlobalAggregation(*grid, 4, true);
  ASSERT_GT(mesh.LocalCells().size(), 1U);
  for (const auto& cell : mesh.LocalCells())
    for (const auto& face : cell.faces)
    {
      if (not face.has_neighbor)
        continue;
      const auto& neighbor = mesh.LocalCellFromGlobalID(face.neighbor_id);
      const auto matches =
        std::count_if(neighbor.faces.begin(),
                      neighbor.faces.end(),
                      [&](const auto& opposite)
                      {
                        return opposite.has_neighbor and opposite.neighbor_id == cell.global_id and
                               (face.normal + opposite.normal).Norm() < 1.e-13 and
                               (face.centroid - opposite.centroid).Norm() < 1.e-13 and
                               std::abs(face.area - opposite.area) < 1.e-13;
                      });
      EXPECT_EQ(matches, 1);
    }
}

TEST(CMFDCoarseMesh, IdentityPreservesLocalCellGeometry)
{
  const unsigned int num_fine_cells =
    opensn::mpi_comm.size() > 2 ? static_cast<unsigned int>(opensn::mpi_comm.size()) : 2;
  auto grid = BuildLineMesh(static_cast<double>(num_fine_cells), num_fine_cells, 0.0);
  const auto coarse_mesh = CMFDCoarseMesh::BuildIdentity(*grid);

  ASSERT_EQ(coarse_mesh.NumLocalCells(), grid->GetLocalCellCount());
  ASSERT_EQ(coarse_mesh.LocalFineCellMemberships().size(), grid->GetLocalCellCount());

  for (const auto& fine_cell : grid->GetLocalCells())
  {
    ASSERT_TRUE(coarse_mesh.HasCoarseCell(fine_cell->global_id));
    EXPECT_EQ(coarse_mesh.MapFineCell(fine_cell->global_id), fine_cell->global_id);

    const auto& coarse_cell = coarse_mesh.LocalCell(fine_cell->local_id);
    EXPECT_EQ(coarse_cell.global_id, fine_cell->global_id);
    EXPECT_EQ(coarse_cell.local_id, fine_cell->local_id);
    EXPECT_EQ(coarse_cell.partition_id, fine_cell->partition_id);
    EXPECT_EQ(coarse_cell.block_id, fine_cell->block_id);
    EXPECT_DOUBLE_EQ(coarse_cell.volume, fine_cell->volume);
    EXPECT_EQ(coarse_cell.fine_cell_ids, std::vector<uint64_t>({fine_cell->global_id}));
    ASSERT_EQ(coarse_cell.faces.size(), fine_cell->faces.size());

    for (size_t f = 0; f < fine_cell->faces.size(); ++f)
    {
      const auto& coarse_face = coarse_cell.faces[f];
      const auto& fine_face = fine_cell->faces[f];
      EXPECT_EQ(coarse_face.has_neighbor, fine_face.has_neighbor);
      EXPECT_EQ(coarse_face.neighbor_id, fine_face.neighbor_id);
      EXPECT_DOUBLE_EQ(coarse_face.area, fine_face.area);
    }
  }

  for (const auto& membership : coarse_mesh.LocalFineCellMemberships())
  {
    const auto& fine_cell = grid->GetGlobalCell(membership.fine_cell_id);
    EXPECT_EQ(fine_cell.partition_id, opensn::mpi_comm.rank());
    EXPECT_EQ(membership.coarse_cell_id, fine_cell.global_id);
    EXPECT_EQ(membership.coarse_cell_partition_id, fine_cell.partition_id);
  }
}

TEST(CMFDCoarseMesh, LocalAggregationBuildsConnectedCoarseCells)
{
  const std::size_t target_fine_cells_per_coarse_cell = 2;
  const unsigned int num_fine_cells =
    opensn::mpi_comm.size() > 2 ? 2 * static_cast<unsigned int>(opensn::mpi_comm.size()) : 4;
  auto grid = BuildLineMesh(static_cast<double>(num_fine_cells), num_fine_cells, 0.0);
  const auto coarse_mesh =
    CMFDCoarseMesh::BuildLocalAggregation(*grid, target_fine_cells_per_coarse_cell);

  const std::size_t expected_local_cells =
    (grid->GetLocalCellCount() + target_fine_cells_per_coarse_cell - 1) /
    target_fine_cells_per_coarse_cell;
  std::size_t expected_global_cells = 0;
  opensn::mpi_comm.all_reduce(
    expected_local_cells, expected_global_cells, mpi::op::sum<std::size_t>());

  ASSERT_EQ(coarse_mesh.NumGlobalCells(), expected_global_cells);
  ASSERT_EQ(coarse_mesh.NumLocalCells(), expected_local_cells);
  ASSERT_EQ(coarse_mesh.LocalFineCellMemberships().size(), grid->GetLocalCellCount());

  if (opensn::mpi_comm.size() > 1)
  {
    for (const auto& coarse_cell : coarse_mesh.LocalCells())
    {
      double expected_volume = 0.0;
      for (const auto fine_cell_id : coarse_cell.fine_cell_ids)
      {
        EXPECT_EQ(coarse_mesh.MapFineCell(fine_cell_id), coarse_cell.global_id);
        expected_volume += grid->GetGlobalCell(fine_cell_id).volume;
      }
      EXPECT_DOUBLE_EQ(coarse_cell.volume, expected_volume);
      EXPECT_FALSE(coarse_cell.faces.empty());
    }
    for (const auto& membership : coarse_mesh.LocalFineCellMemberships())
    {
      const auto& fine_cell = grid->GetGlobalCell(membership.fine_cell_id);
      EXPECT_EQ(fine_cell.partition_id, opensn::mpi_comm.rank());
      EXPECT_EQ(coarse_mesh.MapFineCell(fine_cell.global_id), membership.coarse_cell_id);
      EXPECT_EQ(membership.coarse_cell_partition_id, opensn::mpi_comm.rank());
    }
    return;
  }

  ASSERT_EQ(coarse_mesh.NumLocalCells(), 2);
  const auto& first = coarse_mesh.LocalCell(0);
  const auto& second = coarse_mesh.LocalCell(1);

  EXPECT_EQ(first.fine_cell_ids, std::vector<uint64_t>({0, 1}));
  EXPECT_EQ(second.fine_cell_ids, std::vector<uint64_t>({2, 3}));
  EXPECT_EQ(coarse_mesh.MapFineCell(0), first.global_id);
  EXPECT_EQ(coarse_mesh.MapFineCell(1), first.global_id);
  EXPECT_EQ(coarse_mesh.MapFineCell(2), second.global_id);
  EXPECT_EQ(coarse_mesh.MapFineCell(3), second.global_id);

  EXPECT_DOUBLE_EQ(first.volume, grid->GetGlobalCell(0).volume + grid->GetGlobalCell(1).volume);
  EXPECT_DOUBLE_EQ(second.volume, grid->GetGlobalCell(2).volume + grid->GetGlobalCell(3).volume);

  ASSERT_EQ(first.faces.size(), 2);
  ASSERT_EQ(second.faces.size(), 2);

  bool first_has_boundary = false;
  bool first_has_second = false;
  for (const auto& face : first.faces)
  {
    first_has_boundary = first_has_boundary or not face.has_neighbor;
    first_has_second =
      first_has_second or (face.has_neighbor and face.neighbor_id == second.global_id);
  }

  bool second_has_boundary = false;
  bool second_has_first = false;
  for (const auto& face : second.faces)
  {
    second_has_boundary = second_has_boundary or not face.has_neighbor;
    second_has_first =
      second_has_first or (face.has_neighbor and face.neighbor_id == first.global_id);
  }

  EXPECT_TRUE(first_has_boundary);
  EXPECT_TRUE(first_has_second);
  EXPECT_TRUE(second_has_boundary);
  EXPECT_TRUE(second_has_first);
}

TEST(CMFDCoarseMesh, LocalAggregationMergesFineFacesOnSameCoarseInterface)
{
  const std::size_t target_fine_cells_per_coarse_cell = 2;
  const unsigned int num_cells_per_dimension = opensn::mpi_comm.size() > 1 ? 4 : 2;
  auto grid =
    BuildSquareMesh(static_cast<double>(num_cells_per_dimension), num_cells_per_dimension, 0.0);
  const auto coarse_mesh =
    CMFDCoarseMesh::BuildLocalAggregation(*grid, target_fine_cells_per_coarse_cell);

  const std::size_t expected_local_cells =
    (grid->GetLocalCellCount() + target_fine_cells_per_coarse_cell - 1) /
    target_fine_cells_per_coarse_cell;
  std::size_t expected_global_cells = 0;
  opensn::mpi_comm.all_reduce(
    expected_local_cells, expected_global_cells, mpi::op::sum<std::size_t>());

  ASSERT_EQ(coarse_mesh.NumGlobalCells(), expected_global_cells);
  ASSERT_EQ(coarse_mesh.NumLocalCells(), expected_local_cells);

  bool found_merged_face = false;
  for (const auto& coarse_cell : coarse_mesh.LocalCells())
  {
    for (const auto& coarse_face : coarse_cell.faces)
    {
      if (coarse_face.fine_faces.size() < 2)
        continue;

      double expected_area = 0.0;
      for (const auto& fine_face : coarse_face.fine_faces)
        expected_area += grid->GetGlobalCell(fine_face.cell_id).faces[fine_face.face_index].area;

      EXPECT_DOUBLE_EQ(coarse_face.area, expected_area);
      found_merged_face = true;
    }
  }

  int global_found_merged_face = 0;
  opensn::mpi_comm.all_reduce(
    found_merged_face ? 1 : 0, global_found_merged_face, mpi::op::max<int>());
  EXPECT_TRUE(global_found_merged_face != 0);
}

TEST(CMFDCoarseMesh, MixedMaterialLocalAggregationCrossesBlockBoundaries)
{
  const auto num_fine_cells = 4U * static_cast<unsigned int>(opensn::mpi_comm.size());
  auto grid = BuildLineMesh(static_cast<double>(num_fine_cells), num_fine_cells, 0.0);
  for (auto& cell : grid->GetLocalCells())
    cell->block_id = static_cast<unsigned int>(cell->global_id % 2);
  for (const auto ghost_id : grid->GetGhostGlobalIDs())
  {
    auto& cell = grid->GetGlobalCell(ghost_id);
    cell.block_id = static_cast<unsigned int>(cell.global_id % 2);
  }

  const auto material_pure = CMFDCoarseMesh::BuildLocalAggregation(*grid, 4, false);
  const auto mixed = CMFDCoarseMesh::BuildLocalAggregation(*grid, 4, true);

  EXPECT_EQ(material_pure.NumLocalCells(), 4);
  ASSERT_EQ(mixed.NumLocalCells(), 1);
  EXPECT_EQ(mixed.LocalCell(0).fine_cell_ids.size(), 4);
  EXPECT_EQ(mixed.LocalFineCellMemberships().size(), 4);
}

TEST(CMFDCoarseMesh, GlobalAggregationBuildsConnectedCoarseCells)
{
  const std::size_t target_fine_cells_per_coarse_cell = 2;
  const unsigned int num_fine_cells =
    opensn::mpi_comm.size() > 2 ? 2 * static_cast<unsigned int>(opensn::mpi_comm.size()) : 4;
  auto grid = BuildLineMesh(static_cast<double>(num_fine_cells), num_fine_cells, 0.0);
  const auto coarse_mesh =
    CMFDCoarseMesh::BuildGlobalAggregation(*grid, target_fine_cells_per_coarse_cell);

  const std::size_t expected_global_cells =
    (grid->GetGlobalNumberOfCells() + target_fine_cells_per_coarse_cell - 1) /
    target_fine_cells_per_coarse_cell;
  ASSERT_EQ(coarse_mesh.NumGlobalCells(), expected_global_cells);
  ASSERT_EQ(coarse_mesh.LocalFineCellMemberships().size(), grid->GetLocalCellCount());

  for (const auto& membership : coarse_mesh.LocalFineCellMemberships())
  {
    const auto& fine_cell = grid->GetGlobalCell(membership.fine_cell_id);
    EXPECT_EQ(fine_cell.partition_id, opensn::mpi_comm.rank());
    EXPECT_TRUE(coarse_mesh.HasCoarseCell(fine_cell.global_id));
    EXPECT_EQ(coarse_mesh.MapFineCell(fine_cell.global_id), membership.coarse_cell_id);
  }

  std::size_t local_owned_fine_cells = 0;
  for (const auto& coarse_cell : coarse_mesh.LocalCells())
  {
    EXPECT_EQ(coarse_cell.partition_id, opensn::mpi_comm.rank());
    EXPECT_LE(coarse_cell.fine_cell_ids.size(), target_fine_cells_per_coarse_cell);
    EXPECT_FALSE(coarse_cell.fine_cell_ids.empty());
    EXPECT_GT(coarse_cell.volume, 0.0);
    local_owned_fine_cells += coarse_cell.fine_cell_ids.size();
  }

  std::size_t global_owned_fine_cells = 0;
  opensn::mpi_comm.all_reduce(
    local_owned_fine_cells, global_owned_fine_cells, mpi::op::sum<std::size_t>());
  EXPECT_EQ(global_owned_fine_cells, grid->GetGlobalNumberOfCells());
}

TEST(CMFDCoarseMesh, MixedMaterialGlobalAggregationCanMergeAcrossRanks)
{
  if (opensn::mpi_comm.size() < 2)
    GTEST_SKIP() << "Cross-rank aggregation requires at least two MPI ranks.";

  const auto num_fine_cells = 4U * static_cast<unsigned int>(opensn::mpi_comm.size());
  auto grid = BuildLineMesh(static_cast<double>(num_fine_cells), num_fine_cells, 0.0);
  for (auto& cell : grid->GetLocalCells())
    cell->block_id = static_cast<unsigned int>(cell->global_id % 2);
  for (const auto ghost_id : grid->GetGhostGlobalIDs())
  {
    auto& cell = grid->GetGlobalCell(ghost_id);
    cell.block_id = static_cast<unsigned int>(cell.global_id % 2);
  }

  const auto material_pure = CMFDCoarseMesh::BuildGlobalAggregation(*grid, 8, false);
  const auto mixed = CMFDCoarseMesh::BuildGlobalAggregation(*grid, 8, true);

  EXPECT_EQ(material_pure.NumGlobalCells(), num_fine_cells);
  EXPECT_EQ(mixed.NumGlobalCells(), (static_cast<std::size_t>(opensn::mpi_comm.size()) + 1) / 2);
}

TEST(CMFDCoarseMesh, LogicalVolumeOverlayMergesMaterialsAndIsDistributed)
{
  const auto num_fine_cells = 4U * static_cast<unsigned int>(opensn::mpi_comm.size());
  const auto length = static_cast<double>(num_fine_cells);
  auto grid = BuildLineMesh(length, num_fine_cells, 0.0);

  const auto SetBlock = [&](Cell& cell)
  { cell.block_id = cell.centroid.z < 0.25 * length ? 1U : 0U; };
  for (auto& cell : grid->GetLocalCells())
    SetBlock(*cell);
  for (const auto ghost_id : grid->GetGhostGlobalIDs())
    SetBlock(grid->GetGlobalCell(ghost_id));

  std::vector<std::shared_ptr<LogicalVolume>> regions;
  regions.push_back(std::make_shared<PredicateLogicalVolume>([length](const Vector3& point)
                                                             { return point.z < 0.5 * length; }));
  regions.push_back(std::make_shared<PredicateLogicalVolume>([length](const Vector3& point)
                                                             { return point.z >= 0.5 * length; }));

  const auto coarse_mesh = CMFDCoarseMesh::BuildLogicalVolumeOverlay(*grid, regions);
  ASSERT_EQ(coarse_mesh.NumGlobalCells(), 2);
  // The reductions below are collective, so a rank-local failure must not return early.
  EXPECT_EQ(coarse_mesh.LocalFineCellMemberships().size(), grid->GetLocalCellCount());

  for (const auto& cell : grid->GetLocalCells())
  {
    // MapFineCell throws for a missing cell, which would leave this rank out of the reductions.
    EXPECT_TRUE(coarse_mesh.HasCoarseCell(cell->global_id));
    if (not coarse_mesh.HasCoarseCell(cell->global_id))
      continue;
    const uint64_t expected_coarse_id = cell->centroid.z < 0.5 * length ? 0 : 1;
    EXPECT_EQ(coarse_mesh.MapFineCell(cell->global_id), expected_coarse_id);
  }

  const std::array<double, 2> expected_volumes = {0.5 * length, 0.5 * length};
  for (uint64_t coarse_id = 0; coarse_id < expected_volumes.size(); ++coarse_id)
  {
    const double local_volume = coarse_mesh.HasLocalCoarseCell(coarse_id)
                                  ? coarse_mesh.LocalCellFromGlobalID(coarse_id).volume
                                  : 0.0;
    double global_volume = 0.0;
    opensn::mpi_comm.all_reduce(local_volume, global_volume, mpi::op::sum<double>());
    EXPECT_DOUBLE_EQ(global_volume, expected_volumes[coarse_id]);
  }

  std::size_t local_internal_faces = 0;
  for (const auto& coarse_cell : coarse_mesh.LocalCells())
    local_internal_faces +=
      static_cast<std::size_t>(std::count_if(coarse_cell.faces.begin(),
                                             coarse_cell.faces.end(),
                                             [](const auto& face) { return face.has_neighbor; }));
  std::size_t global_internal_faces = 0;
  opensn::mpi_comm.all_reduce(
    local_internal_faces, global_internal_faces, mpi::op::sum<std::size_t>());
  EXPECT_EQ(global_internal_faces, 2);
}

TEST(CMFDCoarseMesh, LogicalVolumeOverlayRejectsHolesAndOverlaps)
{
  auto grid = BuildLineMesh(4.0, 4, 0.0);
  const auto all = std::make_shared<PredicateLogicalVolume>([](const Vector3&) { return true; });
  const auto left =
    std::make_shared<PredicateLogicalVolume>([](const Vector3& point) { return point.z < 2.0; });

  EXPECT_THROW(CMFDCoarseMesh::BuildLogicalVolumeOverlay(*grid, {all, all}), std::logic_error);
  EXPECT_THROW(CMFDCoarseMesh::BuildLogicalVolumeOverlay(*grid, {left}), std::logic_error);
}

TEST(CMFDCoarseMesh, LogicalVolumeOverlaySplitsDisconnectedRegion)
{
  auto grid = BuildLineMesh(4.0, 4, 0.0);
  const auto ends = std::make_shared<PredicateLogicalVolume>(
    [](const Vector3& point) { return point.z < 1.0 or point.z >= 3.0; });
  const auto middle = std::make_shared<PredicateLogicalVolume>(
    [](const Vector3& point) { return point.z >= 1.0 and point.z < 3.0; });

  const auto coarse_mesh = CMFDCoarseMesh::BuildLogicalVolumeOverlay(*grid, {ends, middle});
  EXPECT_EQ(coarse_mesh.NumGlobalCells(), 3);
  for (const auto& cell : grid->GetLocalCells())
  {
    const auto coarse_id = coarse_mesh.MapFineCell(cell->global_id);
    if (cell->centroid.z < 1.0)
      EXPECT_EQ(coarse_id, 0);
    else if (cell->centroid.z >= 3.0)
      EXPECT_EQ(coarse_id, 1);
    else
      EXPECT_EQ(coarse_id, 2);
  }
}

namespace
{

/**
 * Unit cells with x centroids -8.5, ..., 7.5 and y centroids -3, ..., 3, in three logical-volume
 * regions. Regions A and B are nonconvex and face connected, and both have the centroid (0, 0).
 * Their two A-to-B faces with normal +x, at (0, 1) and (0, -1), form one coarse face with the
 * centroid (0, 0), so the face has no diffusion distance on either side. All other cells form the
 * third region.
 */
std::pair<std::shared_ptr<Mesh>, std::vector<std::shared_ptr<LogicalVolume>>>
BuildTwoCentroidsOnFaceGeometry(double shift = 0.0, double displacement = 0.0)
{
  std::vector<double> x_nodes;
  for (int i = -9; i <= 8; ++i)
    x_nodes.push_back(static_cast<double>(i) + shift + (i == 0 ? displacement : 0.0));
  std::vector<double> y_nodes;
  for (int j = -3; j <= 4; ++j)
    y_nodes.push_back(static_cast<double>(j) - 0.5);
  auto grid = BuildOrthogonalMesh({x_nodes, y_nodes});

  // Cell centroids lie on a grid of spacing 1. A tolerance of 1/4 classifies each cell by its grid
  // index, so moving the interface nodes does not change the regions.
  constexpr double tol = 0.25;
  const auto At = [](const Vector3& point, const double x, const double y)
  { return std::fabs(point.x - x) < tol and std::fabs(point.y - y) < tol; };
  const auto InA = [At, shift](Vector3 point)
  {
    point.x -= shift;
    if (std::fabs(point.y) < tol and point.x > -4.0 and point.x < 4.0)
      return true;
    for (const double x : {-3.5, -0.5, 1.5, 2.5})
      if (At(point, x, 1.0) or At(point, x, -1.0))
        return true;
    return false;
  };
  const auto InB = [At, shift](Vector3 point)
  {
    point.x -= shift;
    if (std::fabs(std::fabs(point.y) - 3.0) < tol and point.x > -9.0 and point.x < 6.0)
      return true;
    if (std::fabs(point.x - 5.5) < tol and std::fabs(point.y) < 2.5)
      return true;
    for (const double y : {-2.0, -1.0, 1.0, 2.0})
      if (At(point, 0.5, y))
        return true;
    return At(point, 4.5, 2.0) or At(point, 4.5, -2.0) or At(point, 6.5, 0.0);
  };
  std::vector<std::shared_ptr<LogicalVolume>> regions;
  regions.push_back(std::make_shared<PredicateLogicalVolume>(InA));
  regions.push_back(std::make_shared<PredicateLogicalVolume>(InB));
  regions.push_back(std::make_shared<PredicateLogicalVolume>(
    [InA, InB](const Vector3& point) { return not InA(point) and not InB(point); }));
  return {grid, regions};
}

} // namespace

TEST(CMFDCoarseMesh, CountsFacesWithBothCentroidsOnFace)
{
  const auto [grid, regions] = BuildTwoCentroidsOnFaceGeometry();
  const auto coarse_mesh = CMFDCoarseMesh::BuildLogicalVolumeOverlay(*grid, regions);
  EXPECT_EQ(coarse_mesh.CountFacesWithBothCentroidsOnFace(), 2);
}

TEST(CMFDCoarseMesh, CountsFacesFarFromOrigin)
{
  // All nodes are exact. At this shift the moment of the 42 unit cells has a spacing
  // of 64 coordinate ulps. Its exact value is 42 ulps past a multiple of 64, so even
  // the nearest representable moment misses by more than half an ulp after division.
  constexpr double shift = 0x1.cp20 + 0x1p-32;
  const auto [grid, regions] = BuildTwoCentroidsOnFaceGeometry(shift);
  const auto translated = CMFDCoarseMesh::BuildLogicalVolumeOverlay(*grid, regions);
  EXPECT_EQ(translated.CountFacesWithBothCentroidsOnFace(), 2);

  // Move the interface by one part in 2^20 of a cell, beyond the rounding error.
  const auto [moved_grid, moved_regions] = BuildTwoCentroidsOnFaceGeometry(shift, 0x1p-20);
  const auto moved = CMFDCoarseMesh::BuildLogicalVolumeOverlay(*moved_grid, moved_regions);
  EXPECT_EQ(moved.FineToCoarseCellMap(), translated.FineToCoarseCellMap());
  EXPECT_EQ(moved.CountFacesWithBothCentroidsOnFace(), 0);
}

TEST(CMFDCoarseMesh, CountsFacesByCentroidLevel)
{
  // One fine cell per aggregate keeps the geometry identical across builders and ranks.
  const auto check =
    [](double shift, double displacement, size_t identity, size_t local, size_t global)
  {
    SCOPED_TRACE(shift);
    SCOPED_TRACE(displacement);
    const auto grid = BuildTwoCentroidsOnFaceGeometry(shift, displacement).first;
    EXPECT_EQ(CMFDCoarseMesh::BuildIdentity(*grid).CountFacesWithBothCentroidsOnFace(), identity);
    EXPECT_EQ(
      CMFDCoarseMesh::BuildLocalAggregation(*grid, 1, true).CountFacesWithBothCentroidsOnFace(),
      local);
    EXPECT_EQ(
      CMFDCoarseMesh::BuildGlobalAggregation(*grid, 1, true).CountFacesWithBothCentroidsOnFace(),
      global);
  };

  constexpr double shift = 0x1.cp20 + 0x1p-32;
  check(shift, 0.0, 0, 0, 0);
  check(shift, 0x1p-20, 0, 0, 0);

  // Each interior face counts twice. Its distance to either centroid is 1/2.
  // Four cell vertices and two face vertices give a combined bound of about
  // (6 + 4 * levels) * u * shift. Choose u * shift = 3/64 and 1/16 so that
  // first only level 2, then both levels 1 and 2, reach the half-cell distance.
  constexpr size_t all = size_t{2} * (16 * 7 + 17 * 6);
  check(0x1.8p48, 0.0, 0, 0, all);
  check(0x1p49, 0.0, 0, all, all);
}

TEST(CMFDCoarseMesh, DistinguishesTranslatedAndDisplacedFaces)
{
  // This translation is exact at every node, but can be lost when summing first moments.
  const auto [grid, regions] = BuildTwoCentroidsOnFaceGeometry(0x1p-48);
  const auto translated = CMFDCoarseMesh::BuildLogicalVolumeOverlay(*grid, regions);
  EXPECT_EQ(translated.CountFacesWithBothCentroidsOnFace(), 2);

  // Moving only the interface leaves the coarse centroids at zero to first order.
  const auto [moved_grid, moved_regions] = BuildTwoCentroidsOnFaceGeometry(0.0, 0x1p-36);
  const auto displaced = CMFDCoarseMesh::BuildLogicalVolumeOverlay(*moved_grid, moved_regions);
  EXPECT_EQ(displaced.FineToCoarseCellMap(), translated.FineToCoarseCellMap());
  EXPECT_EQ(displaced.CountFacesWithBothCentroidsOnFace(), 0);
}

TEST(CMFDCoarseMesh, AccelerationRejectsFacesWithBothCentroidsOnEveryRank)
{
  // CMFD rejects the geometry before its collective operator assembly. Every rank must throw, so
  // on several ranks this test also checks that no rank is left waiting in a collective.
  const auto [grid, regions] = BuildTwoCentroidsOnFaceGeometry();
  grid->SetUniformBlockID(0);
  ParameterBlock groupset("0");
  groupset.AddParameter(ParameterBlock("groups_from_to", std::vector<int>{0, 0}));
  groupset.AddParameter(
    "angular_quadrature",
    std::shared_ptr<AngularQuadrature>(std::make_shared<GLCProductQuadrature2DXY>(2, 4, 0)));
  ParameterBlock groupsets("groupsets");
  groupsets.AddParameter(groupset);
  groupsets.ChangeToArray();
  ParameterBlock xs_entry("0");
  xs_entry.AddParameter(ParameterBlock("block_ids", std::vector<int>{0}));
  xs_entry.AddParameter("xs",
                        std::make_shared<MultiGroupXS>(MultiGroupXS::LoadFromOpenSn(
                          std::string(OPENSN_TEST_ROOT) + "/assets/xs/simple_fissile.xs")));
  ParameterBlock xs_map("xs_map");
  xs_map.AddParameter(xs_entry);
  xs_map.ChangeToArray();
  ParameterBlock problem_params;
  problem_params.AddParameter("mesh", grid);
  problem_params.AddParameter("num_groups", 1);
  problem_params.AddParameter(groupsets);
  problem_params.AddParameter(xs_map);
  auto problem = DiscreteOrdinatesProblem::Create(problem_params);

  ParameterBlock volumes("volumes");
  for (std::size_t i = 0; i < regions.size(); ++i)
    volumes.AddParameter(std::to_string(i), regions[i]);
  volumes.ChangeToArray();
  ParameterBlock coarse_mesh("coarse_mesh");
  coarse_mesh.AddParameter("type", std::string("logical_volumes"));
  coarse_mesh.AddParameter(volumes);
  ParameterBlock cmfd_params;
  cmfd_params.AddParameter("problem", std::shared_ptr<Problem>(problem));
  cmfd_params.AddParameter(coarse_mesh);
  auto cmfd = CMFDAcceleration::Create(cmfd_params);
  ParameterBlock solver_params;
  solver_params.AddParameter("problem", std::shared_ptr<Problem>(problem));
  solver_params.AddParameter("acceleration",
                             std::shared_ptr<DiscreteOrdinatesKEigenAcceleration>(cmfd));
  auto solver = PowerIterationKEigenSolver::Create(solver_params);
  solver->Initialize();
  // The solver initializes its accelerator when Execute starts.
  EXPECT_THROW(solver->Execute(), std::invalid_argument);
}

TEST(CMFDCoarseMesh, CartesianOverlayUsesHalfOpenIntervalsAndValidatesCoverage)
{
  auto grid = BuildLineMesh(4.0, 4, 0.0);
  const auto coarse_mesh = CMFDCoarseMesh::BuildCartesianOverlay(*grid, {}, {}, {0.0, 1.5, 4.0});
  EXPECT_EQ(coarse_mesh.NumGlobalCells(), 2);
  for (const auto& cell : grid->GetLocalCells())
  {
    // MapFineCell throws for a missing cell, which would leave this rank out of the collective
    // coverage checks below.
    EXPECT_TRUE(coarse_mesh.HasCoarseCell(cell->global_id));
    if (not coarse_mesh.HasCoarseCell(cell->global_id))
      continue;
    const uint64_t expected_id = cell->centroid.z < 1.5 ? 0 : 1;
    EXPECT_EQ(coarse_mesh.MapFineCell(cell->global_id), expected_id);
  }

  EXPECT_THROW(CMFDCoarseMesh::BuildCartesianOverlay(*grid, {}, {}, {}), std::invalid_argument);
  EXPECT_THROW(CMFDCoarseMesh::BuildCartesianOverlay(*grid, {}, {}, {0.0, 1.0, 1.0}),
               std::invalid_argument);
  EXPECT_THROW(CMFDCoarseMesh::BuildCartesianOverlay(*grid, {}, {}, {0.0, 3.0}), std::logic_error);
}

TEST(CMFDCoarseMesh, CartesianOverlayReportsConformingInterfaces)
{
  // A 4x4 mesh of unit squares split into 2x2 overlay regions along x = 2 and y = 2. Each plane
  // carries four unit-length fine faces, and every one of them lies on the plane.
  auto grid = BuildSquareMesh(4.0, 4, 0.0);
  const auto coarse_mesh =
    CMFDCoarseMesh::BuildCartesianOverlay(*grid, {0.0, 2.0, 4.0}, {0.0, 2.0, 4.0}, {});
  EXPECT_EQ(coarse_mesh.NumGlobalCells(), 4);
  const auto& overlay_diagnostics = coarse_mesh.OverlayDiagnostics();
  ASSERT_TRUE(overlay_diagnostics.has_value());
  const auto diagnostics = overlay_diagnostics.value_or(CMFDOverlayDiagnostics{});
  EXPECT_EQ(diagnostics.num_interface_faces, 8);
  EXPECT_EQ(diagnostics.num_nonconforming_faces, 0);
  EXPECT_DOUBLE_EQ(diagnostics.interface_area, 8.0);
  EXPECT_DOUBLE_EQ(diagnostics.nonconforming_area, 0.0);
  EXPECT_EQ(diagnostics.num_thin_intervals, 0);
  EXPECT_DOUBLE_EQ(diagnostics.min_interval_width_ratio, 1.0);
}

TEST(CMFDCoarseMesh, RowSizesHoldEveryEntryOfTheCoarseMatrix)
{
  // The ids of the identity mesh and of the overlay do not follow the partition, so ranks assemble
  // rows that other ranks store. PETSc reports a copy of the matrix for each row that is too short.
  auto grid = BuildSquareMesh(8.0, 8, 0.0);
  const std::vector<double> edges = {0.0, 1.0, 2.0, 3.0, 4.0, 5.0, 6.0, 7.0, 8.0};
  const unsigned int num_groups = 16;
  // Group g couples the groups up to g, as downscattering does, so the rows differ in size.
  for (const auto& coarse_mesh : {CMFDCoarseMesh::BuildIdentity(*grid),
                                  CMFDCoarseMesh::BuildCartesianOverlay(*grid, edges, edges, {}),
                                  CMFDCoarseMesh::BuildGlobalAggregation(*grid, 4)})
  {
    std::vector<unsigned int> num_coupled_groups;
    for (std::size_t c = 0; c < coarse_mesh.NumLocalCells(); ++c)
      for (unsigned int g = 0; g < num_groups; ++g)
        num_coupled_groups.push_back(g + 1);
    const auto sizes = CMFDCountCoarseRowEntries(coarse_mesh, num_groups, num_coupled_groups);
    ASSERT_EQ(sizes.diagonal.size(), coarse_mesh.NumLocalCells() * num_groups);
    ASSERT_EQ(sizes.off_diagonal.size(), coarse_mesh.NumLocalCells() * num_groups);
    const auto num_rows = static_cast<PetscInt>(sizes.diagonal.size());

    Mat matrix = nullptr;
    OpenSnPETScCall(MatCreate(opensn::mpi_comm, &matrix));
    OpenSnPETScCall(MatSetType(matrix, MATAIJ));
    OpenSnPETScCall(MatSetSizes(matrix, num_rows, num_rows, PETSC_DETERMINE, PETSC_DETERMINE));
    OpenSnPETScCall(MatSeqAIJSetPreallocation(matrix, 0, sizes.diagonal.data()));
    OpenSnPETScCall(
      MatMPIAIJSetPreallocation(matrix, 0, sizes.diagonal.data(), 0, sizes.off_diagonal.data()));
    OpenSnPETScCall(MatSetOption(matrix, MAT_NEW_NONZERO_ALLOCATION_ERR, PETSC_FALSE));
    for (const auto& coarse_cell : coarse_mesh.LocalCells())
      for (unsigned int g = 0; g < num_groups; ++g)
      {
        const auto row = static_cast<PetscInt>(coarse_cell.global_id * num_groups + g);
        for (unsigned int gp = 0; gp <= g; ++gp)
          OpenSnPETScCall(MatSetValue(matrix, row, row - g + gp, 1.0, ADD_VALUES));
        for (const auto& face : coarse_cell.faces)
          if (face.has_neighbor)
            OpenSnPETScCall(MatSetValue(matrix,
                                        row,
                                        static_cast<PetscInt>(face.neighbor_id * num_groups + g),
                                        1.0,
                                        ADD_VALUES));
      }
    OpenSnPETScCall(MatAssemblyBegin(matrix, MAT_FINAL_ASSEMBLY));
    OpenSnPETScCall(MatAssemblyEnd(matrix, MAT_FINAL_ASSEMBLY));
    MatInfo info;
    OpenSnPETScCall(MatGetInfo(matrix, MAT_GLOBAL_SUM, &info));
    EXPECT_EQ(info.mallocs, 0.0);
    EXPECT_EQ(info.nz_unneeded, 0.0);
    OpenSnPETScCall(MatDestroy(&matrix));
  }
}

TEST(CMFDCoarseMesh, RowSizesCountACellThatIsItsOwnNeighborOnce)
{
  // PETSc rejects a row with more entries than the matrix has columns.
  auto grid = BuildSquareMesh(4.0, 4, 0.0);
  for (const auto& cell : grid->GetLocalCells())
    for (auto& face : cell->faces)
    {
      face.has_neighbor = true;
      face.neighbor_id = cell->global_id;
    }
  const auto coarse_mesh = CMFDCoarseMesh::BuildIdentity(*grid);
  const std::vector<unsigned int> num_coupled_groups(coarse_mesh.NumLocalCells(), 1);
  const auto sizes = CMFDCountCoarseRowEntries(coarse_mesh, 1, num_coupled_groups);
  for (const auto size : sizes.diagonal)
    EXPECT_EQ(size, 1);
  for (const auto size : sizes.off_diagonal)
    EXPECT_EQ(size, 0);
}

TEST(CMFDCoarseMesh, CartesianOverlayReportsNonconformingInterfaces)
{
  // The plane x = 1.5 passes through the second column of cells. Cells are assigned by centroid,
  // so the region interface follows the fine faces at x = 1, which do not lie on the plane.
  auto grid = BuildSquareMesh(4.0, 4, 0.0);
  const auto coarse_mesh = CMFDCoarseMesh::BuildCartesianOverlay(*grid, {0.0, 1.5, 4.0}, {}, {});
  EXPECT_EQ(coarse_mesh.NumGlobalCells(), 2);
  const auto& overlay_diagnostics = coarse_mesh.OverlayDiagnostics();
  ASSERT_TRUE(overlay_diagnostics.has_value());
  const auto diagnostics = overlay_diagnostics.value_or(CMFDOverlayDiagnostics{});
  EXPECT_EQ(diagnostics.num_interface_faces, 4);
  EXPECT_EQ(diagnostics.num_nonconforming_faces, 4);
  EXPECT_DOUBLE_EQ(diagnostics.nonconforming_area, 4.0);
  EXPECT_EQ(diagnostics.num_thin_intervals, 0);
}

TEST(CMFDCoarseMesh, CartesianOverlayReportsThinOccupiedIntervals)
{
  // The interval [0.45, 0.55) holds the centroid of the first cell and is 0.1 wide, against an
  // upper-median occupied width of 3.45. The empty interval [0, 0.45) is not counted.
  auto grid = BuildLineMesh(4.0, 4, 0.0);
  const auto coarse_mesh =
    CMFDCoarseMesh::BuildCartesianOverlay(*grid, {}, {}, {0.0, 0.45, 0.55, 4.0});
  EXPECT_EQ(coarse_mesh.NumGlobalCells(), 2);
  const auto& overlay_diagnostics = coarse_mesh.OverlayDiagnostics();
  ASSERT_TRUE(overlay_diagnostics.has_value());
  const auto diagnostics = overlay_diagnostics.value_or(CMFDOverlayDiagnostics{});
  EXPECT_EQ(diagnostics.num_thin_intervals, 1);
  EXPECT_NEAR(diagnostics.min_interval_width_ratio, 0.1 / 3.45, 1.0e-12);
  EXPECT_EQ(diagnostics.num_interface_faces, 1);
  EXPECT_EQ(diagnostics.num_nonconforming_faces, 1);
}

TEST(CMFDCoarseMesh, LogicalVolumeOverlayHasNoCartesianDiagnostics)
{
  auto grid = BuildLineMesh(4.0, 4, 0.0);
  const auto all = std::make_shared<PredicateLogicalVolume>([](const Vector3&) { return true; });
  const auto coarse_mesh = CMFDCoarseMesh::BuildLogicalVolumeOverlay(*grid, {all});
  EXPECT_EQ(coarse_mesh.NumGlobalCells(), 1);
  EXPECT_FALSE(coarse_mesh.OverlayDiagnostics().has_value());
}

TEST(CMFDBalance, RelativeResidualIsIndependentOfFluxScale)
{
  for (const double scale : {1.0, 1.0e-200, 1.0e200})
  {
    std::vector<std::pair<double, double>> values;
    // Also exercise ranks with no coarse cells.
    if (mpi_comm.rank() == 0)
      values = {{3.0 * scale, 6.0 * scale}, {4.0 * scale, 8.0 * scale}};
    EXPECT_DOUBLE_EQ(CMFDRelativeBalanceResidual(values), 0.5);
  }
}

TEST(CMFDBalance, DegenerateAndNonfiniteBalancesCannotConverge)
{
  EXPECT_TRUE(std::isinf(CMFDRelativeBalanceResidual({{0.0, 0.0}})));
  EXPECT_TRUE(std::isinf(CMFDRelativeBalanceResidual({{1.0, 0.0}})));
  std::vector<std::pair<double, double>> values = {{0.0, 1.0}};
  if (mpi_comm.rank() == 0)
    values[0].first = std::numeric_limits<double>::quiet_NaN();
  EXPECT_TRUE(std::isinf(CMFDRelativeBalanceResidual(values)));
  EXPECT_DOUBLE_EQ(CMFDRelativeBalanceResidual({{0.0, 1.0e-200}}), 0.0);
}

TEST(CMFDCorrection, SignChangingRatiosAreCountedAndExistingSignsAreKept)
{
  const double nan = std::numeric_limits<double>::quiet_NaN();
  const double inf = std::numeric_limits<double>::infinity();
  // Positive uncorrected values that the correction only rescales.
  EXPECT_EQ(CMFDCountSignChangingRatios({1.0, 3.0}, {5.0, 1.0e-300}), 0U);
  // A negative uncorrected value is not rescaled, even by a positive ratio, which could amplify
  // it.
  EXPECT_EQ(CMFDCountSignChangingRatios({-2.0, -1.0e-3}, {-0.5, -10.0}), 2U);
  // Flipped signs and non-finite corrected values change or destroy the fine flux.
  EXPECT_EQ(CMFDCountSignChangingRatios({1.0, -2.0, 4.0, 5.0}, {-1.0, 2.0, nan, inf}), 4U);
  // A zero corrected value sets the fine flux to zero without a sign change, as the coarse
  // solution of a decoupled source-free region does. Negative zero is zero.
  EXPECT_EQ(CMFDCountSignChangingRatios({3.0, 3.0}, {0.0, -0.0}), 0U);
  // A zero uncorrected value is not rescaled, so its corrected value is irrelevant. A small one is
  // rescaled like any other, whatever its absolute size.
  EXPECT_EQ(CMFDCountSignChangingRatios({0.0, -0.0}, {-1.0, 1.0}), 0U);
  EXPECT_EQ(CMFDCountSignChangingRatios({1.0e-15, 1.0e-30}, {2.0e-15, 3.0e-30}), 0U);
  EXPECT_EQ(CMFDCountSignChangingRatios({1.0e-15, -1.0e-15}, {-1.0, 1.0}), 2U);
  // A non-finite uncorrected value has no admissible ratio.
  EXPECT_EQ(CMFDCountSignChangingRatios({nan}, {1.0}), 1U);
  EXPECT_EQ(CMFDCountSignChangingRatios({}, {}), 0U);
  EXPECT_THROW(CMFDCountSignChangingRatios({1.0}, {1.0, 2.0}), std::invalid_argument);
}
