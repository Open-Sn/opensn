// SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/acceleration/coarse_mesh_prolongation.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/acceleration/coarse_mesh.h"
#include "framework/mesh/mesh/mesh.h"
#include "framework/runtime.h"
#include "test/unit/common/mesh_builders.h"
#include "gtest/gtest.h"
#include <algorithm>
#include <array>
#include <cmath>
#include <map>
#include <stdexcept>
#include <utility>
#include <vector>

using namespace opensn;

namespace
{

std::vector<Vector3>
CellVertices(const Mesh& grid, const Cell& cell)
{
  std::vector<Vector3> points;
  points.reserve(cell.vertex_ids.size());
  for (const auto vid : cell.vertex_ids)
    points.push_back(grid.GlobalVertex(vid));
  return points;
}

/// Gathers fixed-size records from every rank.
template <std::size_t N>
std::vector<std::array<double, N>>
GatherRecords(const std::vector<std::array<double, N>>& local)
{
  std::vector<double> flat;
  for (const auto& record : local)
    flat.insert(flat.end(), record.begin(), record.end());
  const int count = static_cast<int>(flat.size());
  std::vector<int> counts(opensn::mpi_comm.size(), 0);
  opensn::mpi_comm.all_gather(count, counts);
  std::vector<int> displacements(counts.size(), 0);
  for (std::size_t r = 1; r < counts.size(); ++r)
    displacements[r] = displacements[r - 1] + counts[r - 1];
  std::vector<double> global;
  opensn::mpi_comm.all_gather(flat, global, counts, displacements);
  std::vector<std::array<double, N>> records(global.size() / N);
  for (std::size_t i = 0; i < records.size(); ++i)
    std::copy_n(global.begin() + static_cast<std::ptrdiff_t>(i * N), N, records[i].begin());
  return records;
}

} // namespace

TEST(CoarseMeshProlongation, ReproducesConstantsAndIsContinuousAcrossCoarseFaces)
{
  // 8x8 fine cells of width 0.5 in 4x4 coarse cells of width 1.
  auto grid = BuildSquareMesh(4.0, 8, 0.0);
  const std::vector<double> edges = {0.0, 1.0, 2.0, 3.0, 4.0};
  const auto coarse_mesh = CoarseMesh::BuildCartesianOverlay(*grid, edges, edges, {});
  const unsigned int num_groups = 2;
  const std::vector<std::vector<CoarseProlongationSite>> no_sites(coarse_mesh.NumLocalCells());
  const CoarseMeshProlongation prolongation(*grid, coarse_mesh, num_groups, no_sites, 1.5);

  // A constant is reproduced exactly in every group.
  std::vector<double> constant(coarse_mesh.NumLocalCells() * num_groups);
  for (std::size_t i = 0; i < constant.size(); ++i)
    constant[i] = i % num_groups == 0 ? 3.0 : -0.5;
  const auto uncovered = prolongation.Prolong(
    constant,
    [&grid](const Cell& cell) { return CellVertices(*grid, cell); },
    [&](std::uint32_t, std::size_t, const unsigned int g, const double v)
    { EXPECT_NEAR(v, g == 0 ? 3.0 : -0.5, 1.0e-13); });
  EXPECT_EQ(uncovered, 0U);

  // A field that differs in every coarse cell gives one value per vertex, on every rank, although
  // vertices on coarse faces belong to cells of different coarse cells. Each record is (vertex,
  // coarse cell of the visiting transport cell, value).
  std::vector<double> varying(coarse_mesh.NumLocalCells() * num_groups, 0.0);
  for (const auto& coarse_cell : coarse_mesh.LocalCells())
    varying[static_cast<std::size_t>(coarse_cell.local_id) * num_groups] =
      1.0 + std::sin(1.3 * static_cast<double>(coarse_cell.global_id));
  std::vector<std::array<double, 3>> local_values;
  prolongation.Prolong(
    varying,
    [&grid](const Cell& cell) { return CellVertices(*grid, cell); },
    [&](const std::uint32_t cell_local_id,
        const std::size_t point,
        const unsigned int g,
        const double v)
    {
      if (g != 0)
        return;
      const auto& cell = *grid->GetLocalCells()[cell_local_id];
      local_values.push_back({static_cast<double>(cell.vertex_ids[point]),
                              static_cast<double>(coarse_mesh.MapFineCell(cell.global_id)),
                              v});
    });
  // The first visit of each vertex: (coarse cell, value).
  std::map<uint64_t, std::pair<uint64_t, double>> first_visit;
  std::size_t across_coarse_faces = 0;
  for (const auto& [vertex_value, coarse_value, v] : GatherRecords(local_values))
  {
    const auto vertex = static_cast<uint64_t>(vertex_value);
    const auto coarse_id = static_cast<uint64_t>(coarse_value);
    const auto [it, inserted] = first_visit.emplace(vertex, std::make_pair(coarse_id, v));
    if (inserted)
      continue;
    EXPECT_NEAR(v, it->second.second, 1.0e-13) << "vertex " << vertex;
    if (coarse_id != it->second.first)
      ++across_coarse_faces;
  }
  EXPECT_GT(across_coarse_faces, 0U);
}

TEST(CoarseMeshProlongation, BoundarySiteBlendsTheFactorNearItsFace)
{
  // Five coarse cells of width 2 on [0, 10] (z axis) and a site with factor 1/4 on the face z = 10.
  auto grid = BuildLineMesh(10.0, 20, 0.0);
  const auto coarse_mesh =
    CoarseMesh::BuildCartesianOverlay(*grid, {}, {}, {0.0, 2.0, 4.0, 6.0, 8.0, 10.0});
  std::vector<std::vector<CoarseProlongationSite>> sites(coarse_mesh.NumLocalCells());
  for (const auto& coarse_cell : coarse_mesh.LocalCells())
    if (coarse_cell.centroid.z > 8.0)
      sites[coarse_cell.local_id].push_back({Vector3(0.0, 0.0, 10.0), {0.25}});
  const CoarseMeshProlongation prolongation(*grid, coarse_mesh, 1, sites, 1.5);

  // Values at the vertices of every rank's cells, keyed by z.
  const std::vector<double> ones(coarse_mesh.NumLocalCells(), 1.0);
  std::vector<std::array<double, 2>> local_values;
  const auto uncovered = prolongation.Prolong(
    ones,
    [&grid](const Cell& cell) { return CellVertices(*grid, cell); },
    [&](const std::uint32_t cell_local_id, const std::size_t point, unsigned int, const double v)
    {
      const auto& cell = *grid->GetLocalCells()[cell_local_id];
      local_values.push_back({grid->GlobalVertex(cell.vertex_ids[point]).z, v});
    });
  EXPECT_EQ(uncovered, 0U);
  const auto values = GatherRecords(local_values);

  // At z = 10 the boundary site has weight 1 and the last centroid (z = 9, radius 3) has the
  // Wendland weight of r = 1/3. Every point farther than 3 from z = 10 sees no boundary site.
  const double r = 1.0 / 3.0;
  const double w = std::pow(1.0 - r, 4) * (4.0 * r + 1.0);
  const double boundary_value = (w + 0.25) / (w + 1.0);
  bool checked_boundary = false;
  for (const auto& [z, v] : values)
  {
    if (std::fabs(z - 10.0) < 1.0e-12)
    {
      EXPECT_NEAR(v, boundary_value, 1.0e-13);
      checked_boundary = true;
    }
    else if (z <= 7.0)
      EXPECT_NEAR(v, 1.0, 1.0e-13) << "z = " << z;
    else
      EXPECT_LT(v, 1.0) << "z = " << z;
  }
  EXPECT_TRUE(checked_boundary);
}

TEST(CoarseMeshProlongation, RejectsInvalidInput)
{
  auto grid = BuildLineMesh(4.0, 4, 0.0);
  const auto coarse_mesh = CoarseMesh::BuildCartesianOverlay(*grid, {}, {}, {0.0, 2.0, 4.0});
  const std::vector<std::vector<CoarseProlongationSite>> no_sites(coarse_mesh.NumLocalCells());
  EXPECT_THROW(CoarseMeshProlongation(*grid, coarse_mesh, 1, no_sites, 0.0), std::invalid_argument);
  EXPECT_THROW(CoarseMeshProlongation(*grid, coarse_mesh, 1, {}, 1.5), std::invalid_argument);
  // Zero groups are rejected on every rank, also when only one rank passes zero.
  EXPECT_THROW(CoarseMeshProlongation(*grid, coarse_mesh, 0, no_sites, 1.5), std::invalid_argument);
  const unsigned int groups_on_rank = opensn::mpi_comm.rank() == 0 ? 0 : 1;
  EXPECT_THROW(CoarseMeshProlongation(*grid, coarse_mesh, groups_on_rank, no_sites, 1.5),
               std::invalid_argument);
  std::vector<std::vector<CoarseProlongationSite>> bad_sites(coarse_mesh.NumLocalCells());
  for (auto& sites : bad_sites)
    sites.push_back({Vector3(0.0, 0.0, 0.0), {1.0, 2.0}});
  EXPECT_THROW(CoarseMeshProlongation(*grid, coarse_mesh, 1, bad_sites, 1.5),
               std::invalid_argument);

  const CoarseMeshProlongation prolongation(*grid, coarse_mesh, 1, no_sites, 1.5);
  EXPECT_THROW(prolongation.Prolong(
                 std::vector<double>(coarse_mesh.NumLocalCells() + 1, 0.0),
                 [&grid](const Cell& cell) { return CellVertices(*grid, cell); },
                 [](std::uint32_t, std::size_t, unsigned int, double) {}),
               std::invalid_argument);
}
